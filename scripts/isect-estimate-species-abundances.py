#! /usr/bin/env python
"""
Estimate abundances of species from metagenome/sketch k-mer intersections.
"""
import sys
import argparse
import polars as pl
import sourmash
import os.path
import numpy as np
import scipy
import collections

from pancoding_utils import (kmer_to_base_cov,
                             extract_peak_hashes,
                             GMM_Peak,
                             select_gmm_range,
                             find_best_bic,
                             gmm_fit,
                             fit_isect,
                             coverage_curve,
                             do_covcurve_fit,
                             covcurve_estimate_values,
                             )
                             

def main():
    p = argparse.ArgumentParser()
    p.add_argument('isect_zips', nargs='+')
    p.add_argument('--output-kmer-stats-csv', required=False)
    p.add_argument('--output-abund-estimates', required=True)
    p.add_argument('--no-unmangle-names', action='store_true')
    p.add_argument('-k', '--ksize', type=int, default=21)
    p.add_argument('--sra-metadata-parquet',
                   help='get read lengths from avgspotlen in this file, if set')
    p.add_argument('--default-read-length', type=int, default=0)
    args = p.parse_args()

    # set up read length determination.
    sra_df = None
    if args.sra_metadata_parquet:
        sra_df = pl.read_parquet(args.sra_metadata_parquet)
    else:
        assert args.default_read_length > 0
        
    def get_read_len(acc, *,
                     sra_df=sra_df,
                     default_read_len=args.default_read_length):
        read_len = default_read_len
        if sra_df is not None:
            xx_df = sra_df.filter(pl.col('acc') == acc)['avgspotlen']
            assert len(xx_df)
            read_len = xx_df.item() / 2 # avgspotlen seems to be the sum of the read lengths

        return read_len

    ksize = args.ksize

    ### FIRST LOOP.

    # load all the isects and calculate stuff -
    # * record basic k-mer stats
    # * use gmm stuff to estimate k-mer abundances

    # we calculate k-mer coverage curve fit in a second loop

    dflist = []
    calculated_gmm_for_species = {} # track whether or not we found a high cov match.
    for filename in args.isect_zips:
        species_kmers_xx = []
        species_abund_est = []

        for n, ss in enumerate(sourmash.load_file_as_signatures(filename,
                                                                ksize=ksize)):
            if n % 500 == 0:
                print('...', n, os.path.basename(filename))
                #if n > 0:
                #    print('EXITING EARLY')
                #    break

            # extract species name and metagenome name.
            assert ss.name.endswith(' isect')
            # periods not allowed in species name :)
            species_with_acc, _, metag = ss.name[:-6].split('.', 2)
            if args.no_unmangle_names:
                species = species_with_acc
            else:
                species_with_singlehash  = species_with_acc.split(' ', 1)[1]
                assert species_with_singlehash.endswith(' singlehash')
                species = species_with_singlehash[:-len(' singlehash')]

            # basic k-mer stats: intersect_bp and weighted_bp
            mh = ss.minhash
            species_kmers_xx.append(dict(species=species, metag=metag,
                                         intersect_bp=len(mh) * mh.scaled,
                                         weighted_bp=mh.sum_abundances*mh.scaled))
            if n == 0:
                print(species_kmers_xx)

            # also run GMM fit & record
            gmm_mean, gmm_weight, gmm_std = fit_isect(ss)
            if gmm_mean is not None:
                dd = dict(species=species,
                          metag=metag,
                          abund=gmm_mean,
                          method='gmm',
                          source='')
                species_abund_est.append(dd)
                calculated_gmm_for_species[species] = True

        df = pl.DataFrame(species_kmers_xx)
        dflist.append(df)

    all_df = pl.concat(dflist)

    if args.output_kmer_stats_csv:
        all_df.write_csv(args.output_kmer_stats_csv)

    # at this point, the only thing we have in species_abund_est should be
    # gmm fits. Record for later use.
    gmm_est_df = pl.DataFrame(species_abund_est)
    assert len(gmm_est_df) == len(gmm_est_df.filter(pl.col('method') == 'gmm'))

    ### SECOND LOOP.
    #
    # build fits to the early parts of k-mer coverage curves.
    #

    for species_name in all_df['species'].unique():
        species_df = all_df.filter(pl.col('species') == species_name)

        # do fit only on beginning.
        yy_df = species_df.filter(pl.col('weighted_bp') < 3*pl.col('intersect_bp'))

        yfit, params, r2 = do_covcurve_fit(yy_df)
        (GSIZE, CEXP) = params

        # use the new information to estimate breadth and depth for every row,
        # and then make a new dataframe

        round2_xx = []
        for row in species_df.iter_rows(named=True):
            species = row["species"]
            metag = row["metag"]
            intersect_bp = row["intersect_bp"]
            weighted_bp = row["weighted_bp"]

            fit_breadth, fit_depth, curve_breadth = covcurve_estimate_values(
                intersect_bp, weighted_bp, GSIZE, CEXP
            )

            # record for adjustment on second round of iteration.
            dd = dict(species=species,
                          metag=metag,
                      intersect_bp=intersect_bp,
                      weighted_bp=weighted_bp,
                      fit_breadth=fit_breadth,
                      fit_depth=fit_depth,
                      curve_breadth=curve_breadth)
            round2_xx.append(dd)

            # record in species_abund_est output file, too
            dd = dict(species=species,
                      metag=metag,
                      abund=fit_depth,
                      method='covcurve_round1',
                      source='')
            species_abund_est.append(dd)

        # round 2: scale covcurve to match GMM, based on overlapping points.
        # this is effectively adjusting the 'G' in the fit, which we
        # need to do because of strain stuff.
        if species in calculated_gmm_for_species:
            gmm_species_df = (
                gmm_est_df
                .filter(pl.col('species') == species)
                .with_columns(gmm_abund=pl.col('abund'))
            )
                              
            round2_df = (
                pl.DataFrame(round2_xx)
                .with_columns(cov_abund=pl.col('fit_depth'))
            )

            # collect overlaps
            join_df = (
                gmm_species_df
                .join(round2_df, on=['species', 'metag'],how='inner')
                .select(['species', 'metag', 'gmm_abund', 'cov_abund'])
            )
            assert len(join_df)

            # take the mean of both types of estimates across all data points.
            mean_gmm = join_df['gmm_abund'].mean()
            mean_cov = join_df['cov_abund'].mean()

            # calculate adjustment factor.
            adjust = mean_gmm / mean_cov
            print('XXX', species, 'adjust=', adjust)

            # apply adjustmnet to all k-mer coverage estimates
            for row in round2_df.iter_rows(named=True):
                species = row["species"]
                metag = row["metag"]
                abund = row["fit_depth"] * adjust
                
                dd = dict(species=species,
                          metag=metag,
                          abund=abund,
                          method='covcurve_adjust_gmm',
                          source='covcurve_round1')
                species_abund_est.append(dd)
        else:
            assert 0            # for now, fail if there's no gmm for this species.

    # now, build a composite estimate! where GMM fits exist, use those;
    # otherwise, use round2. Let's see what happens!

    est_df = pl.DataFrame(species_abund_est)

    unique_pairs = est_df.select(['species', 'metag']).unique()

    #with pl.Config(tbl_rows=-1):
    #    print(unique_pairs.sort('metag'))
    
    for row in unique_pairs.iter_rows(named=True):
        species = row["species"]
        metag = row["metag"]
                      
        ff = (pl.col('species') == species) & (pl.col('metag') == metag)
        gmm_est = est_df.filter((pl.col('method') == 'gmm') & ff)
        curve_est = est_df.filter((pl.col('method') == 'covcurve_adjust_gmm') & ff)
        assert len(curve_est) or len(gmm_est), (species, metag)

        source = None
        if len(gmm_est):
            composite_abund_k = gmm_est.select('abund').item()
            source = 'gmm'
        else:
            composite_abund_k = curve_est.select('abund').item()
            source = 'covcurve_adjust_gmm'

        species_abund_est.append(dict(species=species, metag=metag,
                                      abund=composite_abund_k,
                                      method='composite_k',
                                      source=source))

        read_len = get_read_len(metag)
        composite_abund = kmer_to_base_cov(composite_abund_k, ksize=ksize,
                                           readlen=read_len)
        species_abund_est.append(dict(species=species, metag=metag,
                                      abund=composite_abund,
                                      method='composite',
                                      source=source))


    # save CSV etc etc
    est_df = pl.DataFrame(species_abund_est)
    est_df.write_csv(args.output_abund_estimates)


if __name__ == '__main__':
    sys.exit(main())
