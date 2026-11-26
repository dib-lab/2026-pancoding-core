#! /usr/bin/env python
"""
@CTB
"""
import sys
import argparse
import polars as pl
import sourmash
from sourmash import sourmash_args
import os.path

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
    p.add_argument('--no-unmangle-names', action='store_true')
    p.add_argument('-k', '--ksize', type=int, default=21)
    p.add_argument('-o', '--output-sigs', required=True)
    p.add_argument('--output-csv')
    args = p.parse_args()

    ksize = args.ksize

    # load all the isects and calculate stuff -
    # * record basic k-mer stats
    # * use gmm stuff to estimate k-mer abundances

    # we calculate k-mer coverage curve fit in a second loop

    dflist = []
    outsigs = []
    fit_info = []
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

            # basic k-mer stats: intersect_bp and weighted_bp
            assert ss.name.endswith(' isect')
            # periods not allowed in species name :)
            species_with_acc, _, metag = ss.name[:-6].split('.', 2)
            if args.no_unmangle_names:
                species = species_with_acc
            else:
                species_with_singlehash  = species_with_acc.split(' ', 1)[1]
                assert species_with_singlehash.endswith(' singlehash')
                species = species_with_singlehash[:-len(' singlehash')]

            mh = ss.minhash

            # run GMM fit & record
            gmm_mean, gmm_weight, gmm_std = fit_isect(ss)

            if gmm_mean is not None:
                print(n, gmm_mean, gmm_weight, gmm_std)
                peak_mh = extract_peak_hashes(mh, gmm_mean, gmm_std, nstd=2)

                fit_info.append(dict(
                    metag=metag,
                    species=species,
                    gmm_mean=gmm_mean,
                    gmm_std=gmm_std,
                    gmm_weight=gmm_weight,
                    peak_sum=peak_mh.sum_abundances,
                    peak_size=peak_mh.sum_abundances * peak_mh.scaled // gmm_mean,
                    peak_len=len(peak_mh),
                ))
                    

                print('PEAK SIZE:', peak_mh.sum_abundances * peak_mh.scaled // gmm_mean)
                peak_ss = sourmash.SourmashSignature(peak_mh,
                                                     name=f'{species}.x.{metag}')
                outsigs.append(peak_ss)

    with sourmash_args.SaveSignaturesToLocation(args.output_sigs) as save_sig:
        for ss in outsigs:
            save_sig.add(ss)


    print(f'wrote {len(outsigs)} sigs')

    if args.output_csv:
        fit_df = pl.DataFrame(fit_info)
        fit_df.write_csv(args.output_csv)
        print(f'wrote fit info to {args.output_csv}')
    else:
        print(f'not writing fit info; no --output-csv specified')
            

if __name__ == '__main__':
    sys.exit(main())
