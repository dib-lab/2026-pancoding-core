#! /usr/bin/env python
import sys
import argparse
import sourmash
import polars as pl
import screed
import os.path


def main():
    p = argparse.ArgumentParser()
    p.add_argument('metag')
    p.add_argument('--queries', nargs='+')
    p.add_argument('-o', '--output-csv', required=True)
    p.add_argument('-k', '--ksize', type=int, default=21)
    p.add_argument('--scaled', type=float, default=1000)
    args = p.parse_args()

    scaled = int(args.scaled)
    ksize = args.ksize

    query_sketches = {}
    for sketchfile in args.queries:
        db = sourmash.load_file_as_index(sketchfile)
        db = db.select(scaled=scaled, ksize=ksize)

        ss = list(db.signatures())
        assert len(ss) == 1
        ss = ss[0]
        query_minhash = ss.minhash
        query_sketches[ss.name] = query_minhash

    # create a blank sketch template
    blank_mh = sourmash.MinHash(n=0, ksize=ksize, scaled=scaled,
                                track_abundance=True)

    # build sketches to accumulate over time
    accum_sketches = {}
    for name in query_sketches:
        accum_sketches[name] = blank_mh.copy_and_clear()

    # this_mh: what will actually be filled up every INTERVAL
    this_mh = blank_mh.copy_and_clear()
    tracking = []
    total_bp = 0
    
    for n, record in enumerate(screed.open(args.metag)):
        if n % 10000 == 0 and n:
            for name, query_mh in query_sketches.items():
                accum_mh = accum_sketches[name]

                # NOTE: here, 'inflate' does an intersection
                accum_mh += query_mh.inflate(this_mh)

                # now count from accum
                num_distinct = len(accum_mh)
                num_weighted = sum(accum_mh.hashes.values())
                tracking.append(dict(num_bp=total_bp,
                                     intersect_bp=num_distinct*scaled,
                                     weighted_bp=num_weighted*scaled,
                                     query_name=name))

            # zero out this_mh every internval
            this_mh = this_mh.copy_and_clear()

            if n % 100000 == 0:
                print('...', os.path.basename(args.metag), n)

        this_mh.add_sequence(record.sequence, force=True) # @CTB: force etc?
        total_bp += len(record.sequence)

    df = pl.DataFrame(tracking)
    df.write_csv(args.output_csv)


if __name__ == '__main__':
    sys.exit(main())
