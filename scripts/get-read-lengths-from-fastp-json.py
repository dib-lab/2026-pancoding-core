#! /usr/bin/env python
"""
Read in many fastp JSON files and get read lengths from them; save to a CSV.

NOT CURRENTLY USED. CTB nov 20 2026.
"""

import sys
import json
import argparse
import polars as pl
import os.path


def main():
    p = argparse.ArgumentParser()
    p.add_argument('fastp_jsons', nargs='+')
    p.add_argument('-o', '--output-csv', required=True)
    args = p.parse_args()

    xx = []
    for filename in args.fastp_jsons:
        print('reading', filename)
        with open(filename, 'r') as fp:
            d = json.load(fp)
            read1 = d['summary']['after_filtering']['read1_mean_length']
            read2 = d['summary']['after_filtering']['read2_mean_length']

        acc = os.path.basename(filename)
        assert acc.endswith('.trim.json')
        acc = acc[:-len('.trim.json')]

        xx.append(dict(acc=acc, read1=read1, read2=read2))

    df = pl.DataFrame(xx)
    print('writing', args.output_csv)
    df.write_csv(args.output_csv)


if __name__ == '__main__':
    sys.exit(main())
