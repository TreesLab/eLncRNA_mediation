#! /usr/bin/env python

import sys
import re


genotype_data_mapper = {
    '0/0': '0',
    '0/1': '1',
    '1/0': '1',
    '1/1': '2'
}



if __name__ == "__main__":

    # header
    header = sys.stdin.readline()
    header = header.rstrip('\n').split('\t')
    out_header = ['varID'] + [sample.replace('-', '_') for sample in header[9:]]
    print(*out_header, sep='\t')

    # data
    for line in sys.stdin:
        data = line.rstrip('\n').split('\t')

        chr_ = f'chr{re.sub(r'^chr', '', data[0])}'
        var_ID = f'{chr_}_{data[1]}_{data[3]}_{data[4]}'

        geno_data = [var_ID] + [genotype_data_mapper.get(gt, 'NA') for gt in data[9:]]

        print(*geno_data, sep='\t')
