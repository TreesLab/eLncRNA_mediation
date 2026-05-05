import gzip


with open(snakemake.input[1]) as f_in:
    num_passed = int(f_in.read().rstrip('\n').split('\t')[1]) # fdr_stouffer


with gzip.open(snakemake.input[0], 'rt') as f_in, open(snakemake.output[0], 'w') as out:
    for _ in range(num_passed):
        print(f_in.readline().rstrip('\n'), file=out)
