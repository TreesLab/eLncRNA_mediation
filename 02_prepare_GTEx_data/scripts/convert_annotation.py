import gzip


# read id_mapping
with open(snakemake.input[1]) as f_in:
    _ = f_in.readline()
    id_mapping = dict(line.rstrip('\n').split('\t') for line in f_in)

# convert gene_id
with open(snakemake.output[0], 'w') as out:
    with gzip.open(snakemake.input[0], 'rt') as gz_in:
        header = gz_in.readline().rstrip('\n').split('\t')
        print('gene_id', *header[4:], sep='\t', file=out)

        for line in gz_in:
            data = line.rstrip('\n').split('\t')
            new_gene_id = id_mapping.get(data[3])
            if new_gene_id:
                print(new_gene_id, *data[4:], sep='\t', file=out)
