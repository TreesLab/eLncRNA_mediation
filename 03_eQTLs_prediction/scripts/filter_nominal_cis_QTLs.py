
with open(snakemake.input.threshold) as f_in:
    thresholds = {}
    for line in f_in:
        data = line.rstrip('\n').split(' ')
        if data[1] != "NA":
            gene_id = data[0]
            pv_threshold = float(data[1])
            thresholds[gene_id] = pv_threshold


with open(snakemake.input.cisQTL) as f_in, open(snakemake.output[0], 'w') as out:
    for line in f_in:
        data = line.rstrip('\n').split(' ')
        gene_id = data[0]
        pvalue = float(data[11])
        if pvalue < thresholds.get(gene_id, 0):
            print(line.rstrip('\n'), file=out)
