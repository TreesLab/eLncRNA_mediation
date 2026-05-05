def normalize_chr(chrom):
    return chrom[3:] if chrom.startswith('chr') else chrom


def load_bim_snp_ids(bim_file):
    snp_ids = {}

    with open(bim_file) as f:
        for line in f:
            chrom, rs_id, _, pos, allele_1, allele_2 = line.split()[:6]
            chrom = normalize_chr(chrom)

            snp_ids[(chrom, pos, allele_1, allele_2)] = rs_id
            snp_ids[(chrom, pos, allele_2, allele_1)] = rs_id

    return snp_ids


def main():
    snp_ids = load_bim_snp_ids(snakemake.input.LD_bim)

    with open(snakemake.input.gwas) as gwas, open(snakemake.output[0], 'w') as out:
        _ = gwas.readline()
        print('SNP', 'A1', 'A2', 'FRQ', 'BETA', 'SE', 'P', 'N', sep='\t', file=out)

        for line in gwas:
            data = line.rstrip('\n').split('\t')
            snp_id, a1, a2, freq, beta, se, pvalue, n = data[:8]
            chrom, pos, ref, alt = snp_id.rsplit('_', 3)
            rs_id = snp_ids.get((normalize_chr(chrom), pos, ref, alt))

            if rs_id is None:
                continue

            print(rs_id, a1, a2, freq, beta, se, pvalue, n, sep='\t', file=out)


main()
