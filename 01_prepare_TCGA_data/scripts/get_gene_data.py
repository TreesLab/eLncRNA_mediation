import re
import gzip


def get_attrs(attrs_str):
    attrs = dict(re.findall(r'([a-z_]+) "([^";"]+)";', attrs_str))
    return attrs


def format_output(data, attrs):
    chr_ = data[0]
    start_pos = data[3]
    end_pos = data[4]
    strand = data[6]
    gene_id = attrs['gene_id']
    gene_id_no_ver, gene_version = gene_id.split('.')
    gene_type = attrs['gene_type']
    gene_name = attrs['gene_name']

    return chr_, start_pos, end_pos, strand, gene_id, gene_id_no_ver, gene_version, gene_name, gene_type


def read_gene_data(anno_file):
    if anno_file.endswith('.gz'):
        open_file = lambda file: gzip.open(file, 'rt')
    else:
        open_file = open

    with open_file(anno_file) as f_in:
        for line in f_in:
            if not line.startswith('#'):
                data = line.rstrip('\n').split('\t')
                if data[0] != "chrY":
                    if data[2] == "gene":
                        attrs = get_attrs(data[8])

                        yield format_output(data, attrs)


# ---------- main ---------- #

with open(snakemake.output[0], 'w') as out:
    print(
        'chr',
        'start',
        'end',
        'strand',
        'gene_id',
        'gene_id_no_ver',
        'gene_version',
        'gene_name',
        'gene_type',
        sep='\t',
        file=out
    )

    for data in read_gene_data(snakemake.input[0]):
        print(*data, sep='\t', file=out)
