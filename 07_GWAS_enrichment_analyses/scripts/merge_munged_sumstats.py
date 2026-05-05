import gzip
import shutil


def main():
    header = None

    with gzip.open(snakemake.output[0], 'wt') as out:
        for input_file in snakemake.input:
            with gzip.open(input_file, 'rt') as f:
                current_header = f.readline()

                if header is None:
                    header = current_header
                    out.write(header)
                elif current_header != header:
                    raise ValueError(
                        f'Header mismatch while merging {input_file}: '
                        f'expected {header.rstrip()}, got {current_header.rstrip()}'
                    )

                shutil.copyfileobj(f, out, length=1024 * 1024)


main()
