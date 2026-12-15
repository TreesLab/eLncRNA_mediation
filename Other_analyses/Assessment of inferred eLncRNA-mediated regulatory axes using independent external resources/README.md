# Assessment of inferred eLncRNA-mediated regulatory axes using independent external resources

## Run the analysis

Run from this directory with Snakemake and Python 3.12 available in the same environment.

```sh
python -m pip install -r Genomic_characterization_and_enrichment_sensitivity/requirements.txt
snakemake --cores 1
```

Place the two study inputs at the paths in [config.yaml](config.yaml) or
supply new paths with `--config`. The default target writes to `results/`.
For optional verification, obtain the archived comparison workbook separately.
Pass its path with the study input paths:

```sh
snakemake --cores 1 verify --config \
  "table_s3=/path/to/Additional file 4.xlsx" \
  "gtf=/path/to/gencode.v36.annotation.gtf.gz" \
  "reference=/path/to/genomic_enrichment_tables.xlsx"
```

With the study inputs configured in `config.yaml`, only the `reference`
override is needed for verification. The verification log is written to
`workbook_verified.txt` in the output directory and contains the matched
row count for each sheet.

## Input files

| Default path | Required data |
| --- | --- |
| `inputs/Additional file 4_TableS3_All_trios_BN_PCT_bidirectional.xlsx` | Additional file 4 (Table S3). `eLncRNA-eGene pairs`, columns A–K from row 3, provides the eLncRNA and eGene IDs and symbols (A–D), inference flags (E–F), and flags for LncRNA2Target, LncTarD, the reported union, and both ENCORI thresholds in the workbook (G–K). `BN+PCT+bidirectional inference` provides the eLncRNA ID (A), eGene ID (C), and QTL tissue (E) from row 6 for rows with column I equal to 1. |
| `inputs/gencode.v36.annotation.gtf.gz` | GENCODE v36 comprehensive gene annotation for the reference chromosomes (CHR), GRCh38.p13. Keep the file compressed. The script uses chromosome, feature type, start, end, strand, and the `gene_id` attribute for gene and exon records. [GENCODE release 36](https://www.gencodegenes.org/human/release_36.html) |
| `reference` (optional) | Archived comparison workbook supplied separately for the `verify` target. It supplies the expected headers, row order and cell values for the four output worksheets. |

## Workflow and outputs

| Rule | Inputs and outputs |
| --- | --- |
| `characterize_genomic_configuration` | Reads Table S3 and the GTF. Writes `genomic_summary.csv`, `axis_annotations.csv`, and `pair_annotations.csv`. |
| `analyze_enrichment` | Reads the three characterization CSVs. The enrichment tests use `lnc`, `inferred`, `mapped`, `body_overlap`, `divergent`, `LncRNA2Target`, `LncTarD`, `Union`, `ENCORI1`, and `ENCORI2` in the pair table. The other two tables supply the summary metrics and tissue-level axis annotations for the workbook. Writes `enrichment.csv` and `genomic_enrichment_tables.xlsx`. |
| `verify_workbook` | Compares the four generated sheets with the archived workbook using the existing cell-value checks. |

The workbook contains `Genomic summary`, `Enrichment sensitivity`, `Axis annotations`,
and `Unique pair annotations`. See the
[analysis notes](Genomic_characterization_and_enrichment_sensitivity/README.md)
for the statistical settings, direct script commands, and recorded comparison results.
