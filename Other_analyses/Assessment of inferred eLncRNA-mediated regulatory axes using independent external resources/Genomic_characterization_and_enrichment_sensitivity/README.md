# Genomic configuration and enrichment sensitivity analysis

See the [workflow README](../README.md) for the Snakemake entry point.

Manuscript Methods section: **Assessment of inferred eLncRNA-mediated regulatory axes using independent external resources**.

The two entry-point scripts reproduce the 26 November 2026 analysis locally. The Excel export was reimplemented from the four archived worksheets and verified against their cell values. Workbook formatting and file metadata may differ from the reference.

## Inputs

Obtain Table S3 and the GENCODE annotation separately. The paths below are relative to the directory containing the scripts. You can pass different paths or filenames with `--table-s3` and `--gtf`.

| Path | Source and contents used |
| --- | --- |
| `inputs/Additional file 4_TableS3_All_trios_BN_PCT_bidirectional.xlsx` | Obtain Table S3 from the article's Additional file 4. `eLncRNA-eGene pairs`, columns A–K from row 3, supplies unique pairs, inferred-group flags, and the five external-resource flags. `BN+PCT+bidirectional inference` supplies the eLncRNA ID (A), eGene ID (C), and QTL tissue (E) from row 6 onward for axes with column I equal to 1. |
| `inputs/gencode.v36.annotation.gtf.gz` | Download the GTF for **Comprehensive gene annotation**, region **CHR**, from [GENCODE Human Release 36 (GRCh38.p13)](https://www.gencodegenes.org/human/release_36.html). Keep the file compressed. |
| `--reference /path/to/genomic_enrichment_tables.xlsx` | Archived comparison workbook supplied separately for optional cell-value verification. |

## Run

The verification environment used Python 3.12 with the package versions pinned in `requirements.txt`.

```sh
python -m pip install -r requirements.txt
python Genomic_characterization.py --table-s3 "inputs/Additional file 4_TableS3_All_trios_BN_PCT_bidirectional.xlsx" --gtf inputs/gencode.v36.annotation.gtf.gz --output-dir results
python Genomic_enrichment_sensitivity.py --output-dir results
```

`Genomic_characterization.py` writes the genomic summary, axis annotations, and unique pair annotations as CSVs. `Genomic_enrichment_sensitivity.py` reads those files, writes `enrichment.csv`, then writes the four worksheets to `results/genomic_enrichment_tables.xlsx`.

To compare the regenerated workbook with the reference, use the following command in place of the second command above.

```sh
python Genomic_enrichment_sensitivity.py --output-dir results --reference "/path/to/genomic_enrichment_tables.xlsx"
```

## Archived analysis settings

- Match versioned Ensembl gene IDs to the GTF. Gene-level TSS is the annotated start on `+` or the end on `-`. Compute absolute TSS distances only within a chromosome.
- Use inclusive gene-body intervals and the union of annotated exon intervals over all transcripts. A divergent pair is on the same chromosome, has opposite strands in head-to-head orientation, and has TSS distance at most 1,000 bp.
- The filtered analysis excludes unmapped pairs and pairs with gene-body overlap or divergent configuration. Apply the same rule to inferred and background groups.
- Compute the two-sided Fisher exact P value and conditional odds ratio with an exact 95% confidence interval for each of the five external resources, in the original resource order, first for the original pair set and then for the filtered set.
- Within each eLncRNA, the null overlap count follows a hypergeometric distribution for sampling the observed number of inferred pairs without replacement from its candidate pairs. Convolve these distributions and sum the probability at or above the observed total. Simulate the aggregate number of exceedances among 1,000,000 independent draws from that null with one binomial draw per analysis row. The original NumPy generator uses seed `20261126` once across all ten rows. The empirical P value is `(exceedances + 1) / 1,000,001`.

## Workbook validation

The validation compares worksheet names, row order, headers, all annotation cells, and all summary counts. For enrichment statistics, the comparison uses relative tolerance `1e-12` for numerical precision across SciPy and Excel serialization. The enrichment CSV includes the raw Monte Carlo exceedance counts.

| Worksheet | Matched data rows |
| --- | ---: |
| Genomic summary | 13 |
| Enrichment sensitivity | 10 |
| Axis annotations | 6,664 |
| Unique pair annotations | 98,285 |

All 27,235 versioned Ensembl IDs mapped to the GENCODE v36 annotation. The ten enrichment rows also matched the archived execution log, including all raw Monte Carlo exceedance counts. The two annotation CSVs and enrichment CSV matched byte for byte when the archived script was rerun in the same environment with only its input and output paths redirected.
