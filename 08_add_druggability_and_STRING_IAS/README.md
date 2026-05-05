# 08_add_druggability_and_STRING_IAS

## Purpose

Annotate mediation eGenes with druggability evidence and summarize their STRING interaction association scores (IAS) to druggable targets.

## Required inputs

Check `config.yaml` before running. The eGene input is user-editable; reference files are usually fixed.

| Path | Description |
| --- | --- |
| `input_eGene_file` in `config.yaml` | Mediation eGene list to annotate. |
| `refs/druggable_four_datasets.xlsx` | Integrated druggability annotation table. |
| `refs/STRING_protein_info_v12_ensembl102.txt` | STRING protein-to-Ensembl gene mapping. |
| `refs/9606.protein.links.v12.0.txt` | STRING human protein interaction links and combined scores. |

## Main workflow

| Snakefile | Purpose |
| --- | --- |
| `druggability.smk` | Add direct druggability flags and maximum STRING IAS to mediation eGenes. |

Useful aggregate targets:

| Target | Description |
| --- | --- |
| `all` | Final annotated eGene table. |

## Main outputs

| Path | Description |
| --- | --- |
| `results/mediation_add_druggable_STRING_IAS.xlsx` | Mediation eGenes annotated with druggability flags and maximum STRING IAS per druggable target set. |
| `results/mediation_add_druggable_STRING_IAS.xlsx.log` | Run summary with input row counts and STRING mapping counts. |

## Usage

Download the STRING links reference before running, if it is not already present:

```bash
cd refs
./download.sh
cd ..
```

Run the workflow:

```bash
snakemake -s druggability.smk --use-apptainer --cores 1
```

To list available aggregate targets:

```bash
snakemake -s druggability.smk --list-rules | grep '^all'
```

## Notes

STRING `combined_score` is divided by 1000 before export. Druggability flags are `1` for matched genes and missing for unmatched genes. Highest-scoring STRING target ties are resolved by selecting the alphabetically first `protein2`. The Python script requires `pandas` with Excel support, such as `openpyxl`.
