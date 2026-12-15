# Sensitivity analysis excluding complex LD regions

## Run with Snakemake

From this directory, install the pinned Python dependencies in the environment
that provides Snakemake. Obtain the GENCODE annotation and the prepared
study files described below. Supply the tissue-specific axes CSV and either
the prepared cancer-axis assignments CSV or revised Table S5 separately.

```sh
python -m pip install -r requirements.txt
snakemake --cores 1
```

The default target uses archived GRCh38 coordinates and writes the verified
five Table S3 rows to `results/archived/TableS3_LD_sensitivity.csv`.
To extract cancer-axis assignments from the revised Table S5 as part of the
workflow, supply the workbook path:

```sh
snakemake --cores 1 --config "table_s5=/path/to/Additional file 6.xlsx"
```

The `extract_assignments` rule reads `Tiered axes`, using the gene IDs (A, G),
tissue (M), matched cancer (O), cancer-axis label (BD), evidence tier (BE),
and direction tier (BJ) from row 4. It writes
`results/prepared/cancer_axis_assignments.csv`. The assignment CSV uses
`lnc`, `gene`, `tissue`, `cancer_axis`, `tier`, and `direction`.

To convert the intervals from the original assemblies, download both chain
files into `inputs/` and run `snakemake --cores 1 reconvert`. This target writes
`results/reconverted/TableS3_LD_sensitivity.csv`. Both targets use the same
axis exclusion and verification code. Edit [config.yaml](config.yaml) or use
`--config` to override individual paths. With `axes`, `gtf`, and `cancer_rows`
unset, the workflow reads those files from `input_dir`. Supply either
`table_s5` to generate assignments or `cancer_rows` to use an existing CSV.
Both coordinate targets require the archived region CSV for verification.

| Rule | Inputs and outputs |
| --- | --- |
| `extract_assignments` | Reads revised Table S5 and writes the prepared cancer-axis CSV when requested. |
| `recount_axes` | Reads the tissue-specific axes, cancer assignments, GTF, and either the archived region CSV or the two conversion chains. Writes `complex_ld_conversion_qc.csv` (region coordinates and conversion diagnostics), `complex_ld_exclusion_flags.csv` (one row per tissue-specific axis), and `complex_ld_retention_counts.csv` (seven scenarios). |
| `verify_retention` | Reads the archived region CSV, cancer assignments, and the three recount outputs. Verifies the region records and axis counts, then writes `TableS3_LD_sensitivity.csv`. |

## Analysis scope

These scripts reproduce the complex LD sensitivity analysis using the revised Table S5 with 641 direction-consistent axes. The workflow retains the archived coordinate-conversion, exclusion and counting rules and reads the revised Table S5 assignments. The five submission scenarios match the updated Table S3 `LD_sensitivity` worksheet.

## Scripts

| File | Purpose |
| --- | --- |
| `sensitivity_analysis_excluding_complex_ld_regions.py` | Converts the 34 long-range LD intervals to GRCh38, checks overlap with the 37 examined regions and recounts the retained axes. |
| `prepare_cancer_axis_inputs.py` | Extracts the existing cancer-axis assignments from the `Tiered axes` sheet of Table S5. Use this step to regenerate the prepared input. |
| `verify_complex_ld_sensitivity.py` | Checks the rerun against the recorded region coordinates, independently verifies the retained counts and writes the five Table S3 rows. |

## Inputs

Use the study inputs listed below. Input flags allow existing files to be used under their deposited names.

| Default path | Required contents |
| --- | --- |
| `inputs/tissue_specific_axes.csv` | The 6,664 prepared tissue-specific axes and supporting lead molQTL SNPs. The required columns are `lnc`, `gene`, `tissue`, and `supporting_SNPs` (semicolon-separated SNP identifiers with chromosome and position). Use `--axes` to select a different path. |
| `inputs/cancer_axis_assignments.csv` | The 9,329 records extracted from revised Table S5, covering 1,750 unique cancer-associated axes and 641 direction-consistent axes. Use `--cancer-rows` to select a different path. |
| `inputs/gencode.v36.annotation.gtf.gz` | Comprehensive reference-chromosome gene annotation for GRCh38. Use `--gtf` to select a different path. [GENCODE release 36](https://www.gencodegenes.org/human/release_36.html) |
| `inputs/hg18ToHg38.over.chain.gz`, `inputs/hg19ToHg38.over.chain.gz` | UCSC conversion chains for the NCBI36 and GRCh37 source intervals. [hg18 chains](https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/) · [hg19 chains](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/) |
| `reference/complex_ld_regions.csv` | The archived table of 37 original and converted intervals, required for verification. Keep `region`, `source_build`, `chr`, `source_start`, `source_end`, `start_GRCh38`, `end_GRCh38`, `mapped_fraction`, `chain_id`, `blocks`, `second_chain_fraction`, and `coordinate_convention` in the packaged row order. Use the verification script’s `--regions` option to select a different path. The 34 source intervals are embedded in the main script. [Genome Analysis Wiki revision 15179](https://genome.sph.umich.edu/w/index.php?title=Regions_of_high_linkage_disequilibrium_(LD)&oldid=15179) |

## Direct script commands

Run from the directory containing the scripts. Install the pinned dependencies:

```sh
python -m pip install -r requirements.txt
```

If you have the prepared cancer-axis assignments CSV, put it under `inputs/`.
To generate it from revised Table S5 (641 direction-consistent axes), run
this command before the main analysis:

```sh
python prepare_cancer_axis_inputs.py --table-s5 "Additional file 6_TableS5_Tiered eLncRNA-eGene-cancer axes_new.xlsx" --output inputs/cancer_axis_assignments.csv
```

Use the actual filename of the deposited Table S5. Download the GENCODE v36 comprehensive reference-chromosome GTF into `inputs/gencode.v36.annotation.gtf.gz` (or specify `--gtf`).

### Reproduce retention using archived GRCh38 coordinates

```sh
python sensitivity_analysis_excluding_complex_ld_regions.py --inputs inputs --output-dir results --archived-regions reference/complex_ld_regions.csv
python verify_complex_ld_sensitivity.py --inputs inputs --results results
```

### Recompute coordinate conversion from source intervals

Download both UCSC chain files listed above into `inputs/`, then run:

```sh
python sensitivity_analysis_excluding_complex_ld_regions.py --inputs inputs --output-dir results_reconverted
python verify_complex_ld_sensitivity.py --inputs inputs --results results_reconverted
```

The original conversion selects the highest-coverage same-chromosome chain and uses the envelope of mapped blocks. The seven scenarios include a sensitivity analysis restricted to long-range intervals with mapping coverage >=95%, plus the three named regions. An axis is excluded if either gene body or any supporting lead molQTL SNP overlaps an excluded interval. Cancer axes are counted uniquely among retained tissue-specific records, using the existing Table S5 assignments.

The archived-coordinate workflow was executed successfully using the supplied study inputs and GENCODE v36 annotation. The resulting counts and five submission-format rows are included in `reference/`. The verifier checks the archived coordinates and independently recounts the exclusion flags; in archived-coordinate mode this is not an independent chain conversion. The chain-reconversion workflow is retained but was not rerun in this packaging check. The supplied final Table S3 (Additional file 4_TableS3_All_trios_BN_PCT_bidirectional(6).xlsx), LD_sensitivity worksheet, was checked against the rerun: all 15 count/percentage cells and all 37 interval records (13 shared fields each) agree, allowing rounding of mapping fractions to nine decimal places. The baseline percentages are displayed as 100 in the workbook and 100.0 in the generated CSV. The Table S5 extraction was rerun and its CSV matched the archived study input byte for byte.

The prepared cancer assignments were extracted from the supplied Table S5 file `Additional file 6_TableS5_Tiered eLncRNA-eGene-cancer axes_new(3).xlsx` (9,329 records, 1,750 cancer-associated axes, 641 direction-consistent axes).
