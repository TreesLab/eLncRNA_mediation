"""Prepare source tables and sample-level caches for the 6,664 reported axes."""

import gzip
import io
import os
import re
import sys
import zipfile
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python_deps"))

import numpy as np
import openpyxl
import pandas as pd

BASE = Path(os.environ.get("CONFOUND_INPUT_DIR", str(ROOT / "inputs")))
ADD = Path(os.environ.get("CONFOUND_ADDITIONAL_FILES", str(BASE / "additional_files")))
CACHE = Path(os.environ.get("CONFOUND_CACHE_DIR", ROOT / "cache"))
RES = Path(os.environ.get("CONFOUND_RESULTS_DIR", ROOT / "results"))


def norm(tissue):
    return re.sub("[^a-z0-9]", "", str(tissue).lower().replace("tcga-", ""))


def donor(sample_id):
    if sample_id.startswith("GTEX"):
        return "-".join(sample_id.split("-")[:2])
    return sample_id[:12]


def save(table, filename):
    table.to_csv(RES / filename, sep="\t", index=False)


def source_tables():
    table_s3 = openpyxl.load_workbook(
        ADD / "Additional file 4_TableS3_All_trios_BN_PCT_bidirectional.xlsx",
        read_only=True,
        data_only=True,
    )
    # The ninth column flags eLncRNA-mediated axes in the integrated inference.
    axis_records = []
    inference_sheet = table_s3["BN+PCT+bidirectional inference"]
    for row in inference_sheet.iter_rows(min_row=6, max_col=20, values_only=True):
        if row[8] != 1:
            continue
        tissue = row[4]
        axis_records.append({
            "tissue": tissue,
            "key": norm(tissue),
            "L": row[0],
            "L_symbol": row[1],
            "E": row[2],
            "E_symbol": row[3],
            "original_A": row[5],
            "original_B": row[6],
            "original_dual_consistent": row[11],
        })

    axes = pd.DataFrame(axis_records).drop_duplicates(["key", "L", "E"])
    assert len(axes) == 6664, len(axes)
    axes["axis_id"] = [f"AX{index:05d}" for index in range(1, len(axes) + 1)]
    axis_ids = {(axis.key, axis.L, axis.E): axis.axis_id for axis in axes.itertuples()}

    trio_records = []
    branch_sheets = (
        ("A", "lnc-eQTL_eLncRNA_eGene", "lncQTL_eLncRNA_eGene"),
        ("B", "pc-eQTL_eGene_eLncRNA", "eQTL_eGene_eLncRNA"),
    )
    for branch, deposited_name, legacy_name in branch_sheets:
        sheet_name = deposited_name if deposited_name in table_s3.sheetnames else legacy_name
        for row in table_s3[sheet_name].iter_rows(min_row=3, max_col=18, values_only=True):
            tissue, cis_gene, trans_gene = row[0], row[3], row[5]
            if not tissue or not cis_gene or not trans_gene:
                continue
            # Branch A starts at the lncRNA QTL and branch B starts at the PCG QTL.
            if branch == "A":
                lncrna, egene = cis_gene, trans_gene
            else:
                lncrna, egene = trans_gene, cis_gene
            tissue_key = norm(tissue)
            axis_id = axis_ids.get((tissue_key, lncrna, egene))
            if axis_id:
                trio_records.append({
                    "axis_id": axis_id,
                    "key": tissue_key,
                    "tissue": tissue,
                    "branch": branch,
                    "SNP": row[1],
                    "original_SNP": row[2],
                    "L": lncrna,
                    "E": egene,
                    "original_bn": row[10],
                    "original_rho": row[11],
                    "original_p": row[12],
                    "original_partial_rho": row[14],
                    "original_partial_p": row[15],
                    "original_passed_model": row[17],
                })
        print("SOURCE_BRANCH", branch, len(trio_records), flush=True)

    table_s3.close()
    trios = pd.DataFrame(trio_records)
    assert not trios.duplicated(["axis_id", "branch"]).any()
    save(axes, "original_axes.tsv")
    save(trios, "original_trios.tsv")

    table_s5 = openpyxl.load_workbook(
        ADD / "Additional file 6_TableS5_Tiered eLncRNA-eGene-cancer axes_new.xlsx",
        read_only=True,
        data_only=True,
    )
    tier_records = []
    gene_coordinates = {}
    for row in table_s5["Tiered axes"].iter_rows(min_row=4, max_col=71, values_only=True):
        lncrna, egene, tissue = row[0], row[6], row[12]
        if not lncrna or not egene or not tissue:
            continue
        # Table S5 starts with two six-column gene blocks, lncRNA first.
        for offset in (0, 6):
            gene, symbol, chromosome, start, end, strand = row[offset : offset + 6]
            if chromosome is not None and start is not None:
                gene_coordinates[gene] = {
                    "gene": gene,
                    "symbol": symbol,
                    "chrom": str(chromosome).removeprefix("chr"),
                    "start": int(start),
                    "end": int(end),
                    "strand": strand,
                }
        tissue_key = norm(tissue)
        axis_id = axis_ids.get((tissue_key, lncrna, egene))
        if axis_id:
            tier_records.append({
                "axis_id": axis_id,
                "key": tissue_key,
                "L": lncrna,
                "E": egene,
                "cancer": row[14],
                "original_pair_rho": row[15],
                "cancer_axis": row[55],
                "evidence_tier": row[56],
                "direction_tier": row[61],
                "consistency_type": row[62],
            })
    table_s5.close()

    save(pd.DataFrame(tier_records), "original_tiers.tsv")
    save(pd.DataFrame(gene_coordinates.values()), "gene_coordinates_hg38.tsv")
    print(
        "AXES", len(axes), "TRIOS", len(trios),
        "COORDS", len(gene_coordinates), "TIERS_ROWS", len(tier_records),
        flush=True,
    )
    return axes, trios


def covariates():
    for archive_name in ("TCGA_covariates.zip", "GTEx_covariates.zip"):
        with zipfile.ZipFile(BASE / archive_name) as archive:
            for member in archive.namelist():
                if not member.endswith(".txt"):
                    continue
                tissue_name = Path(member).name.split(".v8")[0].split(".cov")[0]
                tissue_key = norm(tissue_name)
                with archive.open(member) as source:
                    table = pd.read_csv(source, sep="\t", index_col=0).T
                table.index = table.index.astype(str)
                table.to_csv(CACHE / f"{tissue_key}.cov.tsv", sep="\t")


def expression(axes):
    genes_by_tissue = {
        tissue_key: set(tissue_axes.L) | set(tissue_axes.E)
        for tissue_key, tissue_axes in axes.groupby("key")
    }
    # Include the competing mediators and independent tuft markers when present.
    extra_symbols = {
        "COLCA1", "POU2AF2", "POU2AF3", "C11orf53", "COLCA2", "POU2F3",
        "TRPM5", "AVIL", "GFI1B", "DCLK1", "IL17RB", "SOX9",
    }

    with (
        zipfile.ZipFile(BASE / "TCGA_tpm_lnc.zip") as lncrna_archive,
        zipfile.ZipFile(BASE / "TCGA_tpm_pc.zip") as pcg_archive,
    ):
        tcga_keys = {
            norm(Path(member).name.split(".tpm")[0])
            for member in lncrna_archive.namelist()
            if member.endswith(".txt")
        }
        for tissue_key in sorted(genes_by_tissue.keys() & tcga_keys):
            cache_path = CACHE / f"{tissue_key}.expr.npz"
            if cache_path.exists():
                continue
            needed_genes = genes_by_tissue[tissue_key]
            values = {}
            samples = None
            for archive in (lncrna_archive, pcg_archive):
                member = next(
                    name for name in archive.namelist()
                    if norm(Path(name).name.split(".tpm")[0]) == tissue_key
                )
                with io.TextIOWrapper(archive.open(member)) as source:
                    source_samples = source.readline().rstrip().split("\t")[1:]
                    if samples is not None:
                        assert samples == source_samples
                    samples = source_samples
                    for line in source:
                        gene = line.split("\t", 1)[0]
                        if gene in needed_genes:
                            values[gene] = np.asarray(line.rstrip().split("\t")[1:], float)
            genes = sorted(values)
            np.savez_compressed(
                cache_path,
                X=np.array([values[gene] for gene in genes]),
                genes=genes,
                samples=samples,
                symbols=[""] * len(genes),
            )
            print("EXPR", tissue_key, len(genes), "missing", len(needed_genes - values.keys()), flush=True)

    for archive_name in ("GTEx_tpm_1.zip", "GTEx_tpm_2.zip", "GTEx_tpm_3.zip"):
        with zipfile.ZipFile(BASE / archive_name) as archive:
            for member in archive.namelist():
                if not member.endswith(".gz"):
                    continue
                filename = Path(member).name
                tissue_key = norm(filename.removeprefix("gene_tpm_2017-06-05_v8_").removesuffix(".gct.gz"))
                # Accept a filename prefix only when it matches a single known tissue.
                candidates = [key for key in genes_by_tissue if norm(filename).startswith(key)]
                if tissue_key not in genes_by_tissue and len(candidates) == 1:
                    tissue_key = candidates[0]
                if tissue_key not in genes_by_tissue:
                    print("UNRECOGNIZED_EXPR", member, tissue_key, flush=True)
                    continue

                cache_path = CACHE / f"{tissue_key}.expr.npz"
                if cache_path.exists():
                    with np.load(cache_path) as cached:
                        if "source_gene_ids" in cached:
                            continue

                needed_genes = genes_by_tissue[tissue_key]
                values = {}
                symbols = {}
                source_gene_ids = {}
                # Match Ensembl IDs without their version suffixes, and record the source ID.
                genes_by_stable_id = {gene.split(".")[0]: gene for gene in needed_genes}
                with gzip.open(archive.open(member), "rt") as source:
                    source.readline()
                    source.readline()
                    header = source.readline().rstrip().split("\t")
                    sample_columns = [index for index, label in enumerate(header) if label.startswith("GTEX-")]
                    samples = [header[index] for index in sample_columns]
                    for line in source:
                        fields = line.rstrip().split("\t")
                        source_gene_id, symbol = fields[1], fields[2]
                        if "_PAR_Y" in source_gene_id:
                            continue
                        gene = genes_by_stable_id.get(source_gene_id.split(".")[0], source_gene_id)
                        if gene in needed_genes or symbol in extra_symbols:
                            assert gene not in values, (tissue_key, gene, "ambiguous stable Ensembl ID")
                            values[gene] = np.asarray([fields[index] for index in sample_columns], float)
                            symbols[gene] = symbol
                            source_gene_ids[gene] = source_gene_id
                genes = sorted(values)
                np.savez_compressed(
                    cache_path,
                    X=np.array([values[gene] for gene in genes]),
                    genes=genes,
                    samples=samples,
                    symbols=[symbols[gene] for gene in genes],
                    source_gene_ids=[source_gene_ids[gene] for gene in genes],
                )
                print("EXPR", tissue_key, len(genes), "missing", len(needed_genes - values.keys()), flush=True)


def genotypes(trios):
    with zipfile.ZipFile(BASE / "genotyped data_subset.zip") as archive:
        for member in archive.namelist():
            tissue_key = norm(Path(member).name.removesuffix(".vcf.gz"))
            tissue_trios = trios[trios.key == tissue_key]
            snp_lookup = {str(trio.SNP): trio.SNP for trio in tissue_trios.itertuples()}
            snp_lookup.update({str(trio.original_SNP): trio.SNP for trio in tissue_trios.itertuples()})
            dosages = {}
            with gzip.open(archive.open(member), "rt") as source:
                for line in source:
                    if line.startswith("##"):
                        continue
                    fields = line.rstrip().split("\t")
                    if line.startswith("#CHROM"):
                        samples = fields[9:]
                        continue
                    chromosome, position, variant_id, ref, alt = fields[:5]
                    coordinate_id = f"chr{chromosome.removeprefix('chr')}_{position}_{ref}_{alt}"
                    snp = snp_lookup.get(variant_id) or snp_lookup.get(coordinate_id)
                    if snp:
                        # Sum the called alleles in the VCF genotype field to get dosage.
                        calls = [field.split(":")[0] for field in fields[9:]]
                        dosage = np.array([
                            np.nan if "." in call else sum(map(int, re.split("[|/]", call)))
                            for call in calls
                        ], float)
                        if snp in dosages:
                            assert np.array_equal(dosages[snp], dosage, equal_nan=True)
                        dosages[snp] = dosage
            snps = sorted(dosages)
            np.savez_compressed(
                CACHE / f"{tissue_key}.geno.npz",
                G=np.array([dosages[snp] for snp in snps]),
                snps=snps,
                samples=samples,
            )
            assert set(tissue_trios.SNP) <= dosages.keys(), tissue_key
            print("GENO", tissue_key, len(snps), flush=True)


def composition():
    sample_attributes = pd.read_csv(
        BASE / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt",
        sep="\t",
        low_memory=False,
    ).set_index("SAMPID")
    selected_tables = [
        "Data4.csv", "Data5.csv", "Data6.csv", "Data7.csv", "Data8.csv",
        "Data10.csv", "Data11.csv", "Data12.csv", "Data13.csv", "Data15.csv", "Data16.csv",
    ]
    composition_path = (
        BASE / "GTEx cell composition"
        / "Cellular deconvolution of GTEx tissues powers discovery of disease and cell-type associated regulatory variants"
        / "Data4_17.zip"
    )
    source_records = []
    with zipfile.ZipFile(composition_path) as archive:
        for member in selected_tables:
            with archive.open(member) as source:
                estimates = pd.read_csv(source)
            estimates = estimates.set_index("Input.Sample").drop(columns=["P.value"])
            estimates.columns = ["cell_" + name for name in estimates.columns]
            tissues = sample_attributes.reindex(estimates.index).SMTSD
            for tissue, sample_ids in tissues.groupby(tissues).groups.items():
                tissue_key = norm(tissue)
                tissue_estimates = estimates.loc[sample_ids]
                tissue_estimates.index = [donor(sample_id) for sample_id in tissue_estimates.index]
                assert not tissue_estimates.index.duplicated().any(), (member, tissue)
                tissue_estimates.to_csv(CACHE / f"{tissue_key}.cells.tsv", sep="\t")
                source_records.append({
                    "key": tissue_key,
                    "tissue": tissue,
                    "file": member,
                    "n_samples": len(tissue_estimates),
                    "cell_types": ";".join(tissue_estimates.columns),
                })
    save(pd.DataFrame(source_records), "cell_composition_sources.tsv")

    # The primary TCGA composition covariates are ESTIMATE scores and ABSOLUTE purity.
    estimate_scores = pd.read_csv(BASE / "TCGA_ESTIMATE_scores.csv").set_index("Patient_ID")
    estimate_scores = estimate_scores[["StromalScore", "ImmuneScore"]]
    purity_calls = pd.read_csv(
        BASE / "TCGA ABSOLUTE purity/TCGA_mastercalls.abs_tables_JSedit.fixed.txt",
        sep="\t",
    )
    purity_calls = purity_calls[
        (purity_calls["call status"] == "called") & purity_calls["array"].str[13:15].eq("01")
    ].copy()
    purity_calls["pid"] = purity_calls["array"].str[:12]
    patient_purity = purity_calls.groupby("pid").purity.agg(["min", "max", "mean"])
    patient_purity = patient_purity[np.isclose(patient_purity["min"], patient_purity["max"])]
    extra_covariates = estimate_scores.join(patient_purity["mean"].rename("ABSOLUTE_purity"))
    extra_covariates.to_csv(CACHE / "tcga.extra.tsv", sep="\t")

    subtypes = pd.read_csv(BASE / "TCGASubtype.20170308.tsv", sep="\t", keep_default_na=False)
    sample_ids = subtypes["pan.samplesID"].str
    subtypes = subtypes[(sample_ids.len() == 12) | (sample_ids[13:15] == "01")].copy()
    subtypes["pid"] = subtypes["pan.samplesID"].str[:12]
    # Keep a patient's observed subtype only when the available annotations agree.
    subtypes = subtypes[~subtypes.Subtype_mRNA.isin(["", "NA", "N/A", "Not Available"])]
    labels = subtypes.groupby("pid").Subtype_mRNA.agg(
        lambda values: next(iter(set(values))) if len(set(values)) == 1 else np.nan
    ).dropna()
    labels.to_csv(CACHE / "tcga.subtypes.tsv", sep="\t")


def main():
    CACHE.mkdir(parents=True, exist_ok=True)
    RES.mkdir(parents=True, exist_ok=True)
    axes, trios = source_tables()
    covariates()
    composition()
    genotypes(trios)
    expression(axes)
    print("PREPARATION_COMPLETE", flush=True)


if __name__ == "__main__":
    main()
