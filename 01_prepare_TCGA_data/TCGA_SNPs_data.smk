import csv
import re


configfile: "config.yaml"


rule all:
    input:
        expand(
            [
                "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE.fix_ref_alt.maf.vcf.gz",
                "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE.fix_ref_alt.maf.txt",
                "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE_PC5.loadings.tsv",
            ],
            cancer_type=config['TCGA_list'],
        )


# 0 Download TCGA birdseed files


# 1.1 generate .gens files

with open(config['TCGA_birdseed_file_list']) as f_in:
    reader = csv.DictReader(f_in, delimiter='\t')

    birdseed_files = {}
    for data in reader:
        if data['Project ID'] not in birdseed_files:
            birdseed_files[data['Project ID']] = {
                'case_ids': [],
                'file_ids': [],
                'file_names': [],
                'file_paths': []
            }

        birdseed_files[data['Project ID']]['case_ids'] += [data['Case ID']]
        birdseed_files[data['Project ID']]['file_ids'] += [data['File ID']]
        birdseed_files[data['Project ID']]['file_names'] += [data['File Name']]
        birdseed_files[data['Project ID']]['file_paths'] += [data['Path']]


def get_birdseed_file(wildcards):
    cancer_data = birdseed_files[wildcards.cancer_type]

    file_id_index = cancer_data['file_ids'].index(wildcards.file_id)
    file_name_index = cancer_data['file_names'].index(wildcards.file_name)
    assert file_id_index == file_name_index

    file_path = cancer_data['file_paths'][file_id_index]

    return file_path


rule create_three_digits_file:
    input:
        get_birdseed_file
    output:
        temp("gens_file/{cancer_type}/3_digits/{file_id}/{file_name}.3_digits")
    shell:
        "cat {input[0]} | sed '1,2d' |"
        " awk -F'\t' '($2==0){{print \"1 0 0\"}}($2==1){{print \"0 1 0\"}}($2==2){{print \"0 0 1\"}}($2==-1){{print \"  \"}}'"
        " > {output[0]}"


def get_gens_files(wildcards):
    cancer_data = birdseed_files[wildcards.cancer_type]

    gens_files = [
        f"gens_file/{wildcards.cancer_type}/3_digits/{file_id}/{file_name}.3_digits"
        for file_id, file_name in zip(cancer_data['file_ids'], cancer_data['file_names'])
    ]

    return gens_files


rule generate_gens_file_from_birdseed:
    input:
        SNP_array_info = config['SNP_array_info'],
        gens_files = get_gens_files
    output:
        "gens_file/{cancer_type}/{cancer_type}.all.gens"
    shell:
        "paste -d ' ' {input.SNP_array_info} {input.gens_files} > {output[0]}"


# 1.2 split by chromosome

rule split_gens_file_by_chromosome:
    input:
        "gens_file/{cancer_type}/{cancer_type}.all.gens"
    output:
        "gens_file/{cancer_type}/split_chrs/{cancer_type}.chr{chr_}.gens"
    params:
        chr_ = lambda wildcards: wildcards.chr_
    shell:
        "cat {input[0]} | awk '$3==chr' chr={params.chr_} | cut -d ' ' -f '-2,4-' > {output[0]}"


# 2. run impute2 (prephasing)

with open(config['impute2_chunk_file']) as f_in:
    reader = csv.reader(f_in, delimiter='\t')
    chr_chunks = {}
    for data in reader:
        chr_chunks[data[0]] = list(zip(data[1:-1], data[2:]))


rule run_impute2_prephasing:
    input:
        gens_file = "gens_file/{cancer_type}/split_chrs/{cancer_type}.chr{chr_}.gens",
    output:
        "impute2_results/{cancer_type}/{cancer_type}.chr{chr_}.prephasing.impute2"
    log:
        "impute2_results/{cancer_type}/{cancer_type}.chr{chr_}.prephasing.impute2.log"
    container:
        "docker://treeslab/toolbox:0.3.0"
    params:
        map_file = lambda wildcards: config['1000GP_Phase3']['map_files'].format(wildcards.chr_),
        chr_start = lambda wildcards: chr_chunks[f"chr{wildcards.chr_}"][0][0],
        chr_end = lambda wildcards: chr_chunks[f"chr{wildcards.chr_}"][-1][1],
        seed = 12345
    shell:
        "impute2 -prephase_g "
        "        -m {params.map_file} "
        "        -g {input.gens_file} "
        "        -int {params.chr_start} {params.chr_end} "
        "        -allow_large_regions "
        "        -Ne 20000 "
        "        -seed {params.seed} "
        "        -o {output[0]}"
        " 2>&1 > {log}"


rule all_prephasing_results:
    input:
        expand(
            "impute2_results/{cancer_type}/{cancer_type}.chr{chr_}.prephasing.impute2",
            cancer_type=config['TCGA_list'],
            chr_=list(range(1, 23)),
        )




# 3. run impute2 (imputation)
# 3.1 impute chunk

rule run_impute2_imputation:
    input:
        "impute2_results/{cancer_type}/{cancer_type}.chr{chr_}.prephasing.impute2"
    output:
        "impute2_results/{cancer_type}/{cancer_type}.chr{chr_}.phased.chunk{chunk_i}.impute2"
    log:
        "impute2_results/{cancer_type}/{cancer_type}.chr{chr_}.phased.chunk{chunk_i}.impute2.log"
    container:
        "docker://treeslab/toolbox:0.3.0"
    params:
        map_file = lambda wildcards: config['1000GP_Phase3']['map_files'].format(wildcards.chr_),
        hap_file = lambda wildcards: config['1000GP_Phase3']['hap_files'].format(wildcards.chr_),
        legend_file = lambda wildcards: config['1000GP_Phase3']['legend_files'].format(wildcards.chr_),
        chr_chunk = lambda wildcards: chr_chunks[f"chr{wildcards.chr_}"][int(wildcards.chunk_i) - 1],
        seed = 12345
    shell:
        "impute2 -use_prephased_g "
        "        -m {params.map_file} "
        "        -h {params.hap_file} "
        "        -l {params.legend_file} "
        "        -known_haps_g {input[0]}_haps "
        "        -int {params.chr_chunk} "
        "        -allow_large_regions "
        "        -Ne 20000 "
        "        -seed {params.seed} "
        "        -o {output[0]}"
        "        -phase "
        " 2>&1 > {log}"


# 3.2 merge chunk

def get_chunk_files(wildcards):
    chr_ = wildcards.chr_
    num_chunks = len(chr_chunks[f"chr{chr_}"])

    chunk_files = [
        f"impute2_results/{{cancer_type}}/{{cancer_type}}.chr{chr_}.phased.chunk{chunk_i}.impute2"
        for chunk_i in range(1, num_chunks + 1)
    ]

    return chunk_files


rule merge_chunks_for_imputation_results:
    input:
        get_chunk_files
    output:
        "impute2_results/{cancer_type}/{cancer_type}.chr{chr_}.phased.impute2"
    shell:
        "cat {input} > {output[0]}"


rule merge_chunks_for_imputation_results_info:
    input:
        get_chunk_files
    output:
        "impute2_results/{cancer_type}/{cancer_type}.chr{chr_}.phased.impute2_info"
    params:
        info_files = lambda wildcards, input: [f'{file}_info' for file in input]
    shell:
        # "awk 'NR==1 || FNR>1' {input} > {output[0]}"
        "awk 'FNR>1' {params.info_files} > {output[0]}"


rule all_imputation_results:
    input:
        expand(
            [
                "impute2_results/{cancer_type}/{cancer_type}.chr{chr_}.phased.impute2",
                "impute2_results/{cancer_type}/{cancer_type}.chr{chr_}.phased.impute2_info",
            ],
            cancer_type=config['TCGA_list'],
            chr_=list(range(1, 23)),
        )


# 4. filter impute2 results

rule filter_impute2_results:
    input:
        "impute2_results/{cancer_type}/{cancer_type}.chr{chr_}.phased.impute2",
        "impute2_results/{cancer_type}/{cancer_type}.chr{chr_}.phased.impute2_info"
    output:
        "impute2_results/{cancer_type}/{cancer_type}.chr{chr_}.phased.impute2.filtered"
    params:
        chr_ = lambda wildcards: wildcards.chr_
    shell:
        "paste -d ' ' {input[1]} {input[0]} "
        "  | awk '(length($4)==1) && (length($5)==1)' "
        "  | awk '($7>=0.4) && (($6>=0.05) && ($6<=0.95)) && ($8>=0.9)' "
        "  | cut -d ' ' -f '13-' "
        "  | awk '{{if($2==\"NA\"){{$2=$1}}; $1=CHR; print $0}}' CHR={params.chr_} "
        " > {output[0]}"


rule all_filtered_imputation_results:
    input:
        expand(
            "impute2_results/{cancer_type}/{cancer_type}.chr{chr_}.phased.impute2.filtered",
            cancer_type=config['TCGA_list'],
            chr_=list(range(1, 23)),
        )



# 5.1 convert to PLINK format

rule generate_sample_list:
    input:
        config['TCGA_birdseed_file_list']
    output:
        "impute2_results/{cancer_type}/{cancer_type}.samples"
    params:
        type_ = lambda wildcards: wildcards.cancer_type
    shell:
        "cat {input[0]} "
        "  | awk -F'\t' '$1==TYPE' TYPE={params.type_} "
        "  | cut -f '2' "
        "  | nl "
        "  | awk 'BEGIN{{OFS=\"\t\"; print \"ID_1\tID_2\tmissing\"; print \"0\t0\t0\"}}{{print $2, $1, 0}}' "
        " > {output[0]}"


rule convert_impute2_results_to_PLINK_format:
    input:
        "impute2_results/{cancer_type}/{cancer_type}.chr{chr_}.phased.impute2.filtered",
        "impute2_results/{cancer_type}/{cancer_type}.samples"
    output:
        "impute2_results/{cancer_type}/{cancer_type}.chr{chr_}.bed"
    container:
        "docker://treeslab/toolbox:0.3.0"
    params:
        out_prefix = lambda wildcards, output: re.sub(r'\.bed$', '', output[0])
    shell:
        "plink --gen {input[0]} --sample {input[1]} --make-bed --out {params.out_prefix} > /dev/null"


# 5.2 merge chromosomes

rule generate_bfiles_list:
    input:
        expand(
            "impute2_results/{cancer_type}/{cancer_type}.chr{chr_}.bed",
            cancer_type="{cancer_type}",
            chr_=list(range(1, 23))
        )
    output:
        "impute2_results/{cancer_type}/{cancer_type}.chr_bfiles.txt"
    shell:
        "echo {input} | tr ' ' '\n' | sed 's/\\.bed$//g' "
        "  | awk '{{print $1\".bed\t\"$1\".bim\t\"$1\".fam\"}}' "
        " > {output[0]}"


rule merge_bfiles:
    input:
        "impute2_results/{cancer_type}/{cancer_type}.chr_bfiles.txt"
    output:
        "impute2_results/{cancer_type}/{cancer_type}.bed",
        "impute2_results/{cancer_type}/{cancer_type}.bim"
    container:
        "docker://treeslab/toolbox:0.3.0"
    params:
        out_prefix = lambda wildcards, output: re.sub(r'\.bed$', '', output[0])
    shell:
        "plink --merge-list {input[0]} --make-bed --out {params.out_prefix} 2> /dev/null > /dev/null"



# 6. liftOver to hg38

rule get_SNP_positions:
    input:
        "impute2_results/{cancer_type}/{cancer_type}.bim"
    output:
        "impute2_results/{cancer_type}/{cancer_type}.bim.tsv"
    shell:
        "cat {input[0]} | awk -F'\t' '{{print \"chr\"$1\"\t\"$4-1\"\t\"$4\"\t\"$2}}' > {output[0]}"


rule liftOver_to_hg38:
    input:
        "impute2_results/{cancer_type}/{cancer_type}.bim.tsv"
    output:
        "impute2_results/{cancer_type}/{cancer_type}.bim.hg38.tsv"
    container:
        "docker://treeslab/toolbox:0.3.0"
    params:
        chain_file = config['chain_file']
    shell:
        "liftOver {input[0]} {params.chain_file} {output[0]} {output[0]}.unmapped"


rule keep_autosome_only:
    input:
        "impute2_results/{cancer_type}/{cancer_type}.bim.hg38.tsv"
    output:
        "impute2_results/{cancer_type}/{cancer_type}.bim.hg38.auto.tsv"
    shell:
        "cat {input[0]} | sed 's/^chr//g' | awk -F'\t' '$1~/^[0-9]+$/' > {output[0]}"


rule get_updated_SNPs_ids:
    input:
        "impute2_results/{cancer_type}/{cancer_type}.bim.hg38.auto.tsv"
    output:
        temp("impute2_results/{cancer_type}/{cancer_type}.bim.hg38.auto.tsv.SNP_ids")
    shell:
        "cat {input[0]} | cut -f '4' > {output[0]}"


rule retain_updated_SNPs:
    input:
        bfile = "impute2_results/{cancer_type}/{cancer_type}.bed",
        hg38_SNPs_ids = "impute2_results/{cancer_type}/{cancer_type}.bim.hg38.auto.tsv.SNP_ids"
    output:
        "impute2_results/{cancer_type}/{cancer_type}_hg38.bed"
    container:
        "docker://treeslab/toolbox:0.3.0"
    params:
        bfile_prefix = lambda wildcards, input: re.sub(r'\.bed$', '', input.bfile),
        out_prefix = lambda wildcards, output: re.sub(r'\.bed$', '', output[0])
    shell:
        "plink --bfile {params.bfile_prefix} "
        "      --extract {input.hg38_SNPs_ids} "
        "      --make-bed "
        "      --out {params.out_prefix} "
        " 2> /dev/null > /dev/null"


rule get_updated_SNPs_pos:
    input:
        "impute2_results/{cancer_type}/{cancer_type}.bim.hg38.auto.tsv"
    output:
        temp("impute2_results/{cancer_type}/{cancer_type}.bim.hg38.auto.tsv.pos")
    shell:
        "cat {input[0]} | awk -F'\t' '{{print $4\"\t\"$3}}' > {output[0]}"


rule update_SNPs_position:
    input:
        bfile = "impute2_results/{cancer_type}/{cancer_type}_hg38.bed",
        hg38_SNPs_pos = "impute2_results/{cancer_type}/{cancer_type}.bim.hg38.auto.tsv.pos"
    output:
        "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos.bed"
    container:
        "docker://treeslab/toolbox:0.3.0"
    params:
        bfile_prefix = lambda wildcards, input: re.sub(r'\.bed$', '', input.bfile),
        out_prefix = lambda wildcards, output: re.sub(r'\.bed$', '', output[0])
    shell:
        "plink --bfile {params.bfile_prefix} "
        "      --update-map {input.hg38_SNPs_pos} "
        "      --make-bed "
        "      --out {params.out_prefix} "
        " 2> /dev/null > /dev/null"


rule get_updated_SNPs_chr:
    input:
        "impute2_results/{cancer_type}/{cancer_type}.bim.hg38.auto.tsv"
    output:
        temp("impute2_results/{cancer_type}/{cancer_type}.bim.hg38.auto.tsv.chr")
    shell:
        "cat {input[0]} | awk -F'\t' '{{print $4\"\tchr\"$1}}' > {output[0]}"


rule update_SNPs_chromosome:
    input:
        bfile = "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos.bed",
        hg38_SNPs_chr = "impute2_results/{cancer_type}/{cancer_type}.bim.hg38.auto.tsv.chr"
    output:
        "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr.bed"
    container:
        "docker://treeslab/toolbox:0.3.0"
    params:
        bfile_prefix = lambda wildcards, input: re.sub(r'\.bed$', '', input.bfile),
        out_prefix = lambda wildcards, output: re.sub(r'\.bed$', '', output[0])
    shell:
        "plink --bfile {params.bfile_prefix} "
        "      --update-map {input.hg38_SNPs_chr} "
        "      --update-chr "
        "      --make-bed "
        "      --out {params.out_prefix} "
        " 2> /dev/null > /dev/null"


# 7. HWE

rule filter_by_HWE:
    input:
        "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr.bed"
    output:
        "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE.bed",
        "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE.vcf.gz"
    container:
        "docker://treeslab/toolbox:0.3.0"
    params:
        bfile_prefix = lambda wildcards, input: re.sub(r'\.bed$', '', input[0]),
        out_prefix = lambda wildcards, output: re.sub(r'\.bed$', '', output[0])
    shell:
        "plink --bfile {params.bfile_prefix} "
        "      --hwe 0.000001 "
        "      --make-bed "
        "      --out {params.out_prefix} "
        "      --recode vcf-fid bgz "
        " 2> /dev/null > /dev/null"


rule all_hwe_filtered_vcfs:
    input:
        expand(
            "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE.vcf.gz",
            cancer_type=config['TCGA_list'],
        )



# 8. get PCs

rule get_PCs:
    input:
        "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE.bed"
    output:
        "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE_PC5.bed"
    container:
        "docker://treeslab/toolbox:0.3.0"
    params:
        bfile_prefix = lambda wildcards, input: re.sub(r'\.bed$', '', input[0]),
        out_prefix = lambda wildcards, output: re.sub(r'\.bed$', '', output[0])
    # threads: 10
    shell:
        "plink --bfile {params.bfile_prefix} "
        "      --allow-extra-chr "
        "      --make-bed "
        "      --out {params.out_prefix} "
        "      --pca 5 "
        " 2> /dev/null > /dev/null"


rule recover_PCs_loadings:
    input:
        "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE_PC5.eigenval",
        "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE_PC5.eigenvec"
    output:
        "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE_PC5.loadings.tsv"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/recover_PCs_loadings.py"


rule all_pc_loadings:
    input:
        expand(
            "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE_PC5.loadings.tsv",
            cancer_type=config['TCGA_list'],
        )



# 9. fix REF & ALT order

rule create_genome_fa_idx:
    input:
        config['genome']
    output:
        f"{config['genome']}.fai"
    container:
        "docker://treeslab/toolbox:0.3.0"
    shell:
        "samtools faidx {input[0]} -o /dev/stdout | sed 's/^chr//g' > {output[0]}"


rule fix_REF_ALT_for_SNPs_vcf_files:
    input:
        "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE.vcf.gz",
        f"{config['genome']}.fai"
    output:
        "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE.fix_ref_alt.vcf.gz"
    log:
        "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE.fix_ref_alt.vcf.gz.log"
    container:
        "docker://treeslab/toolbox:0.3.0"
    params:
        genome = config['genome']
    shell:
        "bcftools +fixref {input[0]} -Oz -o {output[0]} -- -f {params.genome} -m flip-all 2> {log}"


# 10. calculate MAF

rule calc_MAF:
    input:
        "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE.fix_ref_alt.vcf.gz"
    output:
        "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE.fix_ref_alt.maf.vcf.gz"
    container:
        "docker://treeslab/toolbox:0.3.0"
    shell:
        "bcftools +fill-tags {input[0]} --output {output[0]} -Oz -- -t MAF"


rule parse_MAF:
    input:
        "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE.fix_ref_alt.maf.vcf.gz"
    output:
        "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE.fix_ref_alt.maf.txt"
    shell:
        "zcat {input[0]} | grep -v '^#' "
        " | awk -F'\t' '{{print $1\"_\"$2\"_\"$4\"_\"$5\"\t\"$3\"\t\"$8\"\t\"(NF-9)}}' | sed -r 's/PR.*MAF=//g' "
        " > {output[0]}"


rule all_maf_tables:
    input:
        expand(
            [
                "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE.fix_ref_alt.maf.vcf.gz",
                "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE.fix_ref_alt.maf.txt",
            ],
            cancer_type=config['TCGA_list'],
        )
