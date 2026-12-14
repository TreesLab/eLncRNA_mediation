args <- commandArgs(TRUE)
stopifnot(length(args)==8)
suppressMessages(library(readr))
setClass('BenchmarkSnakemake', slots=c(input='list', output='list', log='character'))
snakemake <- new('BenchmarkSnakemake',
    input=list(vcf=args[2]), output=list(args[6]), log=paste0(args[6],'.log'))
source(file.path(args[1],'04_get_trios/scripts/preprocess_vcf_to_binary.R'))
snakemake <- new('BenchmarkSnakemake',
    input=list(bed=args[3]), output=list(args[7]), log=paste0(args[7],'.log'))
source(file.path(args[1],'04_get_trios/scripts/preprocess_bed_to_binary.R'))
snakemake <- new('BenchmarkSnakemake',
    input=list(bed=args[4]), output=list(args[8]), log=paste0(args[8],'.log'))
source(file.path(args[1],'04_get_trios/scripts/preprocess_bed_to_binary.R'))
snakemake <- new('BenchmarkSnakemake',
    input=list(trios=args[5],vcf_rds=args[6],cis_genes_rds=args[7],trans_genes_rds=args[8]),
    output=list(paste0(args[5],'.bn.tsv')),log=paste0(args[5],'.bn.log'))
# Exact unmodified original BGe, equal priors, standardized genotype, tie handling.
source(file.path(args[1],'04_get_trios/scripts/run_bnlearn.R'))
writeLines(capture.output(sessionInfo()),paste0(args[5],'.bn.sessionInfo.txt'))
result <- read.delim(paste0(args[5],'.bn.tsv'))
if(nrow(result)>0) {
    valid <- complete.cases(result[c('M1','M2','M3')])
    if(any(valid)) stopifnot(all(abs(rowSums(result[valid,c('M1','M2','M3')])-1)<.002))
}
