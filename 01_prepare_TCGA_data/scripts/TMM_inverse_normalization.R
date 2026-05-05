add_log <- function(msg) {
    cat(paste(Sys.time(), '-', msg, '\n'), file=snakemake@log[[1]], append=TRUE)
}


add_log('loading library')

suppressMessages(library(edgeR))
suppressMessages(library(readr))


################################
# inverse normalise distribution function
# rank x -0.5 over the sum of x gives a vector of quantiles between 0 & 1
# qnorm quantile func returns Z
INVN <- function(x){
  return(qnorm((rank(x, na.last = "keep") - 0.5) / sum(! is.na(x)))) 
}

###################
#input read count
add_log('loading data')
readcount = read_delim(snakemake@input[[1]], delim = "\t")


###################
#Step1 : expression values were normalized between samples using TMM as implemented in edgeR
add_log('Step 1: TMM normalization')
gene_IDs = readcount[,1]
y = DGEList(readcount[,-1])
y = calcNormFactors(y)
cpms = cpm(y,log = FALSE)

####################
#Step2 : for each gene, expression values were normalized across samples using an inverse normal transform
add_log('Step 2: inverse normalization')
header = c("gene_id", colnames(cpms))
exp.normalized = t(apply(cpms, 1 , INVN))
exp.normalized = data.frame(cbind(gene_IDs, exp.normalized))
colnames(exp.normalized) = header 

add_log('writing results to file')
write_delim(exp.normalized, snakemake@output[[1]], delim = "\t")
add_log('done!')
