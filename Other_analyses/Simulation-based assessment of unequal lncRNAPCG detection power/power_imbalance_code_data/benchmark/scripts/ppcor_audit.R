args <- commandArgs(TRUE)
suppressMessages(library(ppcor))
trios <- read.delim(args[1], check.names=FALSE)
expr <- read.delim(args[2], check.names=FALSE, row.names=1)
geno <- read.delim(args[3], check.names=FALSE, row.names=1)
out <- data.frame()
for(i in seq_len(nrow(trios))) {
    L <- as.numeric(expr[trios$phe_id_cis[i],]); E <- as.numeric(expr[trios$phe_id_trans[i],])
    G <- as.numeric(geno[trios$var_id[i],]); keep <- complete.cases(L,E,G)
    pre <- cor.test(L,E,method='spearman',exact=FALSE)
    post <- pcor.test(L[keep],E[keep],G[keep],method='spearman')
    out <- rbind(out,data.frame(QTL=trios$var_id[i],cis_gene=trios$phe_id_cis[i],
        trans_gene=trios$phe_id_trans[i],rho=as.numeric(pre$estimate),p=pre$p.value,
        partial_rho=post$estimate,partial_p=post$p.value))
}
write.table(out,args[4],sep='\t',quote=FALSE,row.names=FALSE)
