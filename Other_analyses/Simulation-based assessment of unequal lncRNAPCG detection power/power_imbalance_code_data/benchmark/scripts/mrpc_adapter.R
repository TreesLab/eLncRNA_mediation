args <- commandArgs(TRUE)
suppressMessages(library(MRPC))
stopifnot(as.character(packageVersion('MRPC'))=='3.2.0')
trios <- read.delim(args[1],check.names=FALSE)
expr <- read.delim(args[2],check.names=FALSE,row.names=1)
geno <- read.delim(args[3],check.names=FALSE,row.names=1)
edges <- list(); predictions <- list()
for(i in seq_len(nrow(trios))) {
    d <- data.frame(V=as.numeric(geno[trios$var_id[i],]),
                    T=as.numeric(expr[trios$phe_id_cis[i],]),
                    G=as.numeric(expr[trios$phe_id_trans[i],]))
    fit <- MRPC(as.matrix(d),suffStat=list(C=cor(d),n=nrow(d)),GV=1,FDR=.05,
                indepTest='gaussCItest',labels=colnames(d),FDRcontrol='LOND',verbose=FALSE)
    adj <- as(fit@graph,'matrix')
    # graphNEL matrix convention: entry [from,to]; bidirectional entries are unresolved edges.
    cls <- if(adj['T','G']==1 && adj['G','T']==0) 'cis_to_trans' else
           if(adj['G','T']==1 && adj['T','G']==0) 'trans_to_cis' else
           if(adj['T','G']==0 && adj['G','T']==0) 'no_transcript_edge' else 'undirected'
    predictions[[i]] <- data.frame(QTL=trios$var_id[i],cis_gene=trios$phe_id_cis[i],
        trans_gene=trios$phe_id_trans[i],mrpc_class=cls)
    for(a in colnames(adj)) for(b in colnames(adj)) if(a!=b) {
        edges[[length(edges)+1]] <- data.frame(trio=i,from=a,to=b,edge=adj[a,b])
    }
}
write.table(do.call(rbind,predictions),args[4],sep='\t',quote=FALSE,row.names=FALSE)
write.table(do.call(rbind,edges),paste0(args[4],'.edges.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
writeLines(capture.output(sessionInfo()),paste0(args[4],'.sessionInfo.txt'))
