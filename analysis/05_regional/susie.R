suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(susieR))
suppressPackageStartupMessages(library(coloc))
a<-commandArgs(TRUE)
d<-fread("work/regions/design.tsv")
d<-d[status=="READY"]
d<-d[(seq_len(.N)-1)%%as.integer(a[2])==as.integer(a[1])]
root<-"work/regions"
for(j in seq_len(nrow(d))){
 q<-d[j]
 fn<-file.path(root,q$key)
 out<-paste0(fn,".result.tsv")
 if(file.exists(out))next
 x<-fread(paste0(fn,".tsv"))
 n<-nrow(x)
 R<-matrix(readBin(paste0(fn,".bin"),numeric(),n*n,endian="little"),n,n)
 dimnames(R)<-list(x$snp,x$snp)
 res<-tryCatch({
  f1<-susie_rss(z=setNames(x$z1,x$snp),R=R,n=q$n1,L=5,coverage=.95,min_abs_corr=.5,max_iter=300)
  f2<-susie_rss(z=setNames(x$z2,x$snp),R=R,n=q$n2,L=5,coverage=.95,min_abs_corr=.5,max_iter=300)
  cs<-function(f) if(length(f$sets$cs)) paste(vapply(f$sets$cs,function(k)paste(x$rs[k],format(f$pip[k],digits=3),sep=":",collapse=","),""),collapse="|") else NA_character_
  purity<-function(f) if(length(f$sets$cs))paste(round(f$sets$purity$min.abs.corr,4),collapse=",") else NA_character_
  q[, `:=`(max_pip1=max(f1$pip),max_pip2=max(f2$pip),cs1=cs(f1),cs2=cs(f2),purity1=purity(f1),purity2=purity(f2),
      n_cs1=length(f1$sets$cs),n_cs2=length(f2$sets$cs),converged1=f1$converged,converged2=f2$converged)]
  if(!(f1$converged && f2$converged)){
    q[,status:="SUSIE_NONCONVERGENCE"]
  } else if(min(q$n_cs1,q$n_cs2)==0){
    q[,status:="NO_DUAL_CREDIBLE_SET"]
  } else {
    rbindlist(lapply(c(1e-6,5e-6,1e-5),function(pr){
      score<-coloc.susie(f1,f2,p1=1e-4,p2=1e-4,p12=pr)
      cs<-as.data.table(score$summary)
      if(!nrow(cs))return(q[,status:="COLOC_NO_REPORTABLE_PAIR"])
      b<-cbind(copy(q)[rep(1,nrow(cs))],cs)
      b[, `:=`(status="COLOC_COMPLETED",prior_p12=pr,signal_lead1=x$rs[match(hit1,x$snp)],signal_lead2=x$rs[match(hit2,x$snp)])]
      b
    }),fill=TRUE)
  }
 },error=function(e)q[,`:=`(status="NUMERIC_OR_API_FAILURE",reason=conditionMessage(e))])
 tmp<-paste0(out,".tmp")
 fwrite(res,tmp,sep="\t",na="NA")
 stopifnot(file.rename(tmp,out))
}
