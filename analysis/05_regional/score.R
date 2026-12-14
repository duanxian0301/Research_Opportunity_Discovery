source("work/PLACO/PLACO_v0.2.0.R")
files<-list.files("work/placo",pattern="\\.scorein$",full.names=TRUE)
for(f in files){
  dest<-sub("scorein$","scoreout",f)
  if(file.exists(dest))next
  x<-read.table(f, header=TRUE)
  q<-scan(sub("scorein$","pars",f),quiet=TRUE)
  if(!nrow(x)){file.create(dest);next}
  z<-as.matrix(x[,c("z1","z2")])
  test<-t(vapply(seq_len(nrow(z)),function(i)
    c(x$id[i],placo.plus(z[i,],q[1:2],q[3])$p.placo.plus),numeric(2)))
  write.table(test,dest,row.names=FALSE,col.names=FALSE,sep="\t")
}
