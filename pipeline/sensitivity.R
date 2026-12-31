library(edgeR)
samples=read.csv('samples.csv')
a=read.csv('counts.csv',na.strings='')
rownames(a)=a$feature_id
d=read.csv('all_tested.csv')
hits=d[d$FDR<.05|d$adjusted_FDR<.05,]
for (k in c('without_Rep1','same_as_MEN')){
 s=if(k=='without_Rep1')subset(samples,array!='GSM9134407') else subset(samples,mouse%in%read.csv('../MEN/samples.csv')$mouse)
 g=factor(s$group,levels=c('D0','D1+D2','D3','D5'))
 x=DGEList(as.matrix(a[,s$mouse]),group=g)
 keep=filterByExpr(x,group=g)
 y=calcNormFactors(x[keep,,keep.lib.sizes=TRUE])
 out=a[keep,1:2]
 for(ad in c(FALSE,TRUE)){
  des=if(ad)model.matrix(~g+factor(s$array)) else model.matrix(~g)
  fit=glmQLFit(estimateDisp(y,des,robust=TRUE),des,robust=TRUE)
  res=glmQLFTest(fit,coef=2:4)$table
  z=data.frame(early_D0=res[,1],D3_D0=res[,2],D5_D0=res[,3],P=res$PValue,FDR=p.adjust(res$PValue,'BH'))
  if(ad)names(z)=paste0('adjusted_',names(z))
  out=cbind(out,z)
 }
 write.csv(out,paste0(k,'.csv'),row.names=FALSE)
 print(c(k,s$mouse,nrow(out)))
 print(out[match(hits$feature_id,out$feature_id),c('gene','early_D0','D3_D0','FDR','adjusted_FDR')],row.names=FALSE,digits=3)
}
