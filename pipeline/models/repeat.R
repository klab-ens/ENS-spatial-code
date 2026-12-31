args=commandArgs(TRUE);src=args[1];out=args[2]
source(file.path(src,'models/sets.R'))
results=list();coverage=list()
for(k in c('MEN','NEN')){
 d=file.path(out,k)
 s=read.csv(file.path(d,'samples.csv'))
 a=read.csv(file.path(d,'counts.csv'),na.strings='')
 lev=intersect(c('D0','D1+D2','D3','D5'),unique(s$group))
 stopifnot(all(s$group%in%lev),lev[1]=='D0',all(table(s$group)>=2))
 g=factor(s$group,levels=lev);m=length(lev)
 x=DGEList(as.matrix(a[,s$mouse]),group=g);stopifnot(all(x$samples$lib.size==s$umis))
 keep=filterByExpr(x,group=g);y=calcNormFactors(x[keep,,keep.lib.sizes=TRUE])
 G=a$gene[keep];ix=lapply(sets,function(v)which(G%in%v))
 coverage[[k]]=data.frame(cell=k,set=names(ix),n=lengths(ix),genes=sapply(ix,function(i)paste(G[i],collapse=' ')))
 ix=ix[lengths(ix)>=3]
 dat=a[keep,1:2];ab=a[,1:2];for(l in lev)ab[[l]]=rowMeans(cpm(x)[,g==l,drop=FALSE])
 write.csv(ab,file.path(d,'abundance.csv'),row.names=FALSE)
 for(adj in c(FALSE,TRUE)){
  des=if(adj)model.matrix(~g+factor(s$array)) else model.matrix(~g)
  if(qr(des)$rank<ncol(des)||nrow(des)<=ncol(des))stop('Design not estimable')
  z=estimateDisp(y,des,robust=TRUE);fit=glmQLFit(z,des,robust=TRUE)
  pre=if(adj)'adjusted_' else ''
  p=glmQLFTest(fit,coef=2:m)$table$PValue
  dat[[paste0(pre,'P')]]=p;dat[[paste0(pre,'FDR')]]=p.adjust(p,'BH')
  for(pair in combn(seq_len(m),2,simplify=FALSE)){
   con=numeric(ncol(des));con[pair]=c(-1,1);con[1]=0
   title=paste(rev(lev[pair]),collapse='_vs_')
   res=glmQLFTest(fit,contrast=con)$table
   dat[[paste0(pre,'logFC_',title)]]=res$logFC;dat[[paste0(pre,'P_',title)]]=res$PValue;dat[[paste0(pre,'FDR_',title)]]=p.adjust(res$PValue,'BH')
   t=fry(z,ix,design=des,contrast=con)
   results[[length(results)+1]]=data.frame(cell=k,array_adjusted=adj,comparison=title,set=rownames(t),t[,c('NGenes','Direction','PValue')])
  }
 }
 write.csv(dat[order(dat$P),],file.path(d,'all_tested.csv'),row.names=FALSE)
}
t=do.call(rbind,results);t$q=ave(t$PValue,t$array_adjusted,FUN=function(x)p.adjust(x,'BH'))
write.csv(t,file.path(out,'tests.csv'),row.names=FALSE);write.csv(do.call(rbind,coverage),file.path(out,'coverage.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,'environment.txt'))
