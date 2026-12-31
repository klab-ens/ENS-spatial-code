args=commandArgs(TRUE);root=args[1];source(file.path(args[3],'models/sets.R'))
panel=strsplit('Dcn Aebp1 Wnt5a C3 Gas6 Fmo2 Bcam',' ')[[1]]
for(version in c('previous','current')){
 path=if(version=='previous')args[2] else file.path(root,'current')
 out=file.path(root,paste0(version,'_paired'));stopifnot(dir.create(out))
 rd=function(k,f)read.csv(file.path(path,k,paste0(f,'.csv')),na.strings='',check.names=FALSE)
 m=rd('MEN','samples');n=rd('NEN','samples');a=rd('MEN','counts');b=rd('NEN','counts')
 n=n[match(m$mouse,n$mouse),];rownames(n)=NULL;stopifnot(identical(a[,1:2],b[,1:2]),identical(m[,1:4],n[,1:4]),nrow(m)==10)
 write.csv(cbind(m[,1:4],MEN=m$n,NEN=n$n,MEN_UMI=m$umis,NEN_UMI=n$umis),file.path(out,'pairs.csv'),row.names=FALSE)
 y0=cbind(as.matrix(a[,m$mouse]),as.matrix(b[,m$mouse]))[,as.vector(rbind(1:10,11:20))]
 colnames(y0)=paste(rep(m$mouse,each=2),c('MEN','NEN'),sep='_')
 mouse=factor(rep(m$mouse,each=2));type=factor(rep(c('MEN','NEN'),10),levels=c('NEN','MEN'))
 lev=c('D0','D1+D2','D3','D5');g=factor(rep(m$group,each=2),levels=lev)
 x=DGEList(y0,group=type);keep=filterByExpr(x,group=type);y=calcNormFactors(x[keep,,keep.lib.sizes=TRUE])
 feat=a[keep,1:2];ix=lapply(sets,function(v)which(feat$gene%in%setdiff(v,panel)));ix=ix[lengths(ix)>=3]
 write.csv(data.frame(set=names(ix),genes=sapply(ix,function(i)paste(feat$gene[i],collapse=' '))),file.path(out,'coverage.csv'),row.names=FALSE)
 tests=list()
 for(mode in c('pooled','time','array')){
  M=as.numeric(type=='MEN');des=if(mode=='pooled')model.matrix(~mouse+type) else cbind(model.matrix(~0+mouse),model.matrix(~0+g)*M)
  if(mode=='array')des=cbind(des,model.matrix(~factor(rep(m$array,each=2)))[,-1]*M)
  stopifnot(qr(des)$rank==ncol(des));z=estimateDisp(y,des,robust=TRUE);fit=glmQLFit(z,des,robust=TRUE)
  dat=feat;dat$classifier=dat$gene%in%panel
  if(mode=='pooled')con=list(overall=rep(0:1,c(10,1))) else {
   h=diag(ncol(des))[,11:14];con=setNames(lapply(1:4,function(i)h[,i]),lev)
   for(p in combn(1:4,2,simplify=FALSE))con[[paste(rev(lev[p]),collapse='_vs_')]]=h[,p[2]]-h[,p[1]]
   pv=glmQLFTest(fit,contrast=h[,2:4]-h[,1])$table$PValue
   dat$interaction_P=pv;dat$interaction_FDR=p.adjust(pv,'BH')
   if(mode=='array')con=con[-(1:4)]
  }
  for(nm in names(con)){
   ct=con[[nm]];r=glmQLFTest(fit,contrast=ct)$table
   dat[[paste0('logFC_',nm)]]=r$logFC;dat[[paste0('P_',nm)]]=r$PValue;dat[[paste0('FDR_',nm)]]=p.adjust(r$PValue,'BH')
   u=fry(z,ix,design=des,contrast=ct)
   tests[[length(tests)+1]]=data.frame(model=mode,comparison=nm,set=rownames(u),u[,c('NGenes','Direction','PValue')])
  }
  write.csv(dat,file.path(out,paste0(mode,'.csv')),row.names=FALSE)
 }
 tt=do.call(rbind,tests);tt$q=ave(tt$PValue,tt$model,FUN=function(v)p.adjust(v,'BH'))
 write.csv(tt,file.path(out,'tests.csv'),row.names=FALSE)
}
