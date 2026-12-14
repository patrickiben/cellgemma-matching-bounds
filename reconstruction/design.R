# CRT complement pairs and training-only candidate construction. No outcome columns.
args=commandArgs(TRUE);s=args[1];out=args[2]
stopifnot(startsWith(out,"/"),!file.exists(file.path(out,"designs.csv")))
options(digits=17)
ensemble_weights <- function(D){  # D: rows=schemes, cols=metrics (numeric matrix)
  D <- D[stats::complete.cases(D),,drop=FALSE]; if(nrow(D)<3) return(rep(1/ncol(D),ncol(D)))
  Dn <- apply(D,2,function(x){r<-diff(range(x)); if(r==0) rep(0.5,length(x)) else (x-min(x))/r})
  sigma <- apply(Dn,2,sd); R <- suppressWarnings(cor(Dn)); R[is.na(R)] <- 0
  critic <- sigma * apply(R,2,function(c) sum(1-c)); critic <- critic/sum(critic)
  p <- sweep(Dn,2,colSums(Dn)+1e-9,"/"); ent <- -apply(p*log(p+1e-12),2,sum)/log(nrow(Dn)); dval<-1-ent; entw<-dval/sum(dval)
  B<-250; rv<-matrix(0,B,ncol(D)); for(b in 1:B){idx<-sample(nrow(Dn),replace=TRUE); rk<-apply(Dn[idx,,drop=FALSE],2,function(x) mean(rank(x))); rv[b,]<-rk}
  stab <- 1/(apply(rv,2,var)+1e-6); stabw<-stab/sum(stab)
  wf <- exp((log(pmax(critic,1e-6))+log(pmax(entw,1e-6))+log(pmax(stabw,1e-6)))/3); wf/sum(wf)
}
# Preserve the RNG stream of the earlier 344-row bootstrap. Only sample indices consumed.
# No old plan, metrics, data or weights enter this analysis.
set.seed(9127)
for (i in seq_len(250)) invisible(sample(344,replace=TRUE))
suppressPackageStartupMessages(library(TDA))
h1cost=function(D,E){
   a=D[D[,1]==1,2:3,drop=FALSE];b=E[E[,1]==1,2:3,drop=FALSE]
   if(nrow(a)==0 || nrow(b)==0){
      other=rbind(a,b)
      return(sum((other[,2]-other[,1])^2)/4)
   }
   TDA::wasserstein(D,E,p=2,dimension=1)
}
tab=read.csv(file.path(out,"early.csv"));stopifnot(identical(tab$id,0:64))
metrics=c("balance","wasser","density","components","h1","mixing","partitionBIC","contam","frontier","flux")
allrefs=list();allres=list();allw=list();complerr=0
for(g in sort(unique(tab$group))){
 df=tab[tab$group!=g,]; z=scale(as.matrix(df[,3:6])); n=nrow(z);w0=ensemble_weights(z)
 m=as.matrix(dist(z));diag(m)=Inf
 r=apply(m,1,function(v)sort(v)[3]); stopifnot(min(r)>0)
 h=median(r);d=m/h; nbr=(d<=1)
 p=df$slack; mass=p/sum(p)
 bic=BIC(lm(residuals(lm(slack~priorMean+amplitude+distance,data=df))~as.factor(group),data=df))
 ids=split(seq_len(n),df$group); odd=which(lengths(ids)%%2==1)
 make=function(){
   k=lengths(ids)%/%2
   if(length(odd)>1){plus=odd[sample.int(length(odd),length(odd)%/%2)];k[plus]=k[plus]+1L}
   a=rep(FALSE,n)
   for(j in seq_along(ids))a[sample(ids[[j]],k[j])]=TRUE
   stopifnot(sum(a)==floor(n/2))
   if(a[1])!a else a
 }
 candidates=replicate(344,make())
 stopifnot(ncol(unique(candidates,MARGIN=2))==344)
 ref=replicate(1000,make())
 kg=lapply(seq(0.5,10,0.5),function(k)exp(-d/k))
 fl=lapply(seq(1,3,.5),function(b){v=outer(mass,mass)/d^b;v/sum(v)})
 trap=function(x,step=.5)step*(sum(x)-(x[1]+x[length(x)])/2)
 # Rank and cache all within-arm quantiles on training-standardized features.
 qq=seq(0,1,.01)
 qfun=function(x){k=1+qq*(nrow(x)-1);s=apply(x,2,sort);s[floor(k),]+(k-floor(k))*(s[ceiling(k),]-s[floor(k),])}
 comp=function(a){left=which(a);ct=0
   while(length(left)){ct=ct+1;front=left[1]
     while(length(front)){left=setdiff(left,front);front=left[colSums(nbr[front,left,drop=FALSE])>0]}}
   ct
 }
 pd=function(x)ripsDiag(z[x,],maxdimension=1,maxscale=max(m[is.finite(m)]),library="GUDHI",printProgress=FALSE)$diagram
 score=function(a){
   b=!a;one=z[a,];two=z[b,];u=mean(r[a]^4);v=mean(r[b]^4)
   f=vapply(kg,function(k){
      x=k[a,b,drop=FALSE]
      abs(mean(drop(x%*%p[b])/rowSums(x))-mean(drop(crossprod(x,p[a]))/colSums(x)))},0)
   ds=c(apply(d[a,b,drop=FALSE],1,min),apply(d[b,a,drop=FALSE],1,min))
   mass2=c(mass[a],mass[b])
   c(sqrt(sum(w0*(colMeans(one)-colMeans(two))^2)),mean(abs(qfun(one)-qfun(two))),
     1-abs(u-v)/(u+v),(comp(a)+comp(b))/2,h1cost(pd(a),pd(b)),
     (f[20]-f[4])/(f[20]+f[4]+1e-12),bic,trap(f),
     trap(vapply(seq(.5,5,.5),function(t)sum(mass2[ds<=t]),0)),
     trap(vapply(fl,function(k)2*sum(k[a,b]),0)))
 }
 rr=t(apply(ref,2,score));xx=t(apply(candidates,2,score))
 alt=t(apply(!candidates,2,score))
 complerr=max(complerr,abs(xx-alt));stopifnot(complerr<1e-8,all(is.finite(xx)),all(is.finite(rr)))
 colnames(xx)=colnames(rr)=metrics
 allrefs[[g]]=data.frame(fold=g,mask=apply(ref,2,function(a)paste(df$id[a],collapse="|")),rr)
 active=apply(rr,2,sd)>1e-12 & apply(xx,2,sd)>1e-12
 stopifnot(identical(names(which(!active)),"partitionBIC"))
 zz=scale(xx[,active],center=colMeans(rr)[active],scale=apply(rr,2,sd)[active])
 zz[,colnames(zz)!="density"]=-zz[,colnames(zz)!="density"]
 ww=ensemble_weights(zz);sc=drop(zz%*%ww)
 oi=order(sc,decreasing=TRUE)
 stopifnot(sc[oi[40]]>sc[oi[41]])
 allw[[g]]=data.frame(fold=g,metric=metrics,weight=ifelse(active,c(ww[1:6],0,ww[7:9]),0),
   mu=colMeans(rr),sd=apply(rr,2,sd),h=h)
 allres[[g]]=data.frame(fold=g,index=1:344,mask=apply(candidates,2,function(a)paste(df$id[a],collapse="|")),xx,composite=sc)
 cat(g,range(sc),complerr,"\n")
}
write.csv(do.call(rbind,allw),file.path(out,"weights.csv"),row.names=FALSE)
write.csv(do.call(rbind,allres),file.path(out,"designs.csv"),row.names=FALSE)
write.csv(do.call(rbind,allrefs),file.path(out,"reference_plans.csv"),row.names=FALSE)
