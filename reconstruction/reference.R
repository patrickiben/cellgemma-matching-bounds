# Masked validation on the top-ranked CRT split. No held-out outcomes or identities in the regression.
suppressPackageStartupMessages(library(catmech))
stopifnot(as.character(packageVersion("catmech"))=="1.0.2")
args=commandArgs(TRUE)
stopifnot(!file.exists(args[2]),startsWith(args[2],"/"))
z=read.csv(args[1]);stopifnot(nrow(unique(z[c("query","side")]))==114)
fitone=function(x){
 ref=!is.na(x$known)
 df=data.frame(lossdiff=rep(NA_real_,nrow(x)),measured=x$known,average=x$proxy)
 fit=catmech_reference(df,value="lossdiff",reference="measured",predictors="average",
    method="normal",use_recorded=FALSE,m=100L,seed=as.integer(2100L+2*x$query[1]+x$side[1]))
 mat=vapply(fit$completed,function(z)z$lossdiff,numeric(nrow(df)))
 stopifnot(all(is.finite(mat)),all(mat[ref,]==x$known[ref]),identical(fit$manifest$reference_rows,which(ref)))
 a=mean(mat);b=mean(ifelse(ref,x$known,x$proxy))
 y=x$identity[1];lo=x$lo[1];hi=x$hi[1];stopifnot(lo<=y,y<=hi)
 c1=min(hi,max(a,lo));c2=min(hi,max(b,lo))
 stopifnot(abs(y-c1)<=abs(y-a)+1e-14,abs(y-c2)<=abs(y-b)+1e-14)
 # Independent calibration check using normal equations via R's QR solver.
 pred=predict(lm(measured~average,df),df)
 data.frame(query=x$query[1],side=x$side[1],n=sum(ref),margin=y,proxy=b,
    ols=mean(ifelse(ref,x$known,pred)),catmech=a,projected=c1,proxy_projected=c2,prior=x$prior[1])
}
res=do.call(rbind,lapply(split(z,list(z$query,z$side),drop=TRUE),fitone))
stopifnot(nrow(res)==114)
write.csv(res,args[2],row.names=FALSE)
for(k in c("proxy","ols","catmech","projected","proxy_projected")){
  a=res[[k]];y=res$margin;act=function(v)ifelse(v==0,res$prior,as.integer(v>0))
  cat(k,sum(act(a)==act(y)),mean(abs(a-y)),sum(res$catmech!=res$projected),"\n")
}
