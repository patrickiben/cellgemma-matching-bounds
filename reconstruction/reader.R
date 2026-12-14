# Independent validation in base R and jsonlite of the masked forecast losses.
args <- commandArgs(trailingOnly=TRUE)
d <- args[1]
p <- args[2]
s <- jsonlite::read_json(file.path(p,'split.json'),simplifyVector=TRUE)
defs <- jsonlite::read_json(file.path(d,'immune.json'),simplifyVector=TRUE)$components
keys <- c('Cell_state','Cell_type','Donor','Time_point','Cell_culture_batch','Plate')
header <- names(read.csv(gzfile(file.path(d,'cellmeta.gz')),nrows=0,check.names=FALSE))
meta <- read.csv(gzfile(file.path(d,'cellmeta.gz')),colClasses=ifelse(header %in% keys,'character','NULL'),check.names=FALSE)
genes <- read.csv(gzfile(file.path(d,'genemeta.gz')),check.names=FALSE)$index
use <- which(genes %in% unlist(defs))
stopifnot(nrow(meta)==713403,length(genes)==23537,length(use)==126)
index <- scan(file.path(d,'independent','groups_sorted'),skip=2,what=integer(),quiet=TRUE)+1L
stopifnot(length(index)==nrow(meta),max(index)==786)
ids <- unique(meta$Donor)[s$dev+1]
ix <- function(t,condition,pop) {
  z <- (meta$Time_point==t & meta$Cell_state==condition & meta$Cell_type==pop)
  row <- which(z)[match(ids,meta$Donor[z])]
  stopifnot(!anyNA(row),all(mapply(function(b,g)grepl(b,g,fixed=TRUE),meta$Cell_culture_batch[row],s$group)))
  index[row]
}
f <- file(if(args[3]=='main') file.path(d,'independent','alternative.bin') else file.path(d,'filtered','mtx','other'),'rb')
h <- matrix(readBin(f,integer(),n=786*23537,size=4,endian='little'),nrow=786,byrow=TRUE)
close(f)
stopifnot(min(h)>=0)
pop <- c('CD4_Naive','CD4_Memory')
profile <- function(t,cond) {
  do.call(cbind,lapply(pop,function(v){
    B <- h[ix(t,cond,v),,drop=FALSE]
    log2(0.5+B[,use]/rowSums(B)*1e6)
  }))
}
S <- profile('16h','uns')
E <- profile('16h','stim')-S
A <- profile('40h','stim')-S
Y <- profile('5d','stim')-S
M <- do.call(cbind,lapply(0:1,function(j) sapply(defs,function(k) rowMeans(E[,126*j+which(genes[use] %in% k),drop=FALSE]))))
N <- sapply(pop,function(v)rowSums(h[ix('16h','stim',v),use]==0))
tab <- read.csv(file.path(p,args[3],'decisions.csv'))
stopifnot(all(tab$fold==s$group),all(tab$missing_N==N[,1]),all(tab$missing_M==N[,2]))
# Refit the common outcome reader on the independently grouped count totals.
loss <- matrix(0,65,2)
for(g in unique(s$group)){
  te <- s$group==g
  tr <- !te
  for(j in 1:2){
    blocks <- list(E,S,M,A[,126*(j-1)+1:126])
    Z <- do.call(cbind,lapply(blocks,function(b) {
      B <- sweep(b,2,colMeans(b[tr,,drop=FALSE]),'-')
      B / sqrt(4*mean(rowSums(B[tr,,drop=FALSE]^2)))
    }))
    # Independent singular-value fit in the standardized design space.
    m <- svd(Z[tr,,drop=FALSE])
    center <- colMeans(Y[tr,])
    beta <- m$v %*% ((m$d/(m$d^2+1))*crossprod(m$u,sweep(Y[tr,],2,center,'-')))
    pred <- sweep(Z[te,,drop=FALSE]%*%beta,2,center,'+')
    loss[te,j] <- rowMeans(abs(pred-Y[te,,drop=FALSE]))
  }
}
err <- max(abs(loss-as.matrix(tab[c('loss_N','loss_M')])))
cat('Maximum absolute loss discrepancy on 130 replay actions',format(err,digits=8),'\n')
stopifnot(err<1e-10)
margin <- N[,1]-N[,2]
stopifnot(all(tab$can_change==(abs(margin)*10<126)),all(tab$rule==(margin<0)))
res <- jsonlite::read_json(file.path(p,args[3],'results.json'),simplifyVector=FALSE)[['0.05']]
for(k in names(res$models)){
   step <- if(k=='rule') rep(0,65) else -sign(tab[[paste0('delta_',k)]])
   raw <- margin*10+126*step
   pick <- ifelse(raw==0,tab$rule,as.integer(raw<0))
   y <- loss[cbind(1:65,pick+1)]
   stopifnot(all(pick==tab[[k]]),abs(mean(y)-res$models[[k]]$mae)<1e-10)
}
cat('Verified actions and means for',length(res$models),'policies at the adopted bound\n')
cat('T1 differs from T0 on',sum(tab$T1!=tab$T0),'and from L0 on',sum(tab$T1!=tab$L0),'of 65 donors\n')
