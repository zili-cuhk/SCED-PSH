ans=list()
for(n in c(400,800))for(design in 0:2){
 dat=read.csv(sprintf("reuse_%d_%d_1500.csv",n,design));B=nrow(dat)
 d=subset(dat,size>0);K=nrow(d)
 p=5*n/4;crit=qnorm(1-.025/p);nu=sqrt(log(p)/n)
 stopifnot(B==1500,all(dat$id==1:B),all(dat$fail==0),all(is.na(dat$j[dat$size==0])))
 with(d,stopifnot(all(is.finite(as.matrix(d))),all(truth==ifelse(j==1,c(0,.5,.5)[design+1],ifelse(j==2,c(0,.18,-.18)[design+1],0))),all(size<=5),all(initial<=first & first<=last),all(pass==(g3<=1.25*nu & a3<=4*nu & se*sqrt(n)>=.1)),all(adjusted==(abs(b-truth)<=crit*se)),all(naive==(abs(b-truth)<=qnorm(.975)*se)),all(reject==(abs(b)>crit*se)),all(abs(width-2*crit*se)<1e-9)))
 x=subset(d,pass==1);N=nrow(x);miss=sum(!x$adjusted);h=miss/B
 ans[[length(ans)+1]]=data.frame(n,design,K,N,miss,error=100*h,mcse=100*sqrt(h*(1-h)/B),naive=100*mean(x$naive),adj=100*mean(x$adjusted),medianwidth=median(x$width),mult=crit/qnorm(.975),initial=sum(d$initial),first=sum(d$first),last=sum(d$last),neighbors=sum(d$neigh),rejected=sum(x$reject),zero=sum(x$truth==0),chosen1=sum(x$j==1),a1=median(d$a1),a3=median(d$a3))
}
ans=do.call(rbind,ans);print(ans);write.csv(ans,'reuse_summary.csv',row.names=FALSE)
