# Equal-tailed inversion for the original full coefficient. Reconstructed line
# limits and the observed estimate in limits_*.csv are on the sqrt(n) scale.
# Log CDF differences are evaluated on the smaller tail.
logarea=function(a,b){
 if(a>0)return(logarea(-b,-a))
 u=pnorm(b,log.p=TRUE);l=pnorm(a,log.p=TRUE)
 u+log(-expm1(l-u))
}
ci=function(z,s,lo,hi,n){
 a=(lo-z)/s;b=(hi-z)/s
 logodds=function(t) logarea(a-t,-t)-logarea(-t,b-t)
 root=function(target){
  f=function(t)logodds(t)-qlogis(target)
  l=-4;u=4
  while(f(l)<0)l=l*2
  while(f(u)>0)u=u*2
  q=uniroot(f,c(l,u),tol=1e-10)$root
  stopifnot(abs(plogis(logodds(q))-target)<1e-6)
  (z+s*q)/sqrt(n)
 }
 c(root(.975),root(.025))
}
files=c('path_300','path_1000','ipcw_300','ipcw_1000')
stats=do.call(rbind,lapply(files,function(f){
 n=as.numeric(sub('.*_','',f))
 a=read.csv(paste0('limits_',f,'.csv'))
 d=subset(read.csv(paste0(f,'.csv')),status=='ok')
 stopifnot(identical(d$id,a$id))
 res=t(mapply(ci,a$estimate,a$se,a$lower,a$upper,MoreArgs=list(n=n)))
 out=data.frame(id=d$id,left=res[,1],right=res[,2],waldlength=2*qnorm(.975)*a$se/sqrt(n))
 out$length=out$right-out$left;out$ratio=out$length/out$waldlength
 stopifnot(all(out$length>0),all((out$left<=0 & out$right>=0)==d$covered))
 write.csv(out,paste0('intervals_',f,'.csv'),row.names=FALSE)
 with(out,data.frame(file=f,reports=nrow(out),medianwald=median(waldlength),medianpath=median(length),ratio50=median(ratio),ratio90=unname(quantile(ratio,.90)),ratio95=unname(quantile(ratio,.95)),over10=sum(ratio>10)))
}))
print(stats)
write.csv(stats,'lengths.csv',row.names=FALSE)
