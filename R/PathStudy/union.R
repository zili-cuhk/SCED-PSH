# Condition on reportability for j, aggregating all admissible signed records.
# t parametrizes the line x + t*sd*dir. One row per open segment.
segments=function(x,H,dir,sd,grid,K,t0,j){
 p=length(x);v=dir*sd;l=-Inf;r=Inf;old=NULL
 T=t0*diag(p)-H
 for(g in grid){
  b=matrix(x,length(l),p,byrow=TRUE);d=matrix(v,length(l),p,byrow=TRUE)
  keep=b==b
  for(k in seq_len(K)){
   z=(b-rep(x,each=nrow(b)))%*%T+t0*rep(x,each=nrow(b))
   w=(d-rep(v,each=nrow(d)))%*%T+t0*rep(v,each=nrow(d))
   breaks=cbind((g-z)/w,(-g-z)/w)
   hits=which(breaks>l & breaks<r,arr.ind=TRUE)
   if(nrow(hits)){
    new=c(l,breaks[hits]);idx=c(seq_along(l),hits[,1])
    o=order(idx,new);l=new[o];idx=idx[o]
    r=pmin(r[idx],c(l[-1],Inf));ok=r>l
    l=l[ok];r=r[ok];idx=idx[ok]
    z=z[idx,,drop=FALSE];w=w[idx,,drop=FALSE];keep=keep[idx,,drop=FALSE]
    if(!is.null(old))old=old[idx,,drop=FALSE]
   }
   mid=ifelse(is.finite(l),ifelse(is.finite(r),(l+r)/2,l+abs(l)+1),ifelse(is.finite(r),r-abs(r)-1,0))
   mask=abs(z+w*mid)>g
   ok=rowSums(mask & !keep)==0
   keep=mask[ok,,drop=FALSE];l=l[ok];r=r[ok]
   b=z[ok,,drop=FALSE]*keep/t0;d=w[ok,,drop=FALSE]*keep/t0
   if(!is.null(old))old=old[ok,,drop=FALSE]
  }
  old=cbind(old,keep)
 }
 stopifnot(length(grid)==2)
 m1=old[,seq_len(p),drop=FALSE];m2=old[,p+seq_len(p),drop=FALSE]
 diff=rowSums(m1)-rowSums(m2)
 valid=(diff<0 & m1[,j])|(diff>0 & m2[,j])|(rowSums(m1!=m2)==0 & m1[,j])
 l=l[valid];r=r[valid];stopifnot(any(l<0&r>0),all(l<r),all(l[-1]>=head(r,-1)))
 gap=l[-1]>head(r,-1)
 cbind(l[c(TRUE,gap)],r[c(gap,TRUE)])
}
unioneval=function(x,H,dir,sd,grid,K,t0,j,n,low,high,id){
 cuts=segments(x,H,dir,sd,grid,K,t0,j)
 if(exists("checkline",mode="function"))checkline(cuts,x,H,dir,sd,grid,K,t0,j)
 a=cuts[,1];b=cuts[,2]
 stopifnot(any(x[j]+a*sd<=low+1e-7 & x[j]+b*sd>=high-1e-7))
 # Direct check at the midpoint of each retained component using the linear update.
 for(t in ifelse(is.finite(a),ifelse(is.finite(b),(a+b)/2,a+1),ifelse(is.finite(b),b-1,0))){
  y=x+t*sd*dir
  sets=lapply(grid,function(g){
   u=y;prev=rep(TRUE,length(y))
   for(k in seq_len(K)){
    z=t0*u-drop(H%*%(u-y))
    keep=abs(z)>g;stopifnot(all(!keep|prev));prev=keep;u=keep*z/t0
   }
   keep
  })
  ix=sapply(sets,sum);stopifnot(sets[[which.min(ix)]][j],ix[1]!=ix[2]||identical(sets[[1]],sets[[2]]))
 }
 logsum=function(l,u){
  inv=l>0
  q=pnorm(ifelse(inv,-l,u),log.p=TRUE);v=pnorm(ifelse(inv,-u,l),log.p=TRUE)
  y=q+log(-expm1(v-q));m=max(y)
  if(m==-Inf)return(m)
  m+log(sum(exp(y-m)))
 }
 prob=function(t)plogis(logsum(a[a<0]-t,pmin(b[a<0],0)-t)-logsum(pmax(a[b>0],0)-t,b[b>0]-t))
 root=function(alpha){
  l=-4;r=4
  while(prob(l)<alpha)l=l*2
  while(prob(r)>alpha)r=r*2
  u=uniroot(function(t)prob(t)-alpha,c(l,r),tol=1e-9)$root
  stopifnot(abs(prob(u)-alpha)<1e-6)
  (x[j]+sd*u)/sqrt(n)
 }
 pv=prob(-x[j]/sd);left=root(.975);right=root(.025)
 covered=as.integer(pv>=.025 & pv<=.975)
 stopifnot(left<right,(left<=0 & right>=0)==covered)
 c(id,length(a),pv,covered,left,right,(right-left)*sqrt(n)/(2*qnorm(.975)*sd))
}
args=commandArgs(TRUE);src=args[1];N=as.integer(args[2])
stopifnot(src%in%c('study.R','ipcw.R'),N%in%c(300,1000))
s=readLines(src);s[grep('^argv=',s)]=sprintf('argv=c(%d)',N);s[grep('^write.csv',s)]=''
i=grep('pv=if(low>0)',s,fixed=TRUE);stopifnot(length(i)==1)
s[i]=paste(s[i],'uout[id,]<<-unioneval(x,H,dir,sd,grid,K,t0,j,n,low,high,id)',sep='\n')
uout=matrix(NA_real_,3000,7,dimnames=list(NULL,c('id','components','pivot','covered','left','right','ratio')))
eval(parse(text=s))
tag=sprintf('%s_%d',if(src=='study.R')'path' else 'ipcw',N)
saved=read.csv(paste0(tag,'.csv'))
stopifnot(isTRUE(all.equal(records,saved,tolerance=1e-9)))
uout=as.data.frame(uout[records$status=='ok',])
stopifnot(all(is.finite(as.matrix(uout))),identical(as.integer(uout$id),records$id[records$status=='ok']))
print(c(covered=sum(uout$covered),pct=mean(uout$covered)*100,med=median(uout$ratio),p90=quantile(uout$ratio,.9)))
write.csv(uout,paste0('union_',tag,'.csv'),row.names=FALSE)
