# Fixed-horizon SCED, joint path inference on a two-point grid. Base R only.
# Run in this directory with Rscript --vanilla ipcw.R 300, then repeat at 1000.
argv=commandArgs(TRUE)
n=as.integer(argv[1]);stopifnot(n%in%c(300L,1000L)); R=3000L;set.seed(20261215L+10000L+n)
p=5L;j=3L;I=diag(p);K=12L;t0=2;ups=.5;lambda=log(n)
gamma=.1*n^(-1.25);th=gamma^-2;eps=n^-2;tol=n^-3;grid=c(2,3.2)
cs=function(a)apply(a,2,cumsum)
one=function(id){
 Z=matrix(0,n,p);Z[,1]=sample(c(-1,1),n,TRUE)
 for(l in 2:p)Z[,l]=Z[,l-1]*ifelse(runif(n)<.675,1,-1)
 # Independent uniform censoring through time 4, administrative end at 2.
 e=exp(.45*(Z[,1]-Z[,2]));q=2*(1-runif(n)^(1/e));event=q<1
 tt=rexp(n,1/e);tt[event]=-log1p(-q[event])
 cc=runif(n,0,4);xx=pmin(tt,cc,2);o=order(xx);Z=Z[o,]
 obs=as.numeric((tt<=pmin(2,cc)&event)[o])
 comp=as.numeric((tt<=pmin(2,cc)&!event)[o])
 cens=as.numeric((cc<pmin(tt,2))[o])
 at=n:1;G=c(1,head(cumprod(1-cens/at),-1));cp=comp/G
 rs=function(v)rev(cumsum(rev(v)))
 before=function(v)c(0,cumsum(v)[-n])
 after=function(v)c(rs(v)[-1],0)
 risk=function(v)rs(v)+G*before(cp*v)
 sumZ=drop(crossprod(Z,obs))
 fit=function(b,hess=FALSE){
  eta=drop(Z%*%b);w=exp(eta);s=risk(w);d=obs/s
  bG=after(d*G);weight=w*(cumsum(d)+cp*bG)
  val=2/n*sum(obs*(log(s)-eta))
  g=2/n*(drop(crossprod(Z,weight))-sumZ)
  if(!hess)return(list(f=val,g=g))
  meanZ=apply(w*Z,2,risk)/s
  A=crossprod(Z,weight*Z)-crossprod(meanZ,obs*meanZ)
  tailbar=apply(meanZ*(d*G),2,after)
  etaI=Z*(obs-weight)-obs*meanZ+w*(cs(meanZ*d)+cp*tailbar)
  qk=bG*apply(cp*w*Z,2,before)-before(cp*w)*tailbar
  U=etaI+cens/at*qk-cs((cens/at^2)*qk)
  if(id==1L){
   ii=which(obs==1);W=outer(ii,seq_len(n),"<=")*1
   W=W+(1-W)*outer(G[ii],cp)
   W=sweep(W,2,w,"*"); W=W/rowSums(W)
   mu=W%*%Z
   Ad=crossprod(Z,colSums(W)*Z)-crossprod(mu)
   Ud=obs*(Z-meanZ)-colSums(W)*Z+crossprod(W,mu)
   stopifnot(max(abs(Ad-A))<1e-8,max(abs(Ud-etaI))<1e-8)
   for(l in which(cens>0)){
    prev=which(seq_len(n)<l & comp==1); later=which(ii>l)
    if(length(prev)*length(later)==0)next
    ww=W[later,prev,drop=FALSE]
    qq=drop(crossprod(colSums(ww),Z[prev,,drop=FALSE])-crossprod(rowSums(ww),mu[later,,drop=FALSE]))
    stopifnot(max(abs(qq-qk[l,]))<1e-8)
   }
  }
  list(f=val,g=g,H=2/n*A,A=A,U=U)
 }
 m=numeric(p)
 for(k in 1:30){
  a=fit(m,TRUE);if(max(abs(a$g))<1e-10)break
  m=m-drop(solve(a$H,a$g))
 }
 stopifnot(max(abs(a$g))<1e-9,max(abs(colSums(a$U)+n*a$g/2))<1e-7)
 H=a$H;V=n*crossprod(a$U%*%solve(a$A));x=sqrt(n)*m
 sd=sqrt(V[j,j]);dir=V[,j]/V[j,j];wald=as.integer(abs(x[j])<=qnorm(.975)*sd)
 out=data.frame(id=id,status='ok',winner=NA_integer_,keep3=NA_integer_,wald=wald,pivot=NA_real_,covered=NA_integer_,minmargin=NA_real_,early=0L,dropped=0L)
 fits=list();A=NULL;rhs=numeric()
 for(h in seq_along(grid)){
  lamkap=grid[h]/sqrt(n);kap=lamkap/lambda
  pen=function(b){z=kap*abs(b)+th*b*b;sum(z/(1+z))}
  b=m;f=a;P=I;stopped=FALSE;hold=NULL
  for(k in seq_len(K)){
   if(!stopped){
    z=t0*b-f$g;keep=abs(z)>lamkap
    if(any(keep & b==0)){out$status='reentry';return(out)}
    if(k>1L && any(b!=0 & !keep))out$dropped=1L
    u=abs(b);om=(kap+2*th*u)/(1+kap*u+th*u*u)^2/pmax(u,eps)
    bb=ifelse(keep,z/(t0+lambda*om),0);ff=fit(bb)
    dd=sum((bb-b)^2);old=f$f+lambda*pen(b)
    if(ff$f+lambda*pen(bb)>old-ups*t0*dd/2+1e-12*(1+abs(old))){out$status='backtrack';return(out)}
    hold=sign(bb);stopped=dd<=tol*max(1,sum(b*b))
    if(stopped && k<K)out$early=1L
    b=bb;f=ff
   }
   # Replay the observed signed mask, including copies of the last mask after a stop.
   L=(t0*I-H)%*%P+H;kept=hold!=0
   A=rbind(A,(-hold*L)[kept,,drop=FALSE],L[!kept,,drop=FALSE],-L[!kept,,drop=FALSE])
   rhs=c(rhs,rep(-grid[h],sum(kept)),rep(grid[h],2*sum(!kept)))
   P=kept*L/t0
  }
  df=sum(b!=0);fits[[h]]=list(s=b!=0,df=df,ic=f$f+df*(log(n)+2*.75*log(p))/n)
 }
 size=sapply(fits,function(w)w$df);best=which.min(sapply(fits,function(w)w$ic))
 if(size[1]==size[2] && !identical(fits[[1]]$s,fits[[2]]$s)){out$status='different_minima';return(out)}
 if(size[best]!=min(size)){out$status='larger_winner';return(out)}
 out$winner=best;out$keep3=as.integer(fits[[best]]$s[j])
 slack=rhs-drop(A%*%x);out$minmargin=min(slack)
 if(!out$keep3){out$status='not_selected';return(out)}
 if(min(slack)<=0){out$status='outside';return(out)}
 v=drop(A%*%dir)
 low=x[j]+max(c(-Inf,slack[v< -1e-12]/v[v< -1e-12]));high=x[j]+min(c(Inf,slack[v>1e-12]/v[v>1e-12]))
 f0=function(z)pnorm(z/sd);sf=function(z)pnorm(z/sd,lower.tail=FALSE)
 pv=if(low>0)(sf(low)-sf(x[j]))/(sf(low)-sf(high)) else (f0(x[j])-f0(low))/(f0(high)-f0(low))
 stopifnot(low<x[j],x[j]<high,is.finite(pv),pv>=-1e-9,pv<=1+1e-9)
 out$pivot=pv;out$covered=as.integer(pv>=.025 && pv<=.975);out
}
records=do.call(rbind,lapply(seq_len(R),one))
write.csv(records,sprintf('ipcw_%d.csv',n),row.names=FALSE)
print(table(records$status));a=subset(records,status=='ok')
print(c(n=n,reported=nrow(a),wald=sum(a$wald),covered=sum(a$covered),drops=sum(a$dropped),mean=mean(a$covered)))
