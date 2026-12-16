direct=function(D,A,j){
 X=D$Z[,A,drop=FALSE];obs=D$obs;ii=which(obs==1);rr=seq_len(m)
 G=rep(1,m)
 for(i in which(D$cens==1))if(i<m)G[(i+1):m]=G[(i+1):m]*(1-1/(m-i+1))
 W=outer(ii,rr,'<=')*1
 W=W+(1-W)*outer(G[ii],(D$cp>0)/G)
 b=rep(0,ncol(X))
 for(iter in 1:50){
  wt=sweep(W,2,exp(drop(X%*%b)),'*');wt=wt/rowSums(wt)
  mu=wt%*%X;score=colSums(X[ii,,drop=FALSE]-mu)
  I=crossprod(X,colSums(wt)*X)-crossprod(mu)
  if(max(abs(score))<1e-9)break
  b=b+drop(solve(I,score))
 }
 stopifnot(max(abs(score))<1e-8)
 U=crossprod(wt,mu)-colSums(wt)*X
 U[ii,]=U[ii,,drop=FALSE]+X[ii,,drop=FALSE]-mu
 for(k in which(D$cens==1)){
  z=which(D$cp>0 & rr<k);t=which(ii>k)
  if(!length(z)||!length(t))next
  T=wt[t,z,drop=FALSE]
  q=drop(crossprod(colSums(T),X[z,,drop=FALSE])-crossprod(rowSums(T),mu[t,,drop=FALSE]))
  U=U+outer(((rr==k)-(rr>=k)/(m-k+1))/(m-k+1),q)
 }
 V=solve(I)%*%crossprod(U)%*%solve(I)
 c(b[match(j,A)],sqrt(V[match(j,A),match(j,A)]))
}
src=readLines("original.R")
for(n in c(400,800))for(design in 0:2){
 p=5*n/4;m=n;rho=.60;set.seed(865197+n+10000*design)
 eval(parse(text=src[grep("^theta=",src):(grep("^one=function",src)-1)]))
 a=read.csv(sprintf("reuse_%d_%d_1500.csv",n,design));err=c()
 for(i in 1:40){
  D=sampledata();s=select(D);A=s$S;j=s$j
  stopifnot(length(A)==a$size[i])
  if(!length(A))next
  stopifnot(j==a$j[i])
  for(k in 1:3){
   f=newton(D,A);u=direction(D,f,j,TRUE)
   score=abs(if(k==1)u$grad else u$hd);score[A]=-Inf;A=c(A,which.max(score))
  }
  out=direct(D,A,j);err=c(err,abs(out-c(a$b[i],a$se[i])))
 }
 stopifnot(max(err)<1e-6)
 cat("PASS n",n,"design",design,"reports",length(err)/2,"max absolute error",max(err),"\n")
}
