# Differential check for the first 80 data sets in each cell. Reuse RNG and
# selector. Refit using explicit risk-set matrices and a direct censoring sum.
code=readLines("split.R")
code=code[1:(grep("^one=function",code)-1)]
code[1:2]=c("", "B=1500L;p=5*n/4;m=n/2")
code=c('B=1500L',code)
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
for(n in c(400,800))for(design in 0:2){
 eval(parse(text=code))
 a=read.csv(sprintf("split_%d_%d_1500.csv",n,design));err=c();cnt=0
 for(i in 1:80){
  D=sampledata();F=sampledata();s=select(D);A=s$S;j=s$j
  stopifnot(length(A)==a$size[i])
  if(!length(A))next
  cnt=cnt+1;stopifnot(j==a$j[i])
  out=c(direct(D,A,j),direct(F,A,j))
  for(k in 1:3){
   f=newton(D,A);u=direction(D,f,j,TRUE)
   score=abs(if(k==1)u$grad else u$hd);score[A]=-Inf;A=c(A,which.max(score))
  }
  out=c(out,direct(F,A,j));err=c(err,abs(out-as.numeric(a[i,c(11,12,15,16,23,24)])))
 }
 stopifnot(max(err)<1e-6)
 cat("PASS n",n,"design",design,"reports",cnt,"max absolute error",max(err),"\n")
}
