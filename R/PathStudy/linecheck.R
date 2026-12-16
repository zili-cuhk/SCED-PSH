# Directly evaluate both candidate recursions at points fixed in advance,
# and at the midpoints of all gaps in the proposed union.
checkline=function(cuts,x,H,dir,sd,grid,K,t0,j){
 l=cuts[,1];r=cuts[,2]
 pts=seq(-8,8,by=.25)
 if(length(l)>1)pts=c(pts,(head(r,-1)+l[-1])/2)
 pts=c(pts,if(is.finite(l[1]))l[1]-1,if(is.finite(tail(r,1)))tail(r,1)+1)
 y=x+outer(dir*sd,pts)
 possible=rep(TRUE,length(pts));edge=rep(FALSE,length(pts))
 sets=list()
 for(h in 1:2){
  b=y;prev=b==b
  for(k in seq_len(K)){
   z=t0*b-H%*%(b-y)
   edge=edge | colSums(abs(abs(z)-grid[h])<1e-9)>0
   prev2=abs(z)>grid[h];possible=possible & colSums(prev2 & !prev)==0
   b=prev2*z/t0;prev=prev2
  }
  sets[[h]]=prev
 }
 a=sets[[1]];b=sets[[2]];delta=colSums(a)-colSums(b)
 report=possible & ifelse(delta<0,a[j,],ifelse(delta>0,b[j,],colSums(a!=b)==0 & a[j,]))
 pred=rowSums(outer(pts,l,">") & outer(pts,r,"<"))>0
 stopifnot(all(edge | pred==report))
 inspections<<-inspections+sum(!edge)
}
