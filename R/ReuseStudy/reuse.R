# Rscript --vanilla reuse.R 400 0 1500
# Use the functions of original.R up to (but excluding) its Monte Carlo driver.
src=readLines('original.R')
eval(parse(text=src[1:(grep('^one=function',src)-1)]))
m=n
set.seed(865197+n+10000*design)
nu=sqrt(log(max(n,p))/n)
crit=qnorm(0.05/(2*p),lower.tail=FALSE)
cols=c('id','size','fail','bt','j','truth','initial','first','last','g0','a0','g1','a1','g3','a3','b','se','naive','adjusted','pass','reject','width','neigh')
trial=function(i){
 D=sampledata();s=select(D);A=s$S;j=s$j
 ans=setNames(rep(NA_real_,length(cols)),cols)
 ans[1:4]=c(i,length(A),s$fail,s$bt)
 if(!length(A))return(ans)
 S=which(theta!=0)
 ans[5:7]=c(j,theta[j],all(S%in%A))
 for(k in 0:3){
   a=newton(D,A);u=direction(D,a,j,i<=5)
   if(k==0)ans[10:11]=c(max(abs(u$grad)),max(abs(u$hd)))
   if(k==1)ans[c(8,12:13)]=c(all(S%in%A),max(abs(u$grad)),max(abs(u$hd)))
   if(k==3)break
   score=abs(if(k==0)u$grad else u$hd);score[A]=-Inf
   A=c(A,which.max(score))
 }
 ans[c(9,14:15)]=c(all(S%in%A),max(abs(u$grad)),max(abs(u$hd)))
 it=interval(D,a,j,i<=5);se=it[2];est=it[1]
 pass=max(abs(u$grad))<=1.25*nu && max(abs(u$hd))<=4*nu && sqrt(n)*se>=.1
 nb=intersect(c(j-1,j+1),seq_len(p))
 ans[16:23]=c(est,se,it[3],abs(est-theta[j])<=crit*se,pass,abs(est)>crit*se,2*crit*se,all(nb%in%A))
 ans
}
out=t(vapply(seq_len(B),trial,numeric(length(cols))));colnames(out)=cols
write.csv(out,sprintf('reuse_%d_%d_%d.csv',n,design,B),row.names=FALSE)
print(colMeans(out,na.rm=TRUE))
