# Usage: Rscript --vanilla replay.R study.R 300  (or ipcw.R, 1000)
# Reuse the fitting code and RNG streams. Independently check the projection by
# pushing two vectors through the masks and integrating a Gaussian density.
args=commandArgs(TRUE);src=args[1];N=as.integer(args[2])
stopifnot(src%in%c('study.R','ipcw.R'),N%in%c(300,1000))
s=readLines(src)
s[grep('^argv=',s)]=sprintf('argv=c(%d)',N)
s[grep('^write.csv',s)]=''
insert=function(needle,txt){
 i=grep(needle,s,fixed=TRUE);stopifnot(length(i)==1)
 s[i]<<-paste(s[i],txt,sep='\n')
}
insert('fits=list();A=NULL','lo=-Inf;hi=Inf;check=Inf')
insert('b=m;f=a;P=I','state=x;der=dir')
insert('L=(t0*I-H)%*%P+H','
    w=t0*state-drop(H%*%(state-x));dw=t0*der-drop(H%*%(der-dir))
    bot=ifelse(hold<0,-Inf,ifelse(hold>0,grid[h],-grid[h]))
    top=ifelse(hold>0,Inf,ifelse(hold<0,-grid[h],grid[h]))
    check=min(check,w-bot,top-w)
    ix=abs(dw)>1e-12
    l=(bot[ix]-w[ix])/dw[ix];u=(top[ix]-w[ix])/dw[ix]
    lo=max(lo,pmin(l,u));hi=min(hi,pmax(l,u))
    state=kept*w/t0;der=kept*dw/t0')
insert('slack=rhs-drop(A%*%x)','stopifnot(abs(check-min(slack))<1e-8)')
insert('pv=if(low>0)','
  stopifnot(isTRUE(all.equal(c(low,high),x[j]+c(lo,hi),tolerance=1e-7)))
  area=function(L,U)integrate(dnorm,max(-12,L/sd),min(12,U/sd),rel.tol=1e-9,abs.tol=1e-15)$value
  pcheck=area(x[j]+lo,x[j])/area(x[j]+lo,x[j]+hi)
  stopifnot(abs(x[j]/sd)<10)
  cuts[id,]<<-c(x[j],sd,low,high)
  stopifnot(abs(pcheck-pv)<1e-7,(pcheck>=.025 && pcheck<=.975)==(pv>=.025 && pv<=.975))')
cuts=matrix(NA_real_,3000,4,dimnames=list(NULL,c("estimate","se","lower","upper")))
eval(parse(text=s))
saved=read.csv(sprintf('%s_%d.csv',if(src=='study.R')'path' else 'ipcw',N))
stopifnot(isTRUE(all.equal(records,saved,tolerance=1e-9)))
cat('PASS: all margins, reported endpoints, pivots, inclusion decisions and full saved records.',src,N,'\n')
write.csv(data.frame(id=which(records$status=="ok"),cuts[records$status=="ok",]),sprintf("limits_%s_%d.csv",if(src=="study.R")"path" else "ipcw",N),row.names=FALSE)
