# Independent validation with random censoring. Run from this directory.
# Rscript --vanilla holdout.R 300 4  # n in {300,1000}, effect in {0,4}
args=commandArgs(TRUE);N=as.integer(args[1]);signal=as.integer(args[2])
stopifnot(N%in%c(300L,1000L),signal%in%c(0L,4L))
loadfunctions=function(file,stopline){
 z=readLines(file);eval(parse(text=z[seq_len(grep(stopline,z)[1]-1)]),envir=.GlobalEnv)
}
loadfunctions('union.R','^args=')
loadfunctions('invert.R','^files=')
s=readLines('ipcw.R');s[grep('^argv=',s)]=sprintf('argv=c(%d)',N);s[grep('^write.csv',s)]=''
s=sub('20261215L+10000L+n','20261215L+90000L+signal*10000L+n',s,fixed=TRUE)
s=sub('exp(.45*(Z[,1]-Z[,2]))','exp(.45*(Z[,1]-Z[,2])+signal*Z[,3]/sqrt(n))',s,fixed=TRUE)
i=grep('pv=if(low>0)',s,fixed=TRUE);stopifnot(length(i)==1)
s[i]=paste(s[i],'
  ui=unioneval(x,H,dir,sd,grid,K,t0,j,n,low,high,id)
  exact=ci(x[j],sd,low,high,n)
  stopifnot((exact[1]<=0 && exact[2]>=0)==(pv>=.025 && pv<=.975))
  info[id,]<<-c(ui,exact,x[j],sd)
',sep='\n')
info=matrix(NA_real_,3000,11,dimnames=list(NULL,c('index','components','union_p0','union_includes0','uleft','uright','ratio','pleft','pright','x','se')))
eval(parse(text=s))
stopifnot(all(is.finite(info[records$status=='ok',])),all(is.na(info[records$status!='ok',])))
allruns=cbind(records,info)
write.csv(allruns,sprintf('holdout_%d_%d.csv',N,signal),row.names=FALSE)
