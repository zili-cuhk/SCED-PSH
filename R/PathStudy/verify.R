source('linecheck.R')
inspections=0
args=commandArgs(TRUE)
if(args[1]=='holdout'){
 args=args[-1]
 s=readLines('holdout.R')
 s[grep('^args=',s)]='N=as.integer(args[1]);signal=as.integer(args[2])'
 s[grep('^write.csv',s)]='saved2=read.csv(sprintf("holdout_%d_%d.csv",N,signal));stopifnot(isTRUE(all.equal(allruns,saved2,tolerance=1e-8)))'
}else{
 s=readLines('union.R')
 s[grep('^write.csv',s)]='saved2=read.csv(paste0("union_",tag,".csv"));stopifnot(isTRUE(all.equal(as.matrix(uout),as.matrix(saved2),check.attributes=FALSE,tolerance=1e-8)))'
}
eval(parse(text=s))
cat('PASS',inspections,'direct projection checks and saved results',args,'\n')
