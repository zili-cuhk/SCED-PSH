# Monte Carlo standard errors for Tables S25-S28 (Supplementary Sections S3.19-S3.21), from the
# replication records of one complete run (Run.* directory of run_R.sh).  Base R.  Reads only;
# writes the CSV named by the second argument, outside the run directory.
#   Rscript --vanilla mc_errors.R <Run directory> <output csv>
# Every proportion is k/m in percent with the binomial Monte Carlo standard error
# 100*sqrt(p*(1-p)/m); a paired difference of two 0/1 indicators on the same reports has the
# standard error 100*sd(a-b)/sqrt(m).  A zero denominator gives NA and missing_denominator = 1.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2)
run <- args[1]
out <- args[2]
stopifnot(dir.exists(run))
rows <- list()

add <- function(tab, n, cell, quantity, k, m) {
  p <- if (m > 0) k / m else NA_real_
  se <- if (m > 0) sqrt(p * (1 - p) / m) else NA_real_
  rows[[length(rows) + 1]] <<- data.frame(table = tab, n = n, cell = cell, quantity = quantity,
    numerator = k, denominator = m, percent = 100 * p, mcse_percent = 100 * se,
    missing_denominator = as.integer(m == 0), stringsAsFactors = FALSE)
}

paired <- function(tab, n, cell, quantity, a, b) {
  stopifnot(length(a) == length(b))
  m <- length(a)
  d <- a - b
  est <- if (m > 0) 100 * mean(d) else NA_real_
  se <- if (m > 1) 100 * sd(d) / sqrt(m) else NA_real_
  rows[[length(rows) + 1]] <<- data.frame(table = tab, n = n, cell = cell, quantity = quantity,
    numerator = sum(d), denominator = m, percent = est, mcse_percent = se,
    missing_denominator = as.integer(m == 0), stringsAsFactors = FALSE)
}

near <- function(u, v) isTRUE(abs(u - v) < 1e-9)

# S25: path inference for the prespecified variable, h = 0
summ <- read.csv(file.path(run, 'PathStudy', 'summary.csv'), stringsAsFactors = FALSE)
for (f in c('path_300', 'path_1000', 'ipcw_300', 'ipcw_1000')) {
  d <- read.csv(file.path(run, 'PathStudy', paste0(f, '.csv')), stringsAsFactors = FALSE)
  n <- as.integer(sub('.*_', '', f))
  cell <- if (startsWith(f, 'path')) 'administrative censoring' else 'additional uniform censoring'
  a <- d[d$status == 'ok', ]
  sel <- sum(d$keep3, na.rm = TRUE)
  add('S25', n, cell, 'selected among all samples', sel, nrow(d))
  add('S25', n, cell, 'outside among selected', sum(d$status == 'outside'), sel)
  add('S25', n, cell, 'reported among all samples', nrow(a), nrow(d))
  add('S25', n, cell, 'Wald coverage of 0 among reports', sum(a$wald), nrow(a))
  add('S25', n, cell, 'path coverage of 0 among reports', sum(a$covered), nrow(a))
  paired('S25', n, cell, 'path minus Wald coverage of 0', a$covered, a$wald)
  s <- summ[summ$file == paste0(f, '.csv'), ]
  stopifnot(nrow(s) == 1, near(100 * mean(a$covered), s$pathpct), near(100 * mean(a$wald), s$waldpct))
  u <- read.csv(file.path(run, 'PathStudy', paste0('union_', f, '.csv')))
  stopifnot(identical(as.integer(u$id), as.integer(a$id)))
  add('S25 union (exploratory)', n, cell, 'union coverage of 0 among reports', sum(u$covered), nrow(u))
  paired('S25 union (exploratory)', n, cell, 'path minus union coverage of 0', a$covered, u$covered)
}

# S26: independent samples with additional random censoring, h = 0 and 4
hs <- read.csv(file.path(run, 'PathStudy', 'holdout_summary.csv'))
for (h in c(0L, 4L)) for (n in c(300L, 1000L)) {
  d <- read.csv(file.path(run, 'PathStudy', sprintf('holdout_%d_%d.csv', n, h)), stringsAsFactors = FALSE)
  a <- d[d$status == 'ok', ]
  cell <- sprintf('h = %d', h)
  theta <- h / sqrt(n)
  pcov <- as.integer(a$pleft <= theta & a$pright >= theta)
  ucov <- as.integer(a$uleft <= theta & a$uright >= theta)
  prej <- as.integer(a$covered == 0)
  urej <- as.integer(a$union_includes0 == 0)
  add('S26', n, cell, 'selected among all samples', sum(d$keep3, na.rm = TRUE), nrow(d))
  add('S26', n, cell, 'outside among selected', sum(d$status == 'outside'), sum(d$keep3, na.rm = TRUE))
  add('S26', n, cell, 'reported among all samples', nrow(a), nrow(d))
  add('S26', n, cell, 'path coverage of h/sqrt(n) among reports', sum(pcov), nrow(a))
  add('S26', n, cell, 'union coverage of h/sqrt(n) among reports', sum(ucov), nrow(a))
  paired('S26', n, cell, 'path minus union coverage of h/sqrt(n)', pcov, ucov)
  add('S26', n, cell, 'path interval excludes 0 among reports', sum(prej), nrow(a))
  add('S26', n, cell, 'union interval excludes 0 among reports', sum(urej), nrow(a))
  paired('S26', n, cell, 'path minus union exclusion of 0', prej, urej)
  add('S26', n, cell, 'path interval excludes 0 among all samples', sum(prej), nrow(d))
  add('S26', n, cell, 'union interval excludes 0 among all samples', sum(urej), nrow(d))
  s <- hs[hs$n == n & hs$h == h, ]
  stopifnot(nrow(s) == 1, near(100 * mean(pcov), s$pathcov), near(100 * mean(ucov), s$ucov),
            near(100 * mean(prej), s$pathrej), near(100 * mean(urej), s$urej))
}

# S27: selected target, independent halves (reuse, independent refit, augmented refit)
ss <- read.csv(file.path(run, 'SplitStudy', 'summary.csv'))
for (n in c(400L, 800L)) for (dd in 0:2) {
  d <- read.csv(file.path(run, 'SplitStudy', sprintf('split_%d_%d_1500.csv', n, dd)))
  x <- d[d$size > 0, ]
  cell <- sprintf('design %d', dd)
  add('S27', n, cell, 'reports among all samples', nrow(x), nrow(d))
  add('S27', n, cell, 'selected null target among reports', sum(x$truth == 0), nrow(x))
  for (k in c('reuse', 'hold', 'aug'))
    add('S27', n, cell, paste(k, 'coverage among reports'), sum(x[[paste0(k, '_cover')]]), nrow(x))
  paired('S27', n, cell, 'aug minus hold coverage', x$aug_cover, x$hold_cover)
  paired('S27', n, cell, 'reuse minus hold coverage', x$reuse_cover, x$hold_cover)
  paired('S27', n, cell, 'aug minus reuse coverage', x$aug_cover, x$reuse_cover)
  if (dd > 0) {                     # designs 1 and 2 have the weak target beta_2 = +-0.18
    weak <- x[abs(abs(x$truth) - 0.18) < 1e-12, ]
    add('S27', n, cell, 'weak target selected among all samples', nrow(weak), nrow(d))
    for (k in c('reuse', 'hold', 'aug'))
      add('S27', n, cell, paste('weak target:', k, 'excludes 0 among its reports'),
          sum(weak[[paste0(k, '_reject')]]), nrow(weak))
  }
  s <- ss[ss$n == n & ss$h == dd, ]
  stopifnot(nrow(s) == 1, s$m == nrow(x), near(100 * mean(x$aug_cover), s$augpc),
            near(100 * mean(x$hold_cover), s$holdpc), near(100 * mean(x$reuse_cover), s$reusepc))
}

# S28: selected target, full-sample reuse with reporting checks and Bonferroni cutoff
rs <- read.csv(file.path(run, 'ReuseStudy', 'reuse_summary.csv'))
for (n in c(400L, 800L)) for (dd in 0:2) {
  d <- read.csv(file.path(run, 'ReuseStudy', sprintf('reuse_%d_%d_1500.csv', n, dd)))
  ok <- which(d$size > 0 & !is.na(d$pass) & d$pass == 1)
  x <- d[ok, ]
  cell <- sprintf('design %d', dd)
  add('S28', n, cell, 'selections among all samples', sum(d$size > 0), nrow(d))
  add('S28', n, cell, 'reports (checks passed) among all samples', nrow(x), nrow(d))
  add('S28', n, cell, 'adjusted interval misses among all samples', sum(x$adjusted == 0), nrow(d))
  add('S28', n, cell, 'ordinary coverage among reports', sum(x$naive), nrow(x))
  add('S28', n, cell, 'adjusted coverage among reports', sum(x$adjusted), nrow(x))
  paired('S28', n, cell, 'adjusted minus ordinary coverage', x$adjusted, x$naive)
  add('S28', n, cell, 'adjusted interval excludes 0 among reports', sum(x$reject), nrow(x))
  s <- rs[rs$n == n & rs$design == dd, ]
  stopifnot(nrow(s) == 1, s$N == nrow(x), s$miss == sum(x$adjusted == 0),
            near(100 * mean(x$adjusted), s$adj), near(100 * mean(x$naive), s$naive))
}

res <- do.call(rbind, rows)
write.csv(res, out, row.names = FALSE)
cat('written', out, ':', nrow(res), 'rows;', sum(res$missing_denominator), 'with a zero denominator\n')
