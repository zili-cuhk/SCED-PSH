#!/bin/sh
set -eu
cd "$(dirname "$0")"
if [ "$#" -eq 0 ]; then set -- all; fi
case "$1" in
path|split|reuse|all) ;;
*) echo 'Usage: sh run_R.sh [all|path|split|reuse]' >&2; exit 2;;
esac
job=$(mktemp -d "$PWD/Run.XXXXXXXX")
echo "Outputs in $job"
cp -R PathStudy SplitStudy ReuseStudy "$job/"
cd "$job"
Rscript --vanilla -e 'print(sessionInfo());print(RNGkind())' > R_environment.txt
run_job () {
  echo "Running $(basename "$PWD") $*"
  Rscript --vanilla "$@" >> run.log 2>&1 || { tail -30 run.log; exit 1; }
}
if [ "$1" = all ] || [ "$1" = path ]; then
  ( cd PathStudy
    for n in 300 1000; do
      for f in study.R ipcw.R; do
        run_job "$f" "$n"
        run_job replay.R "$f" "$n"
        run_job union.R "$f" "$n"
      done
      for h in 0 4; do run_job holdout.R "$n" "$h"; done
    done
    run_job summary.R
    run_job invert.R
    run_job check_union.R )
fi
if [ "$1" = all ] || [ "$1" = split ]; then
  ( cd SplitStudy
    for n in 400 800; do for h in 0 1 2; do run_job split.R "$n" "$h" 1500; done; done
    run_job summarize.R )
fi
if [ "$1" = all ] || [ "$1" = reuse ]; then
  ( cd ReuseStudy
    for n in 400 800; do for h in 0 1 2; do run_job reuse.R "$n" "$h" 1500; done; done
    run_job summary.R )
fi
echo "Finished $job"
