#!/bin/bash
# Reproduces the tables and figures of the paper (MATLAB R2021a or later; macOS or Linux).
#
# Every table and figure has its own MATLAB file in this folder (Figure1.m, ..., FigureS1.m; see
# README.md).  Each computes the results it needs that are not yet saved in results/ and writes
# the display to output/; InversionCheck.m and FitDiagnostics.m give numbers quoted in
# Supplementary Sections S3.12 and S3.17.  This script runs them from a shell:
#
#   bash run_all.sh check        tests, and every display file on a miniature of its computations
#                                (a few minutes); must pass before the full run
#   bash run_all.sh              full run in the background: the computations not yet in results/
#                                in parallel MATLAB processes, then every display file
#   bash run_all.sh 4            the same with 4 MATLAB processes (default: from cores and memory)
#   bash run_all.sh status       progress
#   bash run_all.sh stop         stop the MATLAB processes of the run (it resumes where it stopped)
#   bash run_all.sh displays     every display file now, in the foreground (computations missing
#                                in results/ are done first, in this one process)
#   bash run_all.sh Table1       one display file (Figure1, ..., FigureS1, InversionCheck,
#                                FitDiagnostics), in the foreground; bash run_all.sh Table1 check
#                                runs it in check mode
#   bash run_all.sh FixedR       Supplementary Section S3.18 (FixedR.m; a few minutes), in the
#                                foreground; bash run_all.sh FixedR check on a miniature
#
# Tables S25-S28 (Supplementary Sections S3.19-S3.21) come from the R programs in R/:
#   sh R/run_R.sh, then python3 R/export_tables.py R/Run.<name>   (README.md)
#
# Tables 4 and S8-S10 (Section 4) need the public GSE5479 files in data/GSE5479 (README.md).
# Simulation results: results/psh (data from the PSH model, Section 3) and results/csh (data from
# cause-specific hazards, Supplementary Section S3.7 and the pilot study).
# State of the run: results/run/ (units.txt, logs/, progress.txt).

args=()                       # zsh passes "# comment" on to the script: drop it
for a in "$@"; do
  case "$a" in \#*) break ;; esac
  args+=("$a")
done
set -- "${args[@]}"

here="$(cd "$(dirname "$0")" && pwd)"
code="$here/matlab"
res="$here/results"
run="$res/run"
logs="$run/logs"
locks="$run/locks"
done_dir="$run/done"
units="$run/units.txt"
mkdir -p "$logs" "$locks" "$done_dir"

find_matlab() {
  ml="$(command -v matlab || true)"
  if [ -z "$ml" ]; then
    ml="$(ls -d /Applications/MATLAB_R*.app 2>/dev/null | sort | tail -n 1)/bin/matlab"
  fi
  if [ ! -x "$ml" ]; then
    echo "MATLAB not found (looked for 'matlab' on PATH and /Applications/MATLAB_R*.app)"
    exit 2
  fi
  root="$(cd "$(dirname "$ml")/.." && pwd)"
  prefix=()
  if [ "$(uname -m)" = "arm64" ] && [ ! -d "$root/bin/maca64" ] && [ -d "$root/bin/maci64" ]; then
    prefix=(arch -x86_64)      # Intel (maci64) MATLAB on Apple silicon: run it under Rosetta
  fi
}

keepawake() {                  # macOS: keep the computer awake while a worker runs
  if command -v caffeinate > /dev/null; then echo "caffeinate -i"; fi
}

stamp() { echo "$(date '+%Y-%m-%d %H:%M:%S') $*" >> "$run/progress.txt"; }
nworkers() { pgrep -lf "run_all.sh worker" | grep -v caffeinate | wc -l | tr -d ' '; }
ntotal() { if [ -s "$units" ]; then wc -l < "$units" | tr -d ' '; else echo 0; fi; }
ndone() {
  k=0
  if [ -s "$units" ]; then
    while read -r kind id design; do [ -e "$done_dir/${kind}_${id}${design:+_$design}" ] && k=$((k + 1)); done < "$units"
  fi
  echo "$k"
}

ml_run() {             # ml_run single|multi LOGFILE COMMAND   (computational threads, log, MATLAB command)
  opt=()
  [ "$1" = "single" ] && opt=(-singleCompThread)
  "${prefix[@]}" "$ml" "${opt[@]}" -batch "addpath('$here'); addpath(genpath('$code')); $3" < /dev/null > "$2" 2>&1
}

ml_fg() {              # ml_fg LOGFILE COMMAND   (foreground, output also on the screen)
  "${prefix[@]}" "$ml" -batch "addpath('$here'); addpath(genpath('$code')); $2" < /dev/null 2>&1 | tee "$1"
  return "${PIPESTATUS[0]}"
}

check() {
  find_matlab
  echo "Using ${prefix[*]} $ml"
  ml_fg "$res/check.log" "ok = repro_check(); if ~ok, exit(1); end"
  st=$?
  echo "exit status: $st" | tee -a "$res/check.log"
  exit "$st"
}

displays() {
  find_matlab
  ml_fg "$run/displays.log" "ok = repro_displays(); if ~ok, exit(1); end"
  exit $?
}

one() {                # one DISPLAY [check]   (also InversionCheck, FitDiagnostics, FixedR)
  [ -e "$here/$1.m" ] || { echo "no display file $1.m in $here"; exit 2; }
  find_matlab
  if [ "$2" = "check" ]; then cmd="$1('check');"; else cmd="$1;"; fi
  ml_fg "$run/$1.log" "$cmd"
  exit $?
}

post() {               # every display file after the last unit (log: results/run/displays.log)
  find_matlab
  stamp "$1 started the tables and figures"
  ml_run multi "$run/displays.log" "ok = repro_displays(); if ~ok, exit(1); end"
  st=$?
  if [ $st -eq 0 ]; then
    touch "$run/post.done"
    stamp "tables and figures written to output/ (log: results/run/displays.log)"
  else
    stamp "some tables or figures FAILED (exit $st), see results/run/displays.log"
    rmdir "$run/post.lock" 2>/dev/null
  fi
}

worker() {
  w=$1
  find_matlab
  while read -r kind id design; do
    u="${kind}_${id}${design:+_$design}"                # e.g. sced_13_psh, boot_4
    [ -e "$done_dir/$u" ] && continue
    mkdir "$locks/$u" 2>/dev/null || continue           # another worker has this unit
    threads=single                                     # simulations: one thread, as in the paper
    case "$kind" in gse|boot) threads=multi ;; esac
    stamp "worker $w started $kind $id $design"
    ml_run "$threads" "$logs/$u.log" "repro_unit('$kind', $id, '$design');"
    st=$?
    if [ $st -eq 0 ]; then
      touch "$done_dir/$u"
      stamp "worker $w finished $kind $id $design"
    else
      stamp "worker $w FAILED $kind $id $design (exit $st), see results/run/logs/$u.log"
    fi
  done < "$units"
  stamp "worker $w: no units left"
  if [ "$(ndone)" -ge "$(ntotal)" ] && mkdir "$run/post.lock" 2>/dev/null; then
    post "worker $w"
  fi
}

status() {
  if [ ! -e "$units" ]; then
    echo "the full run has not been started"
  else
    echo "finished computations: $(ndone) / $(ntotal)"
  fi
  for d in "$locks"/*; do
    [ -d "$d" ] || continue
    u=$(basename "$d")
    if [ ! -e "$done_dir/$u" ]; then
      last=$(grep -h -E "replication|resample" "$logs/$u.log" 2>/dev/null | tail -n 1)
      echo "  $u running${last:+: $last}"
    fi
  done
  grep -h "FAILED" "$run/progress.txt" 2>/dev/null | tail -n 5
  if [ -e "$run/post.done" ]; then
    echo "tables and figures: done (output/; log: results/run/displays.log)"
  elif [ -d "$run/post.lock" ]; then
    echo "tables and figures: running"
  elif [ -e "$units" ]; then
    echo "tables and figures: after the last computation"
  fi
  echo "MATLAB workers running: $(nworkers)"
}

nproc_default() {
  if [ "$(uname)" = "Darwin" ]; then
    P=$(sysctl -n hw.perflevel0.physicalcpu 2>/dev/null || sysctl -n hw.physicalcpu)
    M=$(( $(sysctl -n hw.memsize) / 1073741824 ))
  else
    P=$(nproc)
    M=$(( $(grep MemTotal /proc/meminfo | awk '{print $2}') / 1048576 ))
  fi
  K=$(( P - 2 ))
  [ "$K" -gt 6 ] && K=6
  [ "$K" -gt $(( M / 3 )) ] && K=$(( M / 3 ))
  [ "$K" -lt 1 ] && K=1
  echo "$K"
}

full() {
  if [ "$(nworkers)" -gt 0 ]; then
    echo "already running"
    status
    exit 0
  fi
  [ -e "$res/check/PASSED" ] || { echo "run the check first:  bash $here/run_all.sh check"; exit 1; }
  find_matlab
  rm -rf "$locks" "$done_dir" "$run/post.lock" "$run/post.done"
  mkdir -p "$locks" "$done_dir"
  echo "looking for the computations that are not yet in results/ ..."
  if ! ml_run multi "$run/todo.log" "repro_todo('$units');"; then
    echo "FAILED, see results/run/todo.log"
    exit 1
  fi
  tail -n 2 "$run/todo.log"
  if [ "$(ntotal)" -eq 0 ]; then
    echo "writing the tables and figures (log: results/run/displays.log) ..."
    mkdir -p "$run/post.lock"
    post "run_all.sh"
    tail -n 22 "$run/displays.log"
    exit 0
  fi
  K="$1"
  [ -z "$K" ] && K=$(nproc_default)
  for w in $(seq 1 "$K"); do
    nohup $(keepawake) bash "$here/run_all.sh" worker "$w" > "$logs/worker$w.log" 2>&1 &
  done
  echo "started $K MATLAB workers at $(date '+%H:%M') for $(ntotal) computations; then every table and figure is written"
  echo "the Terminal window can be closed; progress:  bash $here/run_all.sh status"
}

case "$1" in
  check) check ;;
  status) status ;;
  stop)
    pkill -f "run_all.sh worker"
    pkill -f "repro_unit"
    pkill -f "repro_displays"
    echo "stopped; run 'bash $here/run_all.sh' again to resume"
    ;;
  displays) displays ;;
  worker) worker "$2" ;;
  Figure[0-9]*|Table[0-9]*|TableS[0-9]*|InversionCheck|FitDiagnostics|FixedR) one "$1" "$2" ;;
  ''|[0-9]*) full "$1" ;;
  *) echo "unknown command '$1' (see the comments at the top of run_all.sh)"; exit 2 ;;
esac
