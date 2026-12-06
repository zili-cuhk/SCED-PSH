#!/bin/bash
# Reproduces the simulation tables and figures of the paper (MATLAB; macOS or Linux).
#
#   bash run_all.sh check      tests and a miniature of the whole pipeline (a few minutes);
#                              must pass before the full run (writes results/check/PASSED)
#   bash run_all.sh pilot      pilot study for SCED's criterion and candidate set (Supplementary
#                              Section S3.4): 40 independent data sets in each of cells 1-44, in
#                              the background; the comparison is written to output/pilot_grid.csv
#                              (when all 44 cells are finished, only the comparison is redone)
#   bash run_all.sh            full run in the background (resumes an interrupted run); when the
#                              last unit has finished, every table and figure is written to output/
#   bash run_all.sh threshold  after the full run: GSELO's zero threshold (Supplementary Table S7),
#                              GSELO refitted on the data sets of Tables 1-2 (cells 13-44) and its
#                              path thresholded at 1e-5, ..., 1e-3, compared with SCED (no
#                              threshold); in the background, then output/tableS7_gselo_threshold.*
#   bash run_all.sh 4          the same with 4 MATLAB processes (default: from cores and memory)
#   bash run_all.sh status     progress
#   bash run_all.sh stop       stop all workers
#   bash run_all.sh displays   tables and figures from the results so far (output/)
#   bash run_all.sh table4 DIR    Section 4 / Table 4 from the public GSE5479 files in DIR (see
#                              matlab/realdata/prepare_gse5479.m; DIR can also be the .csv it writes)
#   bash run_all.sh table4boot DIR [B]   bootstrap selection frequencies for Section 4 (B resamples,
#                              default 200), in the background; output/table4_bootstrap.csv
#
# Units of work: SCED in each of the 46 cells (matlab/simulation/paper_cells.m) and the seven
# competing methods in cells 13-44 (Tables 1-2, Figure 6).  Results in results/ (one .mat file
# per cell and method), logs in results/logs/, start and end times in results/progress.txt.
# The full run takes about 1 hour with 2 MATLAB processes on a recent laptop.

here="$(cd "$(dirname "$0")" && pwd)"
code="$here/matlab"
res="$here/results"
out="$here/output"
logs="$res/logs"
locks="$res/locks"
done_dir="$res/done"
units="$res/units.txt"
mkdir -p "$logs" "$locks" "$done_dir" "$out"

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

stamp() { echo "$(date '+%Y-%m-%d %H:%M:%S') $*" >> "$res/progress.txt"; }
nworkers() { pgrep -lf "run_all.sh worker" | grep -v caffeinate | wc -l | tr -d ' '; }
ntotal() { wc -l < "$units" | tr -d ' '; }
ndone() {
  k=0
  while read -r kind id; do [ -e "$done_dir/${kind}_$id" ] && k=$((k + 1)); done < "$units"
  echo "$k"
}

make_units() {          # longest first
  : > "$units"
  for id in $(seq 1 12); do echo "sced $id" >> "$units"; done
  for id in $(seq 13 44); do echo "sced $id" >> "$units"; echo "comp $id" >> "$units"; done
  echo "sced 45" >> "$units"
  echo "sced 46" >> "$units"
}

matlab_run() {          # matlab_run LOGFILE COMMAND
  "${prefix[@]}" "$ml" -singleCompThread -batch "addpath(genpath('$code')); $2" < /dev/null > "$1" 2>&1
}

check() {
  find_matlab
  log="$res/check.log"
  echo "Using ${prefix[*]} $ml" | tee "$log"
  "${prefix[@]}" "$ml" -singleCompThread -batch \
      "addpath(genpath('$code')); ok = repro_check('$res/check'); if ~ok, exit(1); end" < /dev/null 2>&1 | tee -a "$log"
  st=${PIPESTATUS[0]}
  echo "exit status: $st" | tee -a "$log"
  exit "$st"
}

displays() {
  find_matlab
  log="$res/displays.log"
  echo "Using ${prefix[*]} $ml" | tee "$log"
  "${prefix[@]}" "$ml" -batch "addpath(genpath('$code')); make_all_displays('$res', '$out');" \
      < /dev/null 2>&1 | tee -a "$log"
  st=${PIPESTATUS[0]}
  echo "exit status: $st" | tee -a "$log"
  exit "$st"
}

table4() {
  find_matlab
  [ -e "$1" ] || { echo "not found: $1"; exit 2; }
  if [ -d "$1" ]; then f="$(cd "$1" && pwd)"; else f="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; fi
  log="$res/table4.log"
  echo "Using ${prefix[*]} $ml" | tee "$log"
  "${prefix[@]}" "$ml" -batch "addpath(genpath('$code')); table4_gse5479('$f', '$out');" \
      < /dev/null 2>&1 | tee -a "$log"
  st=${PIPESTATUS[0]}
  echo "exit status: $st" | tee -a "$log"
  exit "$st"
}

table4boot() {
  find_matlab
  [ -e "$1" ] || { echo "not found: $1"; exit 2; }
  if [ -d "$1" ]; then f="$(cd "$1" && pwd)"; else f="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; fi
  B="${2:-200}"
  if pgrep -f "table4_bootstrap" > /dev/null; then echo "the bootstrap is already running"; exit 0; fi
  nohup $(keepawake) "${prefix[@]}" "$ml" -batch "addpath(genpath('$code')); table4_bootstrap('$f', '$out', $B);" \
      < /dev/null > "$res/table4_bootstrap.log" 2>&1 &
  echo "started the bootstrap ($B resamples) at $(date '+%H:%M'); the Terminal window can be closed"
  echo "progress: bash $here/run_all.sh status   (log: results/table4_bootstrap.log)"
}

post() {                # every display after the last unit (log: results/displays.log)
  find_matlab
  stamp "$1 started the tables and figures"
  "${prefix[@]}" "$ml" -batch "addpath(genpath('$code')); make_all_displays('$res', '$out');" \
      < /dev/null > "$res/displays.log" 2>&1
  st=$?
  if [ $st -eq 0 ]; then
    touch "$res/post.done"
    stamp "tables and figures written to output/"
  else
    stamp "tables and figures FAILED (exit $st), see results/displays.log"
    rmdir "$res/post.lock" 2>/dev/null
  fi
}

status() {
  if [ -s "$res/table4_bootstrap.log" ]; then
    echo "Section 4 bootstrap: $(grep -h 'resample' "$res/table4_bootstrap.log" | tail -n 1)"
    grep -q "^written" "$res/table4_bootstrap.log" && echo "  done: output/table4_bootstrap.csv"
  fi
  if [ -s "$res/pilot/units.txt" ]; then
    pilot_dirs
    echo "pilot study: $(pilot_ndone) / 44 cells finished"
    [ -e "$out/pilot_grid_choice.txt" ] && cat "$out/pilot_grid_choice.txt"
  fi
  if [ -s "$res/threshold/units.txt" ]; then
    thr_dirs
    echo "GSELO threshold study (Table S7): $(thr_ndone) / 32 cells finished"
    if [ -d "$tres/table.lock" ] && [ -e "$out/tableS7_gselo_threshold.csv" ]; then
      echo "  Table S7 written: output/tableS7_gselo_threshold.tex/.csv (log: results/threshold/table.log)"
    fi
  fi
  [ -s "$units" ] || { echo "the full run has not been started"; return; }
  echo "finished units: $(ndone) / $(ntotal)"
  for d in "$locks"/*; do
    [ -d "$d" ] || continue
    u=$(basename "$d")
    if [ ! -e "$done_dir/$u" ]; then
      lastrep=$(grep -h "replication" "$logs/$u.log" 2>/dev/null | tail -n 1)
      echo "  $u running${lastrep:+: $lastrep}"
    fi
  done
  grep -h "FAILED" "$res/progress.txt" 2>/dev/null | tail -n 5
  if [ -e "$res/post.done" ]; then
    echo "tables and figures: done (output/, results/displays.log)"
  elif [ -d "$res/post.lock" ]; then
    echo "tables and figures: running"
  else
    echo "tables and figures: after the last unit"
  fi
  echo "MATLAB workers running: $(nworkers)"
}

pilot_dirs() {
  pres="$res/pilot"; plogs="$pres/logs"; plocks="$pres/locks"; pdone="$pres/done"
  punits="$pres/units.txt"
  mkdir -p "$plogs" "$plocks" "$pdone"
}
pilot_ndone() { k=0; while read -r id; do [ -e "$pdone/pilot_$id" ] && k=$((k + 1)); done < "$punits"; echo "$k"; }

pilot_worker() {
  w=$1
  find_matlab
  pilot_dirs
  while read -r id; do
    u="pilot_$id"
    [ -e "$pdone/$u" ] && continue
    mkdir "$plocks/$u" 2>/dev/null || continue
    stamp "pilot worker $w started cell $id"
    matlab_run "$plogs/$u.log" "run_pilot_cell($id, '$res');"
    st=$?
    if [ $st -eq 0 ]; then
      touch "$pdone/$u"
      stamp "pilot worker $w finished cell $id"
    else
      stamp "pilot worker $w FAILED cell $id (exit $st), see results/pilot/logs/$u.log"
    fi
  done < "$punits"
  if [ "$(pilot_ndone)" -ge 44 ] && mkdir "$pres/summary.lock" 2>/dev/null; then
    "${prefix[@]}" "$ml" -batch "addpath(genpath('$code')); pilot_grid_summary('$res', '$out');" \
        < /dev/null > "$pres/summary.log" 2>&1
    if [ $? -eq 0 ]; then
      stamp "pilot study written to output/pilot_grid.csv: $(cat "$out/pilot_grid_choice.txt")"
    else
      stamp "pilot summary FAILED, see results/pilot/summary.log"
      rmdir "$pres/summary.lock"
    fi
  fi
}

thr_dirs() {
  tres="$res/threshold"; tlogs="$tres/logs"; tlocks="$tres/locks"; tdone="$tres/done"
  tunits="$tres/units.txt"
  mkdir -p "$tlogs" "$tlocks" "$tdone"
}
thr_ndone() { k=0; while read -r id; do [ -e "$tdone/thr_$id" ] && k=$((k + 1)); done < "$tunits"; echo "$k"; }

thr_table() {           # Table S7 from the threshold results (log: results/threshold/table.log)
  "${prefix[@]}" "$ml" -batch "addpath(genpath('$code')); tableS7('$res', '$out');" \
      < /dev/null > "$tres/table.log" 2>&1
}

thr_worker() {
  w=$1
  find_matlab
  thr_dirs
  while read -r id; do
    u="thr_$id"
    [ -e "$tdone/$u" ] && continue
    mkdir "$tlocks/$u" 2>/dev/null || continue
    stamp "threshold worker $w started cell $id"
    matlab_run "$tlogs/$u.log" "run_threshold_cell($id, '$tres');"
    st=$?
    if [ $st -eq 0 ]; then
      touch "$tdone/$u"
      stamp "threshold worker $w finished cell $id"
    else
      stamp "threshold worker $w FAILED cell $id (exit $st), see results/threshold/logs/$u.log"
    fi
  done < "$tunits"
  if [ "$(thr_ndone)" -ge 32 ] && mkdir "$tres/table.lock" 2>/dev/null; then
    if thr_table; then
      stamp "GSELO threshold study written to output/tableS7_gselo_threshold.tex/.csv"
    else
      stamp "Table S7 FAILED, see results/threshold/table.log"
      rmdir "$tres/table.lock"
    fi
  fi
}

threshold() {
  thr_dirs
  [ -e "$res/check/PASSED" ] || { echo "run the check first:  bash $here/run_all.sh check"; exit 1; }
  ns=0
  for id in $(seq 13 44); do [ -e "$done_dir/sced_$id" ] && [ -e "$done_dir/comp_$id" ] && ns=$((ns + 1)); done
  if [ "$ns" -lt 32 ]; then
    echo "Table S7 uses the SCED and GSELO results of Tables 1-2; finish the full run first ($ns of 32 cells)"
    exit 1
  fi
  if pgrep -lf "run_all.sh thr_worker" | grep -v caffeinate > /dev/null; then
    echo "the threshold study is already running ($(thr_ndone) of 32 cells finished)"; exit 0
  fi
  : > "$tunits"
  for id in $(seq 13 44); do echo "$id" >> "$tunits"; done
  for d in "$tlocks"/*; do
    [ -d "$d" ] || continue
    u=$(basename "$d")
    [ -e "$tdone/$u" ] || rmdir "$d"
  done
  find_matlab
  if [ "$(thr_ndone)" -ge 32 ]; then
    echo "all 32 cells are finished; writing Table S7 (output/tableS7_gselo_threshold.tex/.csv)"
    rmdir "$tres/table.lock" 2>/dev/null
    mkdir -p "$tres/table.lock"
    thr_table || { echo "Table S7 FAILED, see results/threshold/table.log"; rmdir "$tres/table.lock"; exit 1; }
    tail -n 40 "$tres/table.log"
    exit 0
  fi
  K="$1"
  [ -z "$K" ] && K=$(nproc_default)
  for w in $(seq 1 "$K"); do
    nohup $(keepawake) bash "$here/run_all.sh" thr_worker "$w" > "$tlogs/worker$w.log" 2>&1 &
  done
  echo "started $K MATLAB workers for the threshold study at $(date '+%H:%M'); $(thr_ndone) of 32 cells were already finished"
  echo "the Terminal window can be closed; progress:  bash $here/run_all.sh status"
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

pilot() {
  pilot_dirs
  [ -e "$res/check/PASSED" ] || { echo "run the check first:  bash $here/run_all.sh check"; exit 1; }
  if pgrep -lf "run_all.sh pilot_worker" | grep -v caffeinate > /dev/null; then
    echo "the pilot study is already running ($(pilot_ndone) of 44 cells finished)"; exit 0
  fi
  : > "$punits"
  for id in $(seq 1 44); do echo "$id" >> "$punits"; done
  for d in "$plocks"/*; do
    [ -d "$d" ] || continue
    u=$(basename "$d")
    [ -e "$pdone/$u" ] || rmdir "$d"
  done
  if [ "$(pilot_ndone)" -ge 44 ]; then
    echo "all 44 pilot cells are finished; summarizing them (output/pilot_grid.csv)"
    find_matlab
    "${prefix[@]}" "$ml" -batch "addpath(genpath('$code')); pilot_grid_summary('$res', '$out');" \
        < /dev/null > "$pres/summary.log" 2>&1 || { echo "pilot summary FAILED, see results/pilot/summary.log"; exit 1; }
    cat "$out/pilot_grid_choice.txt"
    exit 0
  fi
  find_matlab
  K="$1"
  [ -z "$K" ] && K=$(nproc_default)
  for w in $(seq 1 "$K"); do
    nohup $(keepawake) bash "$here/run_all.sh" pilot_worker "$w" > "$plogs/worker$w.log" 2>&1 &
  done
  echo "started $K MATLAB workers for the pilot study at $(date '+%H:%M'); $(pilot_ndone) of 44 cells were already finished"
  echo "the Terminal window can be closed; progress:  bash $here/run_all.sh status"
}

worker() {
  w=$1
  find_matlab
  while read -r kind id; do
    u="${kind}_$id"
    [ -e "$done_dir/$u" ] && continue
    mkdir "$locks/$u" 2>/dev/null || continue          # another worker has this unit
    if [ "$kind" = "sced" ]; then
      cmd="run_sced_cell($id, '$res');"
    else
      cmd="run_competitors_cell($id, [], 200, '$res', '$res');"
    fi
    stamp "worker $w started $kind $id"
    matlab_run "$logs/$u.log" "$cmd"
    st=$?
    if [ $st -eq 0 ]; then
      touch "$done_dir/$u"
      stamp "worker $w finished $kind $id"
    else
      stamp "worker $w FAILED $kind $id (exit $st), see results/logs/$u.log"
    fi
  done < "$units"
  stamp "worker $w: no units left"
  if [ "$(ndone)" -ge "$(ntotal)" ] && mkdir "$res/post.lock" 2>/dev/null; then
    post "worker $w"
  fi
}

case "$1" in
  check) check ;;
  displays) displays ;;
  table4) table4 "$2" ;;
  table4boot) table4boot "$2" "$3"; exit 0 ;;
  status) status; exit 0 ;;
  stop)
    pkill -f "run_all.sh worker"
    pkill -f "run_all.sh pilot_worker"
    pkill -f "run_all.sh thr_worker"
    pkill -f "run_threshold_cell"
    pkill -f "run_pilot_cell"
    pkill -f "run_sced_cell"
    pkill -f "run_competitors_cell"
    echo "stopped; run 'bash $here/run_all.sh' again to resume"
    exit 0 ;;
  worker) worker "$2"; exit 0 ;;
  pilot) pilot "$2"; exit 0 ;;
  pilot_worker) pilot_worker "$2"; exit 0 ;;
  threshold) threshold "$2"; exit 0 ;;
  thr_worker) thr_worker "$2"; exit 0 ;;
esac

if [ "$(nworkers)" -gt 0 ]; then
  echo "already running"
  status
  exit 0
fi
if [ ! -e "$res/check/PASSED" ]; then
  echo "run the check first:  bash $here/run_all.sh check"
  exit 1
fi
make_units
for d in "$locks"/*; do                                  # units that started but did not finish
  [ -d "$d" ] || continue
  u=$(basename "$d")
  [ -e "$done_dir/$u" ] || rmdir "$d"
done
if [ "$(ndone)" -ge "$(ntotal)" ]; then
  echo "all $(ntotal) units are finished"
  if [ ! -e "$res/post.done" ]; then
    rmdir "$res/post.lock" 2>/dev/null
    mkdir "$res/post.lock" && post "run_all.sh"
  fi
  tail -n 1 "$res/progress.txt"
  exit 0
fi
find_matlab
K="$1"
[ -z "$K" ] && K=$(nproc_default)
for w in $(seq 1 "$K"); do
  nohup $(keepawake) bash "$here/run_all.sh" worker "$w" > "$logs/worker$w.log" 2>&1 &
done
echo "started $K MATLAB workers at $(date '+%H:%M'); $(ndone) of $(ntotal) units were already finished"
echo "the Terminal window can be closed; progress:  bash $here/run_all.sh status"
