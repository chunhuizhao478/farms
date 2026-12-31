#!/bin/bash
#SBATCH -J farms_3dfull
#SBATCH -p gg
#SBATCH -N 32
#SBATCH --ntasks-per-node=5
#SBATCH -t 48:00:00
#SBATCH -A EAR20006
# One full run of a benchmark case, deck as it is, up to END seconds (1f, 2f hydrostatic and overpressure; 3f rock by depth):
#    CASE=1f END=12 bash submit.sh full_3dbench_vista.sbatch
# Go on from the newest checkpoint of an earlier run folder (or from STEP), in a new folder:
#    CASE=1f END=20 FROM=<run folder> bash submit.sh full_3dbench_vista.sbatch
# Time, from test 1286195 (case1f, 32 nodes, 4 threads per rank): 46.5 s per step with the CSV files every 2 steps, static solve
# 12 min, set-up 21 min.  2400 steps (12 s) take 31.6 h; field output, checkpoints and gdb are not in it.  48 h is the longest job
# gg allows.  case1f to 20 s needs two jobs.  case2f has the same mesh; case3f has another one (6.65 M tets, averaging to 4 km on
# both sides); their time per step is not measured.
# Memory: 91 GiB per node in that test (MaxRSS); 83 GiB committed before step 1 (1287051).  A checkpoint is about 120 GB (coarse
# mesh times number of tets), 0.7 GB per rank; the deck keeps two.  Every rank runs under gdb: a crash prints the stack.
# cores/mem_<node>.txt: committed memory (GiB) each minute; a node allows 118.8 GiB, past it an allocation fails and the run stops.
source "$SLURM_SUBMIT_DIR/env.sh"; source "$SLURM_SUBMIT_DIR/guard.sh"; guard job; need_build
THREADS=${THREADS:-4}
[[ $THREADS =~ ^[1234]$ ]] || { echo "ERROR: THREADS=$THREADS is not 1 to 4 (memory)"; exit 2; }
[[ $END =~ ^[0-9]+(\.[0-9]+)?$ ]] || { echo "ERROR: give END, the end time in s"; exit 2; }
[ -z "$STEP" ] || { [ -n "$FROM" ] && [[ $STEP =~ ^[0-9]+$ ]]; } || { echo "ERROR: STEP is a number and needs FROM"; exit 2; }
[ -n "$SLURM_NNODES" ] || { echo "ERROR: no number of nodes"; exit 2; }
command -v gdb || { echo "ERROR: no gdb"; exit 2; }
D=$RUNS/full${CASE}_$SLURM_JOB_ID; bash "$SLURM_SUBMIT_DIR/lay_out_bench.sh" "$D" "$CASE" || exit 2
source "$SLURM_SUBMIT_DIR/run_case.sh"
# Memory already in use by something else (up to 31 GiB on some nodes, jobs 1288346 and 1289901): such a node gets fewer ranks.
PER_NODE=$((SLURM_NTASKS / SLURM_NNODES)); n=; source "$SLURM_SUBMIT_DIR/layout.sh"
ibrun bash "$SLURM_SUBMIT_DIR/node_mem.sh" > "$D/node_mem.txt" 2>&1
grep -a ' committed ' "$D/node_mem.txt" | sort -k3 -gr | head -12
C=$D/case$CASE; X=(end_time="$END")
if [ -n "$FROM" ]; then
   O=$FROM/case$CASE
   grep -q "farms commit $(git -C "$ROOT" rev-parse HEAD)," "$FROM/RUN_INFO" || { echo "ERROR: $FROM is of another commit"; exit 2; }
   grep -aEq "Num Threads: +$THREADS\$" "$O"/dynamic_solve/run.log || { echo "ERROR: $FROM did not run with $THREADS threads"; exit 2; }
   for f in "$C"/*/*.i; do cmp "$f" "$O/${f#"$C/"}" || { echo "ERROR: other deck in $FROM"; exit 2; }; done
   ln -s "$O"/static_solve/static_solve_uniform200m_out.e "$C/static_solve/" || exit 2
   cp=$(ls -d "$O"/dynamic_solve/*_out_cp) || exit 2
   if [ -z "$STEP" ]; then      # the newest checkpoint, or the one before if the newest is smaller (job ended while writing it)
      read -r a b <<< "$(ls "$cp" | grep -o '^[0-9]*-restart-0\.rd$' | cut -d- -f1 | sort -rn | tr '\n' ' ')"
      size() { du -bc "$cp/$1"-restart-*.rd | tail -1 | cut -f1; }
      STEP=$a; [ -z "$b" ] || [ $(($(size "$a") * 100)) -ge $(($(size "$b") * 99)) ] || STEP=$b
   fi
   [[ $STEP =~ ^[0-9]+$ ]] || { echo "ERROR: no checkpoint in $cp"; exit 2; }
   n=$(ls -d "$cp/$STEP"-restart-*.rd | wc -l); [ "$n" -gt 0 ] || { echo "ERROR: no checkpoint $cp/$STEP"; exit 2; }
   echo "restart from $cp/$STEP" | tee -a "$D/RUN_INFO"
   X+=(Problem/restart_file_base="$cp/$STEP")
fi
# a restart runs with the number of ranks of its checkpoint; below 120 ranks 12 s might not fit in 48 h (31.6 h with 160)
layout "$D/node_mem.txt" $n && placed "$D/placed.txt" || exit 2
echo "ranks: $RANKS, per node: $SLURM_TASKS_PER_NODE" >> "$D/RUN_INFO"
[ "$RANKS" -ge "${MIN_RANKS:-120}" ] || { echo "ERROR: only $RANKS ranks"; exit 2; }
if [ -z "$FROM" ]; then
   cd "$C/static_solve" && WRAP="bash $SLURM_SUBMIT_DIR/pin.sh" run_case static_solve_uniform200m.i \
      && grep -aq 'Solve Converged' run.log || { echo "RESULT FAIL static"; exit 1; }
fi
rc=0; export OMP_NUM_THREADS=$THREADS
cd "$C/dynamic_solve" || exit 1
WRAP="bash $SLURM_SUBMIT_DIR/pin.sh bash $SLURM_SUBMIT_DIR/gdb_rank.sh"
run_case dynamic*_uniform200m.i --n-threads="$THREADS" "${X[@]}" \
   Postprocessors/max_alpha/{type=ElementExtremeValue,variable=alpha_damagedvar_aux} \
   Postprocessors/max_B/{type=ElementExtremeValue,variable=B_aux} || rc=1
for f in $(grep -ls '=== stack' gdb/rank_*.log); do echo "--- $f"; grep -a -A25 -m1 'received signal' "$f"; rc=1; done
echo "largest committed memory per node (GiB):"; for f in cores/mem_*.txt; do sort -k2 -g "$f" | tail -1; done | sort -k2 -g | tail -3
tr -d '\0' < run.log > log.txt; grep -Eq "Num Threads: +$THREADS\$" log.txt || { echo "ERROR: not $THREADS threads"; rc=1; }
grep -Eq "Num Processors: +$RANKS\$" log.txt || { echo "ERROR: not $RANKS ranks"; rc=1; }
python3 "$SLURM_SUBMIT_DIR/check_csv.py" 3 "$C/dynamic_solve" slip "alpha>0" "$END" || rc=1
echo "RESULT $([ $rc = 0 ] && echo PASS || echo FAIL)  $D"; exit $rc
