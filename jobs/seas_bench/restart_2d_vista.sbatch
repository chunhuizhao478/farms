#!/bin/bash
#SBATCH -J farms_2d_restart
#SBATCH -p gg
#SBATCH -N 2
#SBATCH --ntasks-per-node=72
#SBATCH -t 24:00:00
#SBATCH -A EAR20006
# Continue the full 2D run with damage from its checkpoint at step 2777 (1.3885 s) to 3 s, every rank under gdb:
#    bash submit.sh restart_2d_vista.sbatch
# Run 1272583 crashed at step 2801.  If it crashes again, gdb/rank_<n>.log has the stack after about 10 to 15 min.
# If not, 3223 steps of 18.6 s (steps 2700 to 2800 of that run) = 17 h; the limit is 1.4 times that.  gdb on 144 ranks was not timed.
# --recover does not work here: a checkpoint does not keep the link between the two fault sides.  A restart builds the mesh again.
source "$SLURM_SUBMIT_DIR/env.sh"; source "$SLURM_SUBMIT_DIR/guard.sh"; guard job; need_build
OLD=$RUNS/long2d_damage_1272583/2d; STEP=2777
CP=$OLD/test_planarfault_main_checkpoints_cp/$STEP
[ "$(ls -d "$CP"-restart-*.rd | wc -l)" = "$SLURM_NTASKS" ] || { echo "ERROR: no checkpoint $CP of $SLURM_NTASKS ranks"; exit 2; }
command -v gdb || { echo "ERROR: no gdb"; exit 2; }
D=$RUNS/restart2d_damage_$SLURM_JOB_ID; bash "$SLURM_SUBMIT_DIR/lay_out.sh" "$D" || exit 2
cp "$SLURM_SUBMIT_DIR/restart_2d.i" "$D/2d/"
source "$SLURM_SUBMIT_DIR/run_case.sh"
rc=0; cd "$D/2d" && WRAP="bash $SLURM_SUBMIT_DIR/gdb_rank.sh" run_case test_planarfault_main.i restart_2d.i Problem/restart_file_base="$CP" || rc=1
for f in $(grep -ls '=== stack' gdb/rank_*.log); do echo "--- $f"; grep -a -A25 -m1 'received signal' "$f"; rc=1; done
python3 "$SLURM_SUBMIT_DIR/check_restart.py" "$OLD" "$D/2d" $STEP 3.0 || rc=1
python3 "$SLURM_SUBMIT_DIR/check_csv.py" 2 "$D/2d" slip any || rc=1
echo "RESULT $([ $rc = 0 ] && echo PASS || echo FAIL)  $D/2d"; exit $rc
