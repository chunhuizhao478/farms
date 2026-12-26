#!/bin/bash
#SBATCH -J farms_2d
#SBATCH -p gg
#SBATCH -N 2
#SBATCH --ntasks-per-node=72
#SBATCH -t 30:00:00
#SBATCH -A EAR20006
# One full 2D run, 3 s (6000 steps):  bash submit.sh long_2d_vista.sbatch      with damage, the deck as it is
#                                     CASE=nodamage bash submit.sh long_2d_vista.sbatch     Cd_constant = 1e-10
# The time limit is a guess: 22 h 09 m on 128 Expanse ranks (README.md of the example, no log), times 1.35.  Check it against the time per step
# of test_2d_vista.sbatch before submitting.
source "$SLURM_SUBMIT_DIR/env.sh"; source "$SLURM_SUBMIT_DIR/guard.sh"; guard job; need_build
case ${CASE:=damage} in damage) S=();; nodamage) S=(sub_app:GlobalParams/Cd_constant=1e-10);; *) echo "ERROR: CASE=$CASE"; exit 2;; esac
D=$RUNS/long2d_${CASE}_$SLURM_JOB_ID; bash "$SLURM_SUBMIT_DIR/lay_out.sh" "$D" || exit 2
source "$SLURM_SUBMIT_DIR/run_case.sh"
rc=0; cd "$D/2d" && run_case test_planarfault_main.i "${S[@]}" || rc=1
rule=any; [ "$CASE" = nodamage ] && rule="alpha<1e-9"
python3 "$SLURM_SUBMIT_DIR/check_csv.py" 2 "$D/2d" slip "$rule" || rc=1
echo "RESULT $([ $rc = 0 ] && echo PASS || echo FAIL)  $CASE  $D/2d"; exit $rc
