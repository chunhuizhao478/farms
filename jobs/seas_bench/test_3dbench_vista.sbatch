#!/bin/bash
#SBATCH -J farms_3dbench
#SBATCH -p gg
#SBATCH -N 32
#SBATCH --ntasks-per-node=5
#SBATCH -t 02:15:00
#SBATCH -A EAR20006
# First 200 m run of a benchmark case with nonlocal damage: 1f hydrostatic, 2f overpressure, 3f rock by depth.
#    CASE=1f bash submit.sh test_3dbench_vista.sbatch
# The whole static solve (kept: the long run starts from it), then 10 dynamic steps of the deck as it is with one thread per
# rank (dynamic_solve), and the same 10 steps with THREADS threads (threads): time per step, memory, the same answer from both.
# 5 ranks per node: job 1285615 (3.94 M tets, local damage, 96 ranks, 12 per node) used up to 104 GiB per node, 8.7 GiB per
# rank; 7.96 M tets give at most twice that, 87 GiB per node, without the averaging.  Threads: each thread's copy of the two
# averaging objects may hold a node-to-element map of the whole mesh, about 0.4 GB each (estimate); 4 threads add 16 GB per
# node: 103 GiB, under the 118.8 GiB commit limit.
# Time: static 36 min (job 504914, 8.0 M tets, 200 ranks; 1285615 took 6 min for half the tets, so probably less), two set-ups
# of 20 min (twice the 10 min of 1285615), 20 steps of 40 s = 14 min (21 s of 1285615 x 2.02 for the tets x 96/160 for the
# ranks = 25 s, plus 15 s guessed for the averaging); together 90 min, times 1.5.
# No slip check: the forced rupture takes 0.5 s to weaken the fault, 10 steps are 0.05 s.
source "$SLURM_SUBMIT_DIR/env.sh"; source "$SLURM_SUBMIT_DIR/guard.sh"; guard job; need_build
THREADS=${THREADS:-4}
[[ $THREADS =~ ^[234]$ ]] || { echo "ERROR: THREADS=$THREADS is not 2, 3 or 4 (memory, see above)"; exit 2; }
D=$RUNS/bench${CASE}_test_$SLURM_JOB_ID; bash "$SLURM_SUBMIT_DIR/lay_out_bench.sh" "$D" "$CASE" || exit 2
source "$SLURM_SUBMIT_DIR/run_case.sh"
WRAP="bash $SLURM_SUBMIT_DIR/pin.sh"
C=$D/case$CASE
ext=(); for v in x y z; do for e in max min; do ext+=(Postprocessors/${e}_disp_$v/{type=NodalExtremeValue,variable=disp_$v,value_type=$e}); done; done
cd "$C/static_solve" && run_case static_solve_uniform200m.i "${ext[@]}" Outputs/csv=true && grep -aq 'Solve Converged' run.log \
   || { echo "RESULT FAIL static"; exit 1; }
echo "largest and smallest static displacements (m):"; cat static_solve_uniform200m_out.csv
rc=0; cp -r "$C/dynamic_solve" "$C/threads"
A=(Executioner/num_steps=10
   Postprocessors/max_alpha/{type=ElementExtremeValue,variable=alpha_damagedvar_aux}
   Postprocessors/max_B/{type=ElementExtremeValue,variable=B_aux}
   Postprocessors/max_xi_average/{type=ElementExtremeValue,variable=eqstrain_nonlocal_aux}
   Postprocessors/int_xi_average/{type=ElementIntegralVariablePostprocessor,variable=eqstrain_nonlocal_aux})
for r in "dynamic_solve 1" "threads $THREADS"; do
   set -- $r; export OMP_NUM_THREADS=$2
   cd "$C/$1" || { rc=1; continue; }
   run_case dynamic*_uniform200m.i --n-threads="$2" "${A[@]}" || rc=1
   echo "cores of the first ranks:"; cat cores/rank_{0,1,2,3,4}.txt
   tr -d '\0' < run.log > log.txt; grep 'Num Threads' log.txt
   grep -Eq "Num Threads: +$2\$" log.txt || { echo "ERROR: not $2 threads"; rc=1; }
   python3 "$SLURM_SUBMIT_DIR/check_csv.py" 3 "$C/$1" noslip any 0.05 || rc=1
done
python3 "$SLURM_SUBMIT_DIR/same_fault.py" "$C/dynamic_solve" "$C/threads" 1e-9 || rc=1
echo "RESULT $([ $rc = 0 ] && echo PASS || echo FAIL)  $D"; exit $rc
