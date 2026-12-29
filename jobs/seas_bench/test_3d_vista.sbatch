#!/bin/bash
#SBATCH -J farms_test3d
#SBATCH -p gg
#SBATCH -N 8
#SBATCH --ntasks-per-node=12
#SBATCH -t 01:36:00
#SBATCH -A EAR20006
# 3D case1f, 200 m, local damage: the whole static solve, then a few dynamic steps.
#   dynamic_solve  10 steps of the deck as it is
#   diag_on        DIAGNOSTIC, NOT A RESULT: 4 steps with the damage onset lowered to xi_0 = -1.1 (rock is at -1.075)
#   diag_off       the same with cd_hat = 0: damage must stay exactly zero
# No slip check: the forced rupture takes 0.5 s to weaken the fault, 10 steps are 0.05 s.
# 12 ranks per node, estimated: job 504914 peaked at 145 GiB per node with 10 ranks per node and 8.0 M tets, about
# 14.5 GiB per rank; 3.9 M tets give about 7.2 GiB per rank, 86 GiB per node, under the 118.8 GiB commit limit.
# The time limit is a guess: 18 steps at an estimated 94 s are 28 min; the 8.0 M tet static solve took 36 min;
# 64 min times 1.5.
echo "ERROR: case1f_200m_local ran at dc673e1a (job 1285615); its stress and friction classes have changed since: use test_3dbench_vista.sbatch"; exit 2
source "$SLURM_SUBMIT_DIR/env.sh"; source "$SLURM_SUBMIT_DIR/guard.sh"; guard job; need_build
D=$RUNS/test3d_$SLURM_JOB_ID; bash "$SLURM_SUBMIT_DIR/lay_out.sh" "$D" || exit 2
source "$SLURM_SUBMIT_DIR/run_case.sh"
C=$D/3d/case1f_200m_local
ext=(); for v in x y z; do for e in max min; do ext+=(Postprocessors/${e}_disp_$v/{type=NodalExtremeValue,variable=disp_$v,value_type=$e}); done; done
cd "$C/static_solve" && run_case static_solve.i "${ext[@]}" Outputs/csv=true || { echo "RESULT FAIL static"; exit 1; }
echo "largest and smallest static displacements (m):"; cat static_solve_out.csv
rc=0; A=(Postprocessors/max_alpha/{type=ElementExtremeValue,variable=alpha_damagedvar_aux})
for d in diag_on diag_off; do cp -r "$C/dynamic_solve" "$C/$d"; done
cd "$C/dynamic_solve" && run_case dynamic_solve.i "${A[@]}" Executioner/num_steps=10 || rc=1
cd "$C/diag_on"  && run_case dynamic_solve.i "${A[@]}" Executioner/num_steps=4 xi_0=-1.1 || rc=1
cd "$C/diag_off" && run_case dynamic_solve.i "${A[@]}" Executioner/num_steps=4 xi_0=-1.1 cd_hat=0 || rc=1
check() { python3 "$SLURM_SUBMIT_DIR/check_csv.py" 3 "$C/$1" noslip "$2" || rc=1; }
check dynamic_solve any; check diag_on "alpha>0"; check diag_off "alpha=0"
echo "RESULT $([ $rc = 0 ] && echo PASS || echo FAIL)  $D"; exit $rc
