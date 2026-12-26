#!/bin/bash
#SBATCH -J farms_test2d
#SBATCH -p gg
#SBATCH -N 2
#SBATCH --ntasks-per-node=72
#SBATCH -t 00:32:00
#SBATCH -A EAR20006
# 2D damage-paper case, 40 steps (20 ms) each: time per step, memory, fault CSV files.
#   damage    the deck as it is; the fault slips, but no rock is past the damage onset yet (xi is about -0.95 < -0.8)
#   diag_on   DIAGNOSTIC, NOT A RESULT: onset lowered to xi_0 = -1.0, so all rock must damage at once
#             (only in the damage app, test_planarfault_sub.i; the main app keeps -0.8)
#   diag_off  the same with Cd_constant = 1e-10: damage must stay zero
# The time limit is a guess: 3 x 40 steps at the 10.5 s per step measured on Expanse are 21 min; times 1.5.
source "$SLURM_SUBMIT_DIR/env.sh"; source "$SLURM_SUBMIT_DIR/guard.sh"; guard job; need_build
D=$RUNS/test2d_$SLURM_JOB_ID; bash "$SLURM_SUBMIT_DIR/lay_out.sh" "$D" || exit 2
source "$SLURM_SUBMIT_DIR/run_case.sh"
S=(Executioner/num_steps=40 Outputs/console/{type=Console,time_step_interval=1}
   Postprocessors/max_alpha/{type=ElementExtremeValue,variable=alpha_in})
rc=0
one() { local d=$D/$1; shift; mkdir "$d" && cp "$D"/2d/*.i "$d/" && ln -s "$D/2d/mesh" "$d/mesh" && cd "$d" && run_case test_planarfault_main.i "${S[@]}" "$@" || rc=1; }
one damage
one diag_on  sub_app:GlobalParams/xi_0=-1.0
one diag_off sub_app:GlobalParams/xi_0=-1.0 sub_app:GlobalParams/Cd_constant=1e-10
check() { python3 "$SLURM_SUBMIT_DIR/check_csv.py" 2 "$D/$1" slip "$2" || rc=1; }
check damage any; check diag_on "alpha>1e-3"; check diag_off "alpha<1e-12"
echo "RESULT $([ $rc = 0 ] && echo PASS || echo FAIL)  $D"; exit $rc
