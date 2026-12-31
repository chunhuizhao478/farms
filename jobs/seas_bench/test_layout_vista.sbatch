#!/bin/bash
#SBATCH -J farms_layout
#SBATCH -p gg
#SBATCH -N 3
#SBATCH --ntasks-per-node=5
#SBATCH -t 00:10:00
#SBATCH -A EAR20006
# Places ranks unevenly on three nodes with made-up memory in use (layout.sh), no FARMS run:  bash submit.sh test_layout_vista.sbatch
source "$SLURM_SUBMIT_DIR/env.sh"; source "$SLURM_SUBMIT_DIR/guard.sh"; guard job
source "$SLURM_SUBMIT_DIR/layout.sh"
D=$RUNS/layout_$SLURM_JOB_ID; mkdir "$D" && cd "$D" || exit 2
PER_NODE=5; rc=0
ibrun bash "$SLURM_SUBMIT_DIR/node_mem.sh" > node_mem.txt 2>&1; grep -a ' committed ' node_mem.txt
one() {      # <name> <memory on node 1> <2> <3> <expected layout> [number of ranks]
   mkdir "$1"; paste -d' ' <(scontrol show hostname "$SLURM_NODELIST") <(printf 'committed %s\n' "$2" "$3" "$4") > "$1/mem.txt"
   ( FULL=${6:-15}; layout "$1/mem.txt" $6 && [ "$SLURM_TASKS_PER_NODE" = "$5" ] && placed "$1/placed.txt" || { echo "FAIL $1: layout"; exit 1; }
     cd "$1"; ibrun bash "$SLURM_SUBMIT_DIR/pin.sh" true > pin.log 2>&1 || { echo "FAIL $1: pin.sh"; tail -5 pin.log; exit 1; }
     # no core is given twice on a node, every rank has 144 / (ranks on its node) cores
     cat cores/rank_*.txt | awk -v n="$RANKS" '{h = $1; split($NF, a, "-"); r[h]++; w[h, r[h]] = a[2] - a[1] + 1; k++
          for (i = a[1]; i <= a[2]; i++) if (u[h, i]++) bad = 1}
        END {for (h in r) for (i = 1; i <= r[h]; i++) if (w[h, i] != int(144 / r[h])) bad = 1; exit (bad || k != n)}' \
        || { echo "FAIL $1: cores"; exit 1; }
     echo "PASS $1" ) || rc=1
}
one as_a_new_run 1.0 1.0 1.0 5,5,5
one first_small 31.2 1.0 9.1 4,5,5 14
one first_full 1.0 40 1.0 5,3,5 13
one fewer 1.0 1.0 1.0 4,4,4 12
echo "RESULT $([ $rc = 0 ] && echo PASS || echo FAIL)  $D"; exit $rc
