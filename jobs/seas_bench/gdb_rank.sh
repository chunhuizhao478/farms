#!/bin/bash
# ibrun bash gdb_rank.sh <program> <arguments>: every rank under gdb; a rank that crashes writes its stack to gdb/rank_<n>.log.
r=${OMPI_COMM_WORLD_RANK:-${PMI_RANK:-$SLURM_PROCID}}; [ -n "$r" ] || { echo "ERROR: no rank number"; exit 2; }
export DEBUGINFOD_URLS=
mkdir -p gdb
g=(gdb -q -batch -x "$(dirname "$0")/gdb_rank.gdb" --args "$@")
if [ "$r" = 0 ]; then "${g[@]}" 2>&1 | tee gdb/rank_0.log; exit "${PIPESTATUS[0]}"; fi
"${g[@]}" > "gdb/rank_$r.log" 2>&1
