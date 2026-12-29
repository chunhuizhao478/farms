#!/bin/bash
# ibrun bash pin.sh <program> <arguments>: gives every rank its own equal share of the 144 cores of a gg node, so that threads have
# cores whatever ibrun sets, and writes the cores to cores/rank_<n>.txt.
l=$OMPI_COMM_WORLD_LOCAL_RANK; n=$OMPI_COMM_WORLD_LOCAL_SIZE; r=$OMPI_COMM_WORLD_RANK
[ -n "$l" ] && [ -n "$n" ] && [ -n "$r" ] || { echo "ERROR: no rank number"; exit 2; }
k=$((${CORES:-144} / n)); mkdir -p cores
taskset -cp $((l * k))-$((l * k + k - 1)) $$ > /dev/null || { echo "ERROR: cannot set the cores of rank $r"; exit 2; }
echo "$(hostname) $(taskset -cp $$)" > "cores/rank_$r.txt"
exec "$@"
