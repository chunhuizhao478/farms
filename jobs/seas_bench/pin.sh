#!/bin/bash
# ibrun bash pin.sh <program> <arguments>: gives every rank its own equal share of the 144 cores of a gg node, so that threads have
# cores whatever ibrun sets, and writes the cores to cores/rank_<n>.txt.  The first rank of a node also writes the committed memory of
# the node (GiB) every minute to cores/mem_<node>.txt while the program runs.
l=$OMPI_COMM_WORLD_LOCAL_RANK; n=$OMPI_COMM_WORLD_LOCAL_SIZE; r=$OMPI_COMM_WORLD_RANK
[ -n "$l" ] && [ -n "$n" ] && [ -n "$r" ] || { echo "ERROR: no rank number"; exit 2; }
k=$((${CORES:-144} / n)); mkdir -p cores
taskset -cp $((l * k))-$((l * k + k - 1)) $$ > /dev/null || { echo "ERROR: cannot set the cores of rank $r"; exit 2; }
echo "$(hostname) $(taskset -cp $$)" > "cores/rank_$r.txt"
if [ "$l" = 0 ]; then
   ( while kill -0 $$; do awk -v t="$(date +%T)" '/Committed_AS/ {printf "%s %.1f\n", t, $2 / 1048576}' /proc/meminfo >> "cores/mem_$(hostname).txt"
        sleep "${MEM_EVERY:-60}"; done ) > /dev/null 2>&1 < /dev/null &
fi
exec "$@"
