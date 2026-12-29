#!/bin/bash
# ibrun bash node_mem.sh: the first rank of every node prints "<node> committed <GiB>", the memory already in use before our program.
[ -n "$OMPI_COMM_WORLD_LOCAL_RANK" ] || { echo "ERROR: no rank number"; exit 2; }
[ "$OMPI_COMM_WORLD_LOCAL_RANK" != 0 ] || awk -v h="$(hostname -s)" '/^Committed_AS/ {printf "%s committed %.1f\n", h, $2 / 1048576}' /proc/meminfo
