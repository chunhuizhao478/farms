# layout <output of node_mem.sh> [number of ranks]: how many ranks each node gets; sourced by the job.
# Other programs leave memory in use on some nodes of gg (16 to 31 GiB on 11 of 96 nodes in jobs 1287051, 1288346, 1289901).  A rank of
# the 200 m cases may need 18.2 GiB x 160 / ranks (91 GiB for five of 160, test 1286195) and 3 GiB for gdb and a checkpoint.  A node
# allows 118.8 GiB: with 160 (FULL) ranks, 5 fit beside 12.8 GiB of something else, 4 beside 34, 3 beside 55.
# ibrun of Vista takes the ranks per node from SLURM_TASKS_PER_NODE in the order of the node list, the total from MY_NSLOTS and the
# binding from OPENMPI_AFFINITY (its own binding looks at the first node only).  pin.sh sets the cores.
layout() {
   local h w x i n=${2:-$((PER_NODE * SLURM_NNODES))} m=
   while [ "$n" != "$m" ]; do      # fewer ranks have larger parts: count again until the total stays
      m=$n
      w=($(scontrol show hostname "$SLURM_NODELIST" | awk -v k="$PER_NODE" -v n="$m" -v full="${FULL:-160}" '
         NR == FNR {if ($2 == "committed") c[$1] = $3; next}
         {if (!($1 in c)) {print "no-value:" $1; next}
          g = int((118.8 - c[$1]) / (18.2 * full / n + 3)); if (g > k) g = k; print (g < 1 ? "no-room:" $1 : g)}' <(tr -d '\0' < "$1") -))
      [ "${#w[@]}" = "$SLURM_NNODES" ] || { echo "ERROR: ${#w[@]} nodes, not $SLURM_NNODES"; return 2; }
      x=0; for h in "${w[@]}"; do [[ $h =~ ^[0-9]+$ ]] || { echo "ERROR: node without ranks, $h"; return 2; }; x=$((x + h)); done
      [ -n "$2" ] || n=$x
   done
   # a restart needs the number of ranks of its checkpoint: take ranks from the nodes that have the most
   [ "$x" -ge "$n" ] || { echo "ERROR: room for $x ranks, the checkpoint has $n"; return 2; }
   while [ "$x" -gt "$n" ]; do
      i=0; for h in "${!w[@]}"; do [ "${w[h]}" -lt "${w[i]}" ] || i=$h; done
      w[i]=$((w[i] - 1)); x=$((x - 1))
      [ "${w[i]}" -ge 1 ] || { echo "ERROR: more nodes than ranks"; return 2; }
   done
   RANKS=$n; x=$(IFS=,; echo "${w[*]}")
   export RANKS SLURM_TASKS_PER_NODE=$x MY_NSLOTS=$n OPENMPI_AFFINITY="--map-by slot --bind-to none"
   echo "ranks: $n, per node: $x"
}
# placed <file>: every rank writes one line; compares the ranks on every node with the layout.
placed() {
   local want have
   ibrun bash -c 'echo "$(hostname -s) rank $OMPI_COMM_WORLD_RANK of $OMPI_COMM_WORLD_SIZE"' > "$1" 2>&1
   want=$(paste -d' ' <(scontrol show hostname "$SLURM_NODELIST") <(tr , '\n' <<< "$SLURM_TASKS_PER_NODE") | sort)
   have=$(awk -v n="$RANKS" '$2 == "rank" && $5 == n {k[$1]++} END {for (h in k) print h, k[h]}' <(tr -d '\0' < "$1") | sort)
   [ "$want" = "$have" ] || { echo "ERROR: ranks not placed as asked"; diff <(echo "$want") <(echo "$have"); return 2; }
   echo "ranks placed as asked"
}
