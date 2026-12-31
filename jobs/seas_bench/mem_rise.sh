#!/bin/bash
# bash mem_rise.sh <run folder>: committed memory of every node of a running full run (login node, reads cores/mem_<node>.txt, one line
# a minute): largest value of the last 16 minutes (20 steps) and of the 16 minutes that ended 16 minutes earlier (as steps 60 to 80
# against 20 to 40).  STOP: above 115 GiB and more than 1 GiB higher than then.
f=("$1"/case*/dynamic_solve/cores/mem_*.txt); [ -s "${f[0]}" ] || { echo "ERROR: no memory files in $1"; exit 2; }
for x in "${f[@]}"; do
   awk -v h="$(basename "$x" .txt)" '{m[NR] = $2} END {
      if (NR < 48) {print h, "only", NR, "minutes"; exit}
      for (i = NR - 15; i <= NR; i++) if (m[i] > b) b = m[i]
      for (i = NR - 47; i <= NR - 32; i++) if (m[i] > a) a = m[i]
      printf "%s %.1f before %.1f%s\n", h, b, a, (b > 115 && b - a > 1 ? " STOP" : "")}' "$x"
done | sort -k2 -gr
