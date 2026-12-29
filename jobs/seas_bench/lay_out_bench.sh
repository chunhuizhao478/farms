#!/bin/bash
# bash lay_out_bench.sh <run folder> <1f|2f|3f>: copy the two committed decks of a benchmark case into a run folder.
# The mesh is the author's original file, put into $RUNS/mesh by hand (it is too large for git); its sha256 is checked here.
source "$(cd "$(dirname "$0")" && pwd)/env.sh"
D=$1; [ -n "$D" ] && [ ! -e "$D" ] || { echo "ERROR: run folder '$D' missing or already there"; exit 2; }
B=tpv26_100m_nonlocal_occ_40kmfault_uniform200m
case $2 in
   1f|2f) M=${B}_tensileside.msh; SHA=bf9106afdf67166f08c8c9b7fd8247c9d430a25c559aab73ffad67692334a912 ;;
   3f)    M=$B.msh;               SHA=0e140a175db81bd7ad1f3843927d586605568dd1bf09ce71478d80d33ff94307 ;;
   *)     echo "ERROR: case '$2' is not 1f, 2f or 3f"; exit 2 ;;
esac
echo "$SHA  $RUNS/mesh/$M" | sha256sum -c - || { echo "ERROR: missing or wrong mesh $RUNS/mesh/$M"; exit 2; }
Q=$ROOT/development/paper_draft_depth_dependent/case$2
mkdir -p "$D/case$2/static_solve" "$D/case$2/dynamic_solve" && ln -s "$RUNS/mesh" "$D/mesh" || exit 2
cp "$Q"/static_solve/static_solve_uniform200m.i "$D/case$2/static_solve/" || exit 2
cp "$Q"/dynamic_solve/dynamic_solve_eps1em?_uniform200m.i "$D/case$2/dynamic_solve/" || exit 2
echo "case$2, farms commit $(git -C "$ROOT" rev-parse HEAD), mesh $M sha256 $SHA" | tee "$D/RUN_INFO"
