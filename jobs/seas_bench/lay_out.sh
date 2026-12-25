#!/bin/bash
# bash lay_out.sh <run folder>: copy the committed decks into a run folder, with the meshes they load.
source "$(cd "$(dirname "$0")" && pwd)/env.sh"
D=$1; [ -n "$D" ] && [ ! -e "$D" ] || { echo "ERROR: run folder '$D' missing or already there"; exit 2; }
P=$ROOT/examples/damage_paper_zhaoetal2024; Q=$ROOT/development/paper_draft_depth_dependent
mkdir -p "$D/2d" "$D/3d" "$RUNS/mesh"
cp "$P/test_planarfault_main.i" "$P/test_planarfault_sub.i" "$D/2d/" && ln -s "$P/mesh" "$D/2d/mesh" || exit 2
M=$RUNS/mesh/tpv26_200m_localrefine.msh
SHA=311d4523f3d1abf9ae9a81b0f5c234b19cdcae387d9def77587683ab319f5834
if [ ! -f "$M" ]; then
   T=$M.$$; xz -dc "$Q/mesh/tpv26_200m_localrefine.msh.xz" > "$T" && mv "$T" "$M" || { rm -f "$T"; echo "ERROR: cannot unpack the 3D mesh"; exit 2; }
fi
echo "$SHA  $M" | sha256sum -c - || { echo "ERROR: wrong mesh $M, remove it"; exit 2; }
cp -r "$Q/case1f_200m_local" "$D/3d/" && ln -s "$RUNS/mesh" "$D/3d/mesh" || exit 2
