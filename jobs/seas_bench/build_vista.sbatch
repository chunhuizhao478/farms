#!/bin/bash
#SBATCH -J farms_build
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A EAR20006
# The time limit is a guess: MOOSE 6e0969c3 took 8 min on one gg node (jobs 1140503 and 1141183: libMesh 4:09, WASP
# 0:13, MOOSE with FARMS branch cdms 3:32), but the parse checks, two of them on 3.9 M tets, have not been timed.
# libMesh, WASP, FARMS, then a parse check of every deck.  fetch_and_petsc.sh runs first on the login node.
source "$SLURM_SUBMIT_DIR/env.sh"; source "$SLURM_SUBMIT_DIR/guard.sh"; guard job
rm -f "$STAMP"
L=$RUNS/build; mkdir -p "$L"; export MOOSE_JOBS=64
fail() { echo "ERROR: $1"; exit 3; }
step() { echo "=== $1  $(date)"; }
cd "$MOOSE_DIR" || exit 2
step libMesh
./scripts/update_and_rebuild_libmesh.sh --skip-submodule-update --disable-netgen > "$L/libmesh.log" 2>&1 \
   || { tail -30 "$L/libmesh.log"; fail libMesh; }
[ -e libmesh/installed/lib/libmesh_opt.so ] || { tail -30 "$L/libmesh.log"; fail "no libmesh_opt.so"; }
step WASP
./scripts/update_and_rebuild_wasp.sh --skip-submodule-update > "$L/wasp.log" 2>&1 || { tail -30 "$L/wasp.log"; fail WASP; }
step FARMS
cd "$ROOT"; make -j 64 > "$L/farms.log" 2>&1 || { tail -40 "$L/farms.log"; fail "FARMS make"; }
missing=$(ldd farms-opt | grep "not found"); [ -z "$missing" ] || fail "$missing"

step "parse checks"
D=$RUNS/check_$SLURM_JOB_ID; bash "$SLURM_SUBMIT_DIR/lay_out.sh" "$D" || exit 3
check() { ibrun "$ROOT/farms-opt" "$@" --check-input > check.log 2>&1 || { tail -40 check.log; fail "check of $*"; }; echo "ok: $*"; }
cd "$D/2d" || fail "no 2D run folder"
check -i test_planarfault_main.i sub_app:GlobalParams/Cd_constant=1e-10
for c in 1f 2f 3f; do
   bash "$SLURM_SUBMIT_DIR/lay_out_bench.sh" "$D/$c" $c || fail "lay out case$c"
   cd "$D/$c/case$c/static_solve" || fail "no static_solve"
   check -i static_solve_uniform200m.i
   cd "$D/$c/case$c/dynamic_solve" || fail "no dynamic_solve"
   check -i dynamic*_uniform200m.i     # does not read the static solution
done
clean_tree      # the build must not have changed a tracked file
sha=$(binary_sha); [ ${#sha} -eq 64 ] || fail "binary checksum: $sha"
echo "$(git -C "$ROOT" rev-parse HEAD) $sha" > "$STAMP"
step "done, checked build recorded in $STAMP"
