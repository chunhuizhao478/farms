#!/bin/bash
# Login node (needs internet): fetch MOOSE at the pinned commit and build PETSc (25 min for the last tree).
set -o pipefail
source "$(cd "$(dirname "$0")" && pwd)/env.sh"
cd "$ROOT" || exit 2
mkdir -p "$RUNS/build"
git submodule update --init moose || exit 2
( cd moose && git submodule update --init --recursive petsc libmesh framework/contrib/wasp ) || exit 2
source jobs/seas_bench/guard.sh; guard login
[ "$(command -v mpicc)" = /opt/apps/gcc14/openmpi/5.0.11/bin/mpicc ] || { echo "ERROR: wrong mpicc $(command -v mpicc)"; exit 2; }
echo "PETSc $(git -C moose/petsc rev-parse HEAD), $(date)"
cd moose && MOOSE_JOBS=4 ./scripts/update_and_rebuild_petsc.sh --skip-submodule-update > "$RUNS/build/petsc.log" 2>&1
rc=$?; tail -5 "$RUNS/build/petsc.log"
[ $rc -eq 0 ] && [ -e petsc/arch-moose/lib/libpetsc.so ] || { echo "ERROR: PETSc build failed (exit $rc), see $RUNS/build/petsc.log"; exit 3; }
missing=$(ldd petsc/arch-moose/lib/libpetsc.so | grep "not found")
[ -z "$missing" ] || { echo "ERROR: $missing"; exit 3; }
echo "PETSc done, $(date)"
