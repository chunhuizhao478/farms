#!/bin/bash
# Login node (needs internet): fetch MOOSE at the pinned commit and build PETSc (took 25 min for MOOSE 6e0969c3 in November).
set -o pipefail
source "$(cd "$(dirname "$0")" && pwd)/env.sh"
cd "$ROOT" || exit 2
mkdir -p "$RUNS/build"
git submodule update --init moose || exit 2
# sync: only needed in a checkout that fetched an older MOOSE, which had WASP at another address
( cd moose && git submodule sync -q petsc libmesh framework/contrib/wasp && git submodule update --init --recursive petsc libmesh framework/contrib/wasp ) || exit 2
source jobs/seas_bench/guard.sh; guard login
[ "$(command -v mpicc)" = /opt/apps/gcc14/openmpi/5.0.11/bin/mpicc ] || { echo "ERROR: wrong mpicc $(command -v mpicc)"; exit 2; }
echo "PETSc $(git -C moose/petsc rev-parse HEAD), $(date)"
# PT-Scotch 7.0.11 from a GitHub mirror: gitlab.inria.fr was down on 2026-12-25. The commit is that of the tag v7.0.11.
SCOTCH=(--download-ptscotch=git://https://github.com/live-clones/scotch.git --download-ptscotch-commit=626b88ce70edabb993bbee463f6c28ae2899af69)
cd moose && MOOSE_JOBS=4 ./scripts/update_and_rebuild_petsc.sh --skip-submodule-update "${SCOTCH[@]}" > "$RUNS/build/petsc.log" 2>&1
rc=$?; tail -5 "$RUNS/build/petsc.log"
[ $rc -eq 0 ] && [ -e petsc/arch-moose/lib/libpetsc.so ] || { echo "ERROR: PETSc build failed (exit $rc), see $RUNS/build/petsc.log"; exit 3; }
missing=$(ldd petsc/arch-moose/lib/libpetsc.so | grep "not found")
[ -z "$missing" ] || { echo "ERROR: $missing"; exit 3; }
echo "PETSc done, $(date)"
