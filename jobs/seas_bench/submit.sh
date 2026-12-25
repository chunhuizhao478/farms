#!/bin/bash
# Login node: bash submit.sh <job>.sbatch [sbatch options].  Checks the checkout, then submits one job.
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/env.sh"; source "$HERE/guard.sh"
job=$1; shift
[ -f "$HERE/$job" ] || { echo "ERROR: no $HERE/$job"; exit 2; }
guard login
mkdir -p "$RUNS/logs"
cd "$HERE" || exit 2
out=$(sbatch --parsable -o "$RUNS/logs/%x-%j.out" -e "$RUNS/logs/%x-%j.err" \
      --export=ALL,BENCH_COMMIT="$(git rev-parse HEAD)" "$@" "$job") || { echo "$out"; exit 3; }
id=$(tail -1 <<< "$out"); id=${id%%;*}
[[ $id =~ ^[0-9]+$ ]] || { echo "ERROR: no job id in: $out"; exit 3; }
echo "$id"
