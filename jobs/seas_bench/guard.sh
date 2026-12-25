# Version-control guard (rule 4 of the SEAS-MFEM CLAUDE.md), sourced after env.sh.
# guard login: on the login node.  guard job: in a job, also checks that HEAD is the commit submit.sh checked.
guard() {
   cd "$ROOT" || exit 2
   # one more try: two jobs that fetch at the same moment lock each other out
   git fetch -q origin || { sleep $((RANDOM % 20 + 5)); git fetch -q origin; } || { echo "ERROR: git fetch failed"; exit 2; }
   clean_tree
   [ -n "$(git branch -r --contains HEAD)" ] \
      || { echo "ERROR: HEAD $(git rev-parse --short HEAD) is not on GitHub"; exit 2; }
   if [ "$1" != login ]; then
      [ "$(git rev-parse HEAD)" = "$BENCH_COMMIT" ] \
         || { echo "ERROR: HEAD is not the submitted commit '$BENCH_COMMIT' (use submit.sh)"; exit 2; }
   fi
   echo "commit $(git rev-parse HEAD)   moose $MOOSE_PIN"
}
# No changed tracked file, here or in the submodules, no new source file, and MOOSE at its pinned commit.
clean_tree() {
   local new
   [ -z "$(git -C "$ROOT" status --porcelain --untracked-files=no)" ] \
      || { echo "ERROR: uncommitted changes in $ROOT"; git -C "$ROOT" status --short --untracked-files=no
           git -C "$MOOSE_DIR" status --short --untracked-files=no; exit 2; }
   new=$(git -C "$ROOT" ls-files --others --exclude-standard -- src include jobs)
   [ -z "$new" ] || { echo "ERROR: untracked sources:"; echo "$new"; exit 2; }
   [ "$(git -C "$MOOSE_DIR" rev-parse HEAD)" = "$MOOSE_PIN" ] || { echo "ERROR: moose is not at $MOOSE_PIN"; exit 2; }
}
# A run job starts only from the binary that build_vista.sbatch checked at this commit.
need_build() {
   [ -f "$STAMP" ] || { echo "ERROR: no checked build ($STAMP)"; exit 2; }
   local c s; read -r c s < "$STAMP"
   [ "$c" = "$(git -C "$ROOT" rev-parse HEAD)" ] || { echo "ERROR: build is of $c, not HEAD"; exit 2; }
   [ "$s" = "$(binary_sha)" ] || { echo "ERROR: farms-opt or a library changed since the build job"; exit 2; }
}
# farms-opt and every library it loads from this checkout (FARMS, MOOSE, libMesh, PETSc, WASP).
binary_sha() {
   local libs; libs=$(ldd "$ROOT/farms-opt" | awk -v r="$ROOT/" 'index($3, r) == 1 {print $3}' | sort -u)
   [ -n "$libs" ] || { echo "no-libraries-found"; return; }
   cat "$ROOT/farms-opt" $libs | sha256sum | cut -d' ' -f1
}
