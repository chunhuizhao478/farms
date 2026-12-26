# Reference runs for the SEAS-MFEM damage-breakage port (TACC Vista)

Two cases, one FARMS build:

- 2D: `examples/damage_paper_zhaoetal2024`, with the flow law corrected (`1/3` was integer 0) and fault output every 10 ms.
  After breakage starts (about 1.3 s) it no longer reproduces the published fields, so `verify_fingerprint.py` does not apply there.
- 3D: `development/paper_draft_depth_dependent/case1f_200m_local`, which is `case1f` with 200 m elements, dt 5 ms and local
  damage. The static solve runs first and the dynamic run reads its output.

Without damage: `sub_app:GlobalParams/Cd_constant=1e-10` (2D), `cd_hat=0` (3D), given on the command line.

Order, from this folder on the login node, in the checkout `$SCRATCH/farms-seas-bench`:

1. `bash fetch_and_petsc.sh` fetches MOOSE at the pinned commit and builds PETSc
   (took 25 min for MOOSE 6e0969c3 in November).
   FARMS does not compile against the MOOSE of July 2024 that this branch pinned, so the pin is now 6e0969c3 (October 2026).
2. `bash submit.sh build_vista.sbatch` builds libMesh, WASP and FARMS and parses the decks.
3. `bash submit.sh test_2d_vista.sbatch` and `bash submit.sh test_3d_vista.sbatch`, after the build passed.

`submit.sh` refuses a checkout with uncommitted changes or a commit that is not on GitHub, and prints the job id.
All output goes to `$SCRATCH/farms-seas-bench-runs`; each log starts with the commit.
The 3D mesh was made with gmsh 4.13.1 (3,941,343 tets) and is committed compressed; `lay_out.sh` checks its sha256.
