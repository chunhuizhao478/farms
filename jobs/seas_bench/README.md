# Reference runs for the SEAS-MFEM damage-breakage port (TACC Vista)

Two cases, one FARMS build:

- 2D: `examples/damage_paper_zhaoetal2024`, with the flow law corrected (`1/3` was integer 0) and fault output every 5 ms.
  It does not reproduce the published fields, so `verify_fingerprint.py` does not apply: the flow law differs, and the start
  patch in the source is |x| <= 400 m here and 100 m at 99b41e9c, the commit of the published run.
- 3D: `development/paper_draft_depth_dependent/case1f_200m_local`, which is `case1f` with 200 m elements, dt 5 ms and local
  damage. The static solve runs first and the dynamic run reads its output.

Without damage: `sub_app:GlobalParams/Cd_constant=1e-10` (2D), `cd_hat=0` (3D), given on the command line.

Order, from this folder on the login node, in the checkout `$SCRATCH/farms-seas-bench`:

1. `bash fetch_and_petsc.sh` fetches MOOSE at the pinned commit and builds PETSc
   (took 25 min for MOOSE 6e0969c3 in November).
   FARMS does not compile against the MOOSE of July 2024 that this branch pinned, so the pin is now 6e0969c3 (October 2026).
2. `bash submit.sh build_vista.sbatch` builds libMesh, WASP and FARMS and parses the decks.
3. `bash submit.sh test_2d_vista.sbatch` and `bash submit.sh test_3d_vista.sbatch`, after the build passed.
4. `bash submit.sh long_2d_vista.sbatch`, with and without `CASE=nodamage`: the full 2D runs, after the 2D test passed and
   the runs are approved with its time per step.
5. `bash submit.sh restart_2d_vista.sbatch`: the run with damage, 1272583, crashed at step 2801 of 6000 (segmentation fault,
   no message). This job continues it from its checkpoint at step 2777, every rank under gdb: a second crash prints the stack,
   no crash gives the rest of the run to 3 s. It writes the fault line every step (file n is step 2777 + n) and the fields
   every 0.1 s. `--recover` stops with "missing a neighbor", because a checkpoint does not keep the link between the two fault
   sides; a restart (`Problem/restart_file_base`) builds the mesh again.
   One thing is not the same as without a stop. The damage solve of step n normally gets xi, I2, mu, lambda and gamma of step
   n - 4 (the transfer runs before the copy, which reads a buffer that MOOSE has already rotated); in the first step after a
   restart it gets those of step n - 1. All other saved fields that were compared came back exactly. Coarse mesh, 10 steps: alpha
   shifted once by 1e-4 (restart while it grows), B by 0.004 (B then grew to 0.31), the fault values by less than 1e-3 relative;
   without damage the restarted run was identical. On the real mesh the shift is not known: compare the fields at 1.4 s, which
   both runs write. Steps after 2800 have nothing to compare with.

`submit.sh` refuses a checkout with uncommitted changes or a commit that is not on GitHub, and prints the job id.
All output goes to `$SCRATCH/farms-seas-bench-runs`; each log starts with the commit.
The 3D mesh was made with gmsh 4.13.1 (3,941,343 tets) and is committed compressed; `lay_out.sh` checks its sha256.
