# Reference runs for the SEAS-MFEM damage-breakage port (TACC Vista)

2D and 3D cases, one FARMS build:

- 2D: `examples/damage_paper_zhaoetal2024`, with the flow law corrected (`1/3` was integer 0) and fault output every 5 ms.
  It does not reproduce the published fields, so `verify_fingerprint.py` does not apply: the flow law differs, and the start
  patch in the source is |x| <= 400 m here and 100 m at 99b41e9c, the commit of the published run.
- 3D: `development/paper_draft_depth_dependent/case1f`, `case2f`, `case3f` (hydrostatic, overpressure, rock by depth), each
  `static_solve/static_solve_uniform200m.i`, then `dynamic_solve/dynamic_solve_eps1em9_uniform200m.i` (case3f: `eps1em8`).
  Decks and 3D classes come from branch `benchmark`, 39343c35.  Every number is the one of the original
  decks, also where the paper draft differs (Chunhui Zhao, 2026-12-28: "we take deck and correct draft").  Changes to the decks:
  - `add_interface_on_two_sides = true`: without a surface on both sides this MOOSE loses the link across the fault, and the first
    3D test (1271902) and 2D test (1271901) stopped at step 1.  `case1f_200m_local` has the line since 9e127db3.
  - Parameters that nothing reads are removed (MOOSE stops on them); case1f writes the same CSV and snapshots as case2f.
  - The averages also run at INITIAL.  `ElkNonlocalEqstrainUpdated` does not read them before the first step: a new run keeps its
    start value, a restarted run the value of the checkpoint.  Before, a restarted run used the start value of the averaged xi for
    two steps.  Commit 3bf8e0e8 did read them, while another thread filled them: job 1287051 crashed.
- All other 3D decks of this branch (`development/paper_draft_depth_dependent` except the six `*_uniform200m.i`,
  `examples/benchmark_cdbm_v*`, `examples/benchmark_tpv26`, `archive`) are
  not valid with the classes of this commit; run them at dc673e1a or on `main`.  `case1f_200m_local` ran at dc673e1a (1285615).
  What changed: `InitialStressStrainTPV26` and `...VaryingDensity` give effective stress (Pf added), the latter with a reference density
  2900 for overpressure; `SlipWeakeningFrictionczm3dCDBM` no longer subtracts Pf; `...SlipWeakeningNonlocal` sets the initial damage and
  breakage at step 1; four new parameters are off by default.  The 2D decks use none of these classes.

Without damage: `sub_app:GlobalParams/Cd_constant=1e-10` (2D), `cd_hat=0` (3D), given on the command line.

Order, from this folder on the login node, in the checkout `$SCRATCH/farms-seas-bench`:

1. `bash fetch_and_petsc.sh` fetches MOOSE at the pinned commit and builds PETSc
   (took 25 min for MOOSE 6e0969c3 in November).
   FARMS does not compile against the MOOSE of July 2024 that this branch pinned, so the pin is now 6e0969c3 (October 2026).
2. `bash submit.sh build_vista.sbatch` builds libMesh, WASP and FARMS and parses the decks.
3. `bash submit.sh test_2d_vista.sbatch` and `CASE=1f bash submit.sh test_3dbench_vista.sbatch` (1f, 2f or 3f), after the
   build passed. The 3D test runs the whole static solve and 10 dynamic steps twice, with one and with four threads per rank.
   `CASE=1f END=12 bash submit.sh full_3dbench_vista.sbatch` is the full 3D run, `FROM=<run folder>` goes on from its newest
   checkpoint; after the test passed and the run is approved.
   Nodes of gg on which other programs left memory in use get fewer ranks (`layout.sh`); `bash submit.sh test_layout_vista.sbatch`
   (3 nodes, a few minutes, no build needed) checks that the ranks land as asked. A restart needs room for as many ranks as its
   checkpoint has.
   `bash mem_rise.sh <run folder>` on the login node says if the memory of a running job is high and still rising.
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
The meshes of case1f/2f (7,961,611 tets) and case3f (6,647,416 tets) are the author's original files, too large for git: they are
copied into `$SCRATCH/farms-seas-bench-runs/mesh` by hand and `lay_out_bench.sh` checks their sha256.
The mesh of `case1f_200m_local` was made with gmsh 4.13.1 (3,941,343 tets) and is committed compressed.
