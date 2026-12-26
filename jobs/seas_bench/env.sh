# Environment of the SEAS benchmark reruns on TACC Vista (Grace CPU nodes, gg).  Source it, do not run it.
module purge > /dev/null 2>&1
module load gcc/14.2.0 > /dev/null 2>&1
module load openmpi/5.0.11 > /dev/null 2>&1
module load cmake/4.1.1 > /dev/null 2>&1
export PATH=$HOME/.local/bin:$PATH          # python3 3.12 of the earlier Vista builds
export CC=mpicc CXX=mpicxx FC=mpif90 F90=mpif90 F77=mpif77
export METHOD=opt METHODS=opt
export OMP_NUM_THREADS=1
export OMPI_MCA_smsc=^knem
ROOT=$SCRATCH/farms-seas-bench              # this checkout
RUNS=$SCRATCH/farms-seas-bench-runs         # all output
export MOOSE_DIR=$ROOT/moose                # the submodule, at the commit FARMS pins
MOOSE_PIN=6e0969c339df46d6815fbb7cf36f0c26e8a46808
STAMP=$RUNS/VERIFIED_BUILD                  # written by build_vista.sbatch as its last step
