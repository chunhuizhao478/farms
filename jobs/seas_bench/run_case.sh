# run_case <deck> [overrides]: one FARMS run in the current folder, with peak memory per rank and timings.
# WRAP: a command that starts the program, empty for a plain run.
run_case() {
   local t=$SECONDS rc
   echo "=== $PWD: $*  ($SLURM_NNODES nodes, ${RANKS:-$SLURM_NTASKS} ranks, $(date))"
   ibrun $WRAP "$ROOT/farms-opt" -i "$@" Outputs/perf_graph=true \
      Postprocessors/peak_mem/type=MemoryUsage Postprocessors/peak_mem/mem_type=physical_memory \
      Postprocessors/peak_mem/value_type=max_process Postprocessors/peak_mem/report_peak_value=true \
      Postprocessors/peak_mem/mem_units=gigabytes > run.log 2>&1
   rc=$?
   grep -a -E 'Num (Elements|Nodes|DOFs|Processors)|^ *(Elems|Nodes|Num DOFs|Num Processors):' run.log
   grep -a -i -E 'unused parameter|\*\*\* ERROR|out of memory|nan' run.log
   tail -45 run.log
   echo "=== exit $rc after $((SECONDS - t)) s"
   return $rc
}
