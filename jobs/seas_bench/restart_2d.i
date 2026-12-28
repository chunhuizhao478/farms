# Used by restart_2d_vista.sbatch, read after test_planarfault_main.i:  farms-opt -i test_planarfault_main.i restart_2d.i Problem/restart_file_base=<checkpoint>
# Continues the full 2D run from a checkpoint.  The step count starts again at 0, so the fields are written at set times,
# and the fault line is written every step.
[Outputs]
  exodus = false
  [fields]
    type = Exodus
    file_base = test_planarfault_main_out
    sync_only = true
    sync_times = '1.4 1.5 1.6 1.7 1.8 1.9 2.0 2.1 2.2 2.3 2.4 2.5 2.6 2.7 2.8 2.9 3.0'
  []
  [csv]
    time_step_interval = 1
  []
[]
[Materials]
  [stress_medium]
    outputs = fields
  []
[]
