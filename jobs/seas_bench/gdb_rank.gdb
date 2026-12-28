# Read by gdb_rank.sh: run the program; if a signal stopped it, print the stack and stop with code 139.
set pagination off
handle SIGUSR1 SIGUSR2 SIGPIPE SIGALRM SIGTERM nostop noprint pass
run
if $_isvoid($_exitcode)
  echo === stack\n
  bt
  info registers
  x/6i $pc
  kill
  quit 139
end
quit $_exitcode
