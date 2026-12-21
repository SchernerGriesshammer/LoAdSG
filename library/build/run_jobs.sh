export OMP_NUM_THREADS=18
export OMP_SCHEDULE=dynamic
export OMP_PLACES=sockets
export OMP_PROC_BIND=close
./run
