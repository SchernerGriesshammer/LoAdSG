export OMP_NUM_THREADS=4
export OMP_SCHEDULE=dynamic
export OMP_PLACES=sockets
export OMP_PROC_BIND=close
./run

