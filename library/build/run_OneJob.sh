export OMP_NUM_THREADS=8
export OMP_SCHEDULE=dynamic
export OMP_PLACES=sockets
export OMP_PROC_BIND=close
mpirun  --bind-to socket  -np 15 ./run 12

