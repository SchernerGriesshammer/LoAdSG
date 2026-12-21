export OMP_NUM_THREADS=4
export OMP_SCHEDULE=dynamic
export OMP_PLACES=sockets
export OMP_PROC_BIND=close
mpirun  --bind-to socket  -np 9 vtune -collect hotspots -result-dir m00_6d_8x4_5 ./run 

