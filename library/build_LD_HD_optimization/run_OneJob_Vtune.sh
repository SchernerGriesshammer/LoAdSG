export OMP_NUM_THREADS=8
export OMP_SCHEDULE=dynamic
export OMP_PLACES=sockets
export OMP_PROC_BIND=close
mpirun --bind-to socket -n 5 vtune -collect hotspots -result-dir LS_HD_3 ./run


