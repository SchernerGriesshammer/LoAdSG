export OMP_PLACES=cores
export OMP_PROC_BIND=close
export OMP_SCHEDULE=dynamic
export OMP_NUM_THREADS=1
./run
export OMP_NUM_THREADS=2
./run
export OMP_NUM_THREADS=4
./run
export OMP_NUM_THREADS=8
./run
export OMP_NUM_THREADS=16
./run