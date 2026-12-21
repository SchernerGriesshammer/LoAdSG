//
// Created by to35jepo on 11/16/22.
//

#include "source/sparseEXPDE.h"

//#define testNOW
//#define goolePerf
#include <string>
#include <ctime>
#include <iomanip>
#include <sys/time.h>



void mpi_cout(string s){
    int rank = 0;
#ifdef MY_MPI_ON
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        if(rank ==0){
        cout << s << endl;
    }
#else
        cout << s << endl;
#endif


}

double var_coeff( double* x)
{

    double val = 1.0;
    double sum=1.0;
    for(size_t d= 0;d<DimensionSparseGrid; d++ ){
        double t = x[d];
        //val *=(1.0-t*t);
        sum+=t*t;
    }

    return val/sum;

}








int main(int argc, char **argv) {

    int rank = 0;
#ifdef MY_MPI_ON
    MPI_Init(&argc,&argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    //create_my_communicator();
#endif

    mpi_cout(to_string(DimensionSparseGrid));





        for (int level = 3; level < 10; level++) {


            AdaptiveSparseGrid grid, grid_old;
            IndexDimension left, right, center;
            for (int k = 0; k < level; k++) {
                for (int d = 0; d < DimensionSparseGrid; d++) {
                    left = left.leftSon(d);
                    right = right.rightSon(d);
                }
            }

/*        grid.AddPoint(left);
        grid.AddPoint(right);
     */

            grid.AddRecursiveSonsOfPoint(center, level);
            grid_old.AddPoint(left);
            grid_old.AddPoint(right);


            struct timeval begin_time, end_time;
            double seconds, microseconds, duration;


            gettimeofday(&begin_time, 0);
            grid.completeDirichletGrid_NEU();

            gettimeofday(&end_time, 0);
            seconds = end_time.tv_sec - begin_time.tv_sec;
            microseconds = end_time.tv_usec - begin_time.tv_usec;
            duration = seconds + microseconds * 1e-6;
            if (omp_get_thread_num() == 0) mpi_cout("grid generation " + to_string(duration));
            if (omp_get_thread_num() == 0) mpi_cout(to_string(grid.getDOFS() + grid.getHangingNodes()));

            /* gettimeofday(&begin_time, 0);
             grid_old.completeDirichletGrid();
             gettimeofday(&end_time, 0);
             seconds = end_time.tv_sec - begin_time.tv_sec;
             microseconds = end_time.tv_usec - begin_time.tv_usec;
             duration = seconds + microseconds * 1e-6;
             mpi_cout("grid generation old" + to_string(duration));
             cout << grid_old.getDOFS()+grid_old.getHangingNodes() << endl;

             if(grid.getDOFS()+grid.getHangingNodes() != grid_old.getDOFS()+grid_old.getHangingNodes()){
                 cout << "error " << endl;
                 break;
             }*/
        }



#ifdef MY_MPI_ON
    MPI_Finalize();
#endif

    return 0;


}