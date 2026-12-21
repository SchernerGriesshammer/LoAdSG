//
// Created by to35jepo on 11/16/22.
//

#include "source/sparseEXPDE.h"
#include "source/iterator/depthIterator.h"
//#define testNOW
//#define goolePerf
#include <string>
#include <ctime>
#include <iomanip>
#include <sys/time.h>


double f(IndexDimension I) {


    double x =I.coordinate(0);
    double y =I.coordinate(1);
    return sin(0.5 * atan2(y,x - 0.5)) * sqrt(sqrt((x - 0.5) * (x - 0.5) + y * y));

}




double coefficient_c(IndexDimension I){
    double r=1.0;
    for(int d=0;d<DimensionSparseGrid;d++){
        r*=(1-I.coordinate(d)*I.coordinate(d));
    }
    return r;
}

double f_sin(IndexDimension I){
    double r= 1.0;
    for(int d=0;d<DimensionSparseGrid;d++){
        r*=(sin(M_PI*I.coordinate(d)));
    }
    return r;
}

double lap_f_sin(IndexDimension I){
    return double(DimensionSparseGrid)*M_PI*M_PI* f_sin(I);
}
double var_coeff( const std::array<double, DimensionSparseGrid>& x )
{
    double val = 1.0;
    for(size_t d= 0;d<DimensionSparseGrid; d++ ){
        double t = x.at(d);
        val *= (1.0-(t*t));
    }

    return val;

}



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









int main(int argc, char **argv) {



#ifdef MY_MPI_ON
    int rank = 0;
    MPI_Init(&argc,&argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    create_my_communicator();



#endif
    AdaptiveSparseGrid grid;
    IndexDimension centerPoint;
    grid.AddRecursiveSonsOfPoint(centerPoint,9);

    VectorSparseG v(grid),prew(grid);
    v=1.0;

    struct timeval begin, end;

    gettimeofday(&begin, 0);
    calcPrewByNodal(prew,v);

    gettimeofday(&end, 0);
    long seconds = end.tv_sec - begin.tv_sec;
    long microseconds = end.tv_usec - begin.tv_usec;
    double duration_LS = seconds + microseconds*1e-6;
    mpi_cout("time: " + to_string(duration_LS));
#ifdef MY_MPI_ON
    //MPI_Comm_free(&case_comm);
    MPI_Finalize();
#endif
    return 0;


}