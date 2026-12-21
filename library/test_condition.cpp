//
// Created by to35jepo on 11/16/22.
//

#include "source/sparseEXPDE.h"
#include "source/applications/H1_Norm.h"
#include "source/functions/functions.h"


//#define testNOW
//#define goolePerf
#include <string>
#include <ctime>
#include <sys/time.h>
#include <iomanip>

void mpi_cout(string s){
    int rank = 0;
#ifdef MY_MPI_ON
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        if(rank ==0){
        cout << s << endl;
    }
#else
    cout << s  << endl;
#endif


}


/
int main(int argc, char **argv) {


    AdaptiveSparseGrid grid;
    IndexDimension centerPoint;
    
    
    for(int level=1;l++;l<5){
        grid.AddRecursiveSonsOfPoint(centerPoint,1);




        double condition1 = condition(100,grid,mgrid,true);
     
    }



    return 0;


}