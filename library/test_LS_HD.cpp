//
// Created by to35jepo on 11/16/22.
//

#include "source/sparseEXPDE.h"

//#define testNOW
//#define goolePerf
#include <string>
#include <ctime>
#include <sys/time.h>


double func(IndexDimension I) {

    double val = 1.0;
    for(int d=0; d<DimensionSparseGrid; d++){
        val*=sin(M_PI*I.coordinate(d));
    }

    return val;

}


double laplace_f(IndexDimension I) {

    double dim = double(DimensionSparseGrid);
    return dim*M_PI*M_PI*func(I);

}

double var_coeff( const std::array<double, DimensionSparseGrid>& x )
{
    double val = 1.0;
    for(size_t d= 0;d<DimensionSparseGrid; d++ ){
        double t = x.at(d);
        val *=(1-(t*t));
    }

    return val;

}

double var_coeff( double* x)
{

    double val = 1.0;
    for(size_t d= 0;d<DimensionSparseGrid; d++ ){
        double t = x[d];
        val *=(1.0-t*t);
    }

    return val;

}

double var_coeff_Index( IndexDimension I )
{
    std::array<double, DimensionSparseGrid> x;

    for(size_t d= 0;d<DimensionSparseGrid; d++ ){
        x[d]=I.coordinate(d);

    }

    return var_coeff(x);

}



void mpi_cout(string s){
    int rank = 0;
#ifdef MY_MPI_ON
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        if(rank ==0){
        cout << s << endl;
    }
#else
        cout << s ;
#endif


}

void mpi_cout_endl(string s){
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
    int rank = 0;
#ifdef MY_MPI_ON
    MPI_Init(&argc,&argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    //create_my_communicator();
#endif


    mpi_cout(" Dimension " + to_string( DimensionSparseGrid));
    int level_start=3;

    AdaptiveSparseGrid grid;
    int num_tasks;
    MPI_Comm_size(MPI_COMM_WORLD, &num_tasks);



    int numberLSprocesses=210;
    mpi_cout("use " + to_string(numberLSprocesses)+ " for LocalStiffnessmatrices ");


    double Linfty_old = 1.0;
    string st = "Level \t Max |T| \t Level theo \t tdofs \t hangingnodes \t  L_infty(usolution-uexact) \t L_infty_old/L_infty \t cg-iterations\tmultilevel nodes| TIME: total \t setup \t LS \t MV-Multiplication \t precond \tCG " ;


    mpi_cout(st);
    // Start measuring time
    struct timeval begin, end;

    // Start measuring time
    struct timeval begin_total,mitte_total, end_total;

    for (int level = level_start; level <level_start+1; level++)
    {
        gettimeofday(&begin_total, 0);

        IndexDimension centerPoint;
        grid.AddRecursiveSonsOfPoint(centerPoint,level);
        DepthList depthList(grid);
        CellData cellData(grid);
        unsigned long number=0;
        int num_depths=0;
        for (auto it = depthList.begin_all(); it != depthList.end_all(); ++it) {
            Depth T = *it;
            Depth Tcell = T;
            ++Tcell;

            const SingleDepthHashCellStructure &depthGrid = cellData.getGridForDepth(Tcell);
            const auto end = depthGrid.getNumberOfEntries();
            number+=end;
            num_depths++;


        }

        StencilSGpp<double (*)(double *)> stencilVarCoeff(grid, &var_coeff, level,MonteCarloFixed);
        gettimeofday(&begin, 0);
        MPI_Barrier(MPI_COMM_WORLD);

        LocalStiffnessMatricesDynamicDistribution localStiffnessMatrices_VarCoeff(grid, stencilVarCoeff,numberLSprocesses);

        MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&end, 0);
        long seconds = end.tv_sec - begin.tv_sec;
        long microseconds = end.tv_usec - begin.tv_usec;
        double duration_LS = seconds + microseconds*1e-6;
        mpi_cout_endl("level: "+ to_string(level) + " DOFS :"+ to_string(grid.getDOFS()) + " Cells: " + to_string(number)+ " time: " +
                to_string(duration_LS) + " Depths: " + to_string(num_depths));



    }
#ifdef MY_MPI_ON
    MPI_Finalize();
#endif
    return 0;


}