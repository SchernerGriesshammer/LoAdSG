//
// Created by to35jepo on 11/16/22.
//

#include "source/sparseEXPDE.h"
#include "source/localStiffnessMatrices/LocalStiffnessMatricesDynamicDistribution.h"



//#define testNOW
//#define goolePerf
#include <string>
#include <ctime>
#include <sys/time.h>

double var_coeff( double* x)
{

    double val = 1.0;
    for(size_t d= 0;d<DimensionSparseGrid; d++ ){
        double t = x[d];
        val *=(1.0-t*t);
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

double bytesToMegabytes(unsigned long long bytes) {
    const unsigned long long bytesPerMegabyte = 1048576; // 1024^2
    return static_cast<double>(bytes) / bytesPerMegabyte;
}

int main(int argc, char **argv) {
    int num_tasks=1;
    int rank = 0;
#ifdef MY_MPI_ON



    MPI_Init(&argc,&argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &num_tasks);
#else
    cout << " NO MPI" << endl;

#endif

    // Parallel region
#pragma omp parallel
    {
        // Get the number of threads in the current team
        int num_threads = omp_get_num_threads();

        // Print the number of threads
#pragma omp single
        { // Ensure only one thread prints the message
            cout<< "Number of threads: " << to_string(num_threads)<<endl;
        }
    }

    mpi_cout("Number of Mpi tasks: " + to_string(num_tasks));
    IndexDimension centerPoint;

    double error=1.0;
for(int level=1;level<10; level++) {


    AdaptiveSparseGrid grid;




    centerPoint = centerPoint.leftSon(0).leftSon(1).leftSon(2);
    grid.AddPoint(centerPoint);
    grid.completeDirichletGrid();


    // Start measuring time
    struct timeval begin, end;
    long seconds;
    long microseconds;


    MultiLevelAdaptiveSparseGrid mgrid(&grid);


    //mpi_cout(to_string(mgrid.getDOFS()));

    VectorSparseG x(grid), Ax1(grid), Ax2(grid), Ax3(grid), d(grid);

    MatrixVectorHomogen matrixVectorHomogen(grid, mgrid, 1, 0);
    VariableCoefficientMass variableCoefficientMass(grid);
    StencilSGpp<double (*)(double *)> stencilSGpp(grid, &var_coeff, level);
    mpi_cout("Dimension " + to_string(DimensionSparseGrid));
    mpi_cout("Dofs " + to_string(grid.getDOFS()));












    // Start measuring time
    x = 1.0;
    gettimeofday(&begin, 0);
    Ax1 = 0.0;

    matrixVectorHomogen.multiplication(x, Ax1, variableCoefficientMass);



    gettimeofday(&end, 0);
    seconds = end.tv_sec - begin.tv_sec;
    microseconds = end.tv_usec - begin.tv_usec;
    double duration_mv = seconds + microseconds * 1e-6;
    mpi_cout(to_string(grid.getDOFS()) + " analytical  , on the fly " + to_string(duration_mv) + " " +
             to_string(L_infty(Ax1)));




    gettimeofday(&begin, 0);
    mpi_cout(" start local stiffnessmatrix generation ");
    LocalStiffnessMatricesDynamicDistribution localStiffnessMatrices(grid, variableCoefficientMass,  8);
    //MPI_Barrier(MPI_COMM_WORLD);
    gettimeofday(&end, 0);
    seconds = end.tv_sec - begin.tv_sec;
    microseconds = end.tv_usec - begin.tv_usec;
    double duration_stiffness = seconds + microseconds * 1e-6;
    mpi_cout("duration stiffness allocation " + to_string(duration_stiffness));
    //cout << " rank " << rank << " number of cells " << localStiffnessMatrices.numbercells << endl;




    // Start measuring time
    x = 1.0;
    gettimeofday(&begin, 0);
    Ax2 = 0.0;

    matrixVectorHomogen.multiplication(x, Ax2, localStiffnessMatrices);


    gettimeofday(&end, 0);
    seconds = end.tv_sec - begin.tv_sec;
    microseconds = end.tv_usec - begin.tv_usec;
    duration_mv = seconds + microseconds * 1e-6;
    mpi_cout(to_string(grid.getDOFS()) + " analytical  , StiffnessMatrix " + to_string(duration_mv) + " " +
             to_string(L_infty(Ax2)));
    d = Ax1 - Ax2;
    mpi_cout(" error analytical OnTheFly- analytical StiffnessMatrix " + to_string(L_infty(d)));
    mpi_cout(to_string(error/L_infty(d)));
    error = L_infty(d);

    MPI_Barrier(MPI_COMM_WORLD);


  /*  mpi_cout("generate localStiffnessMatrices with 3 processes, numerical");
    gettimeofday(&begin, 0);
    LocalStiffnessMatricesMemoryDistribution localStiffnessMatrices2(grid, stencilSGpp, 4);
    MPI_Barrier(MPI_COMM_WORLD);
    gettimeofday(&end, 0);
    seconds = end.tv_sec - begin.tv_sec;
    microseconds = end.tv_usec - begin.tv_usec;
    duration_stiffness = seconds + microseconds * 1e-6;

    mpi_cout("duration stiffness allocation " + to_string(duration_stiffness));
    cout << " rank " << rank << " number of cells " << localStiffnessMatrices2.numbercells << endl;

    // Start measuring time
    x = 1.0;
    gettimeofday(&begin, 0);
    Ax3 = 0.0;


    matrixVectorHomogen.multiplication(x, Ax3, localStiffnessMatrices2);


    gettimeofday(&end, 0);
    seconds = end.tv_sec - begin.tv_sec;
    microseconds = end.tv_usec - begin.tv_usec;
    duration_mv = seconds + microseconds * 1e-6;
    mpi_cout(to_string(grid.getDOFS()) + " numerical  , StiffnessMatrix " + to_string(duration_mv) + " " +
             to_string(L_infty(Ax3)));





    Ax3 = Ax2 - Ax3;
    mpi_cout(" analytical LS - numerical LS  " + to_string(L_infty(Ax3)));*/

/*

    mpi_cout(" ---- Preconditioning ---- " );



    x = 1.0;
    VectorSparseG z1(grid);
    VectorSparseG z2(grid);
    gettimeofday(&begin, 0);



    Preconditioning<StencilSGpp<double (*)(double *)>> P1(z1,stencilSGpp);






    gettimeofday(&end, 0);
    seconds = end.tv_sec - begin.tv_sec;
    microseconds = end.tv_usec - begin.tv_usec;
    duration_mv = seconds + microseconds * 1e-6;
    mpi_cout(to_string(grid.getDOFS()) + " Precondtioning: analytical " + to_string(duration_mv) + " " + to_string(
            L_infty(z1)));


    gettimeofday(&begin, 0);
    Preconditioning<LocalStiffnessMatrices> P2(z2,localStiffnessMatrices2);

    gettimeofday(&end, 0);
    seconds = end.tv_sec - begin.tv_sec;
    microseconds = end.tv_usec - begin.tv_usec;
    duration_mv = seconds + microseconds * 1e-6;
    mpi_cout(to_string(grid.getDOFS()) + " Precondtioning: local StiffnessMatrix numerical" + to_string(duration_mv) + " " + to_string(
            L_infty(z2)));

    d=z1-z2;
    mpi_cout("Precond numercial on the fly-Precond numerical LS : " + to_string(L_infty(d)));


    z2=0.0;
    gettimeofday(&begin, 0);
    Preconditioning<LocalStiffnessMatrices> P3(z2,localStiffnessMatrices);

    gettimeofday(&end, 0);
    seconds = end.tv_sec - begin.tv_sec;
    microseconds = end.tv_usec - begin.tv_usec;
    duration_mv = seconds + microseconds * 1e-6;
    mpi_cout(to_string(grid.getDOFS()) + " Precondtioning: local StiffnessMatrix analytical " + to_string(duration_mv) + " " + to_string(
            L_infty(z2)));
*/


/*    if(rank==0){
        z1.PrintDouble(3);
        z2.PrintDouble(3);
    }*/
    mpi_cout("-------------------------------- ");





}











#ifdef MY_MPI_ON


    MPI_Finalize();
#endif
    return 0;

}