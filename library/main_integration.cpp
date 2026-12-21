#include "source/sparseEXPDE.h"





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



int main(int argc, char **argv) {


    MPI_Init(&argc, &argv);
    mpi_cout("Dimension " + to_string(DimensionSparseGrid));

    mpi_cout(to_string(argc));

    int num_tasks;
    MPI_Comm_size(MPI_COMM_WORLD, &num_tasks);

    int ncases=32;

    int n=num_tasks-ncases;

    //if(argc>1)n=std::atoi(argv[1]);

    mpi_cout(" number of processes for LS "+to_string(n));
    mpi_cout(" number of processes for cases "+to_string(ncases));

    for(int level=1; level<6;level++) {

        AdaptiveSparseGrid grid;
        IndexDimension centerPoint;

        grid.AddRecursiveSonsOfPoint(centerPoint, level);

        MultiLevelAdaptiveSparseGrid mgrid(&grid);
        //StencilSGpp<double (*)(double *)> stencilSGppMC_Hier(grid, &var_coeff, 1, MonteCarlo_Hierarchichal);
        StencilSGpp<double (*)(double *)> stencilSGppMC(grid, &var_coeff, level, MonteCarloFixed);

        //mpi_cout(to_string(stencilSGppMC.gridpoints));
        //StencilSGpp<double (*)(double *)> stencilSGppAD(grid, &var_coeff, 1);
        VariableCoefficientMass stencilVarCoeff_analytical(grid);


        MatrixVectorHomogen m(grid, mgrid, 1, 0);
        mpi_cout(to_string(grid.getDOFS()));
        grid.getLevel();

        VectorSparseG x(grid), Ax1(grid), Ax2(grid), Ax3(grid),Ax4(grid), d1(grid), d2(grid),d3(grid);



        struct timeval begin, end;
        long seconds;
        long microseconds;
        mpi_cout(" --------------------------------------------- ");
        /// Quadrature on one Cell ////////////////////////////////////////////
        CellIndexDirection dirP,dirQ;
        CellDimension cell;
        MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&begin, 0);
        //stencilSGppMC.integration_MC_fixed(cell,dirP,dirQ);
        MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&end, 0);
        seconds = end.tv_sec - begin.tv_sec;
        microseconds = end.tv_usec - begin.tv_usec;
        double duration_cell = seconds + microseconds * 1e-6;
        mpi_cout("duration quadrature on one cell" + to_string(duration_cell));

        /// Quadrature on one Cell ////////////////////////////////////////////
        MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&begin, 0);
        stencilVarCoeff_analytical.integration(cell,dirP,dirQ);
        MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&end, 0);
        seconds = end.tv_sec - begin.tv_sec;
        microseconds = end.tv_usec - begin.tv_usec;
        duration_cell = seconds + microseconds * 1e-6;
        mpi_cout("duration integration on one cell " + to_string(duration_cell));


        mpi_cout(" --------------------------------------------- ");
        /// Multiplication Analytical ////////////////////////////////////////////
        mpi_cout("Multiplication Analytical");
        MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&begin, 0);
        LocalStiffnessMatricesMemoryDistribution localStiffnessMatrices_Analytical(grid, stencilVarCoeff_analytical, n);
        MPI_Barrier(MPI_COMM_WORLD);


        gettimeofday(&end, 0);
        seconds = end.tv_sec - begin.tv_sec;
        microseconds = end.tv_usec - begin.tv_usec;
        double duration_AN = seconds + microseconds * 1e-6;
        mpi_cout("duration AN " + to_string(duration_AN));

        x = 1.0;
        MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&begin, 0);
        m.multiplication(x, Ax1, localStiffnessMatrices_Analytical);
        MPI_Barrier(MPI_COMM_WORLD);
        x = 1.0;
        MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&begin, 0);
        m.multiplication(x, Ax2, stencilVarCoeff_analytical);
        MPI_Barrier(MPI_COMM_WORLD);


        gettimeofday(&end, 0);
        seconds = end.tv_sec - begin.tv_sec;
        microseconds = end.tv_usec - begin.tv_usec;
        duration_AN = seconds + microseconds * 1e-6;
        mpi_cout("duration MV AN  " + to_string(duration_AN));

        d1 = Ax1-Ax2;
        mpi_cout(to_string(L_infty(Ax1)));
        mpi_cout(to_string(L_infty(Ax2)));

        mpi_cout(to_string(L_infty(d1)));

        localStiffnessMatrices_Analytical.releaseData();
        mpi_cout(" --------------------------------------------- ");
        /// Multiplication Monte Carlo ////////////////////////////////////////////

        mpi_cout("Multiplication Monte Carlo");
        MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&begin, 0);
        LocalStiffnessMatricesMemoryDistribution localStiffnessMatrices_MC(grid, stencilSGppMC, n);
        MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&end, 0);
        seconds = end.tv_sec - begin.tv_sec;
        microseconds = end.tv_usec - begin.tv_usec;
        double duration_MC = seconds + microseconds * 1e-6;
        mpi_cout("duration MC " + to_string(duration_MC));

        mpi_cout("localStiffnessMatrices_MC.getTime " + to_string(localStiffnessMatrices_MC.getTime()) + " " +to_string(localStiffnessMatrices_MC.getDepth().at(0))+" " +to_string(localStiffnessMatrices_MC.getDepth().at(1))+" " +to_string(localStiffnessMatrices_MC.getDepth().at(2)));
        x = 1.0;
        MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&begin, 0);
        m.multiplication(x, Ax2, localStiffnessMatrices_MC);
        MPI_Barrier(MPI_COMM_WORLD);


        gettimeofday(&end, 0);
        seconds = end.tv_sec - begin.tv_sec;
        microseconds = end.tv_usec - begin.tv_usec;
        duration_AN = seconds + microseconds * 1e-6;
        mpi_cout("duration MV  MC " + to_string(duration_AN));
        d1= Ax1-Ax2;
        mpi_cout(" l_infty " + to_string(L_infty(Ax2))+ " error " + to_string(L_infty(d1)));
        localStiffnessMatrices_MC.releaseData();
        mpi_cout(" --------------------------------------------- ");
        /// Multiplication Adaptive ////////////////////////////////////////////
        /*   mpi_cout("Multiplication Adaptive");
           MPI_Barrier(MPI_COMM_WORLD);
           gettimeofday(&begin, 0);
           LocalStiffnessMatricesDynamicDistribution localStiffnessMatrices_VarCoeffAD(grid, stencilSGppAD, n);
           MPI_Barrier(MPI_COMM_WORLD);
           gettimeofday(&end, 0);
           seconds = end.tv_sec - begin.tv_sec;
           microseconds = end.tv_usec - begin.tv_usec;
           double duration_AD = seconds + microseconds * 1e-6;
           mpi_cout("duration AD " + to_string(duration_AD));
           MPI_Barrier(MPI_COMM_WORLD);


           x = 1.0;
           MPI_Barrier(MPI_COMM_WORLD);
           gettimeofday(&begin, 0);
           m.multiplication(x, Ax3, localStiffnessMatrices_VarCoeffAD);
           MPI_Barrier(MPI_COMM_WORLD);


           gettimeofday(&end, 0);
           seconds = end.tv_sec - begin.tv_sec;
           microseconds = end.tv_usec - begin.tv_usec;
           duration_AN = seconds + microseconds * 1e-6;
           mpi_cout("duration MV  AD " + to_string(duration_AN));
           d1= Ax1-Ax3;
           mpi_cout(" l_infty " + to_string(L_infty(Ax3))+ " error " + to_string(L_infty(d1)));
           localStiffnessMatrices_VarCoeffAD.releaseData();*/

        mpi_cout(" --------------------------------------------- ");
        /// Multiplication MC Hier ////////////////////////////////////////////
/*    mpi_cout("Multiplication MonteCarlo Hier");

    gettimeofday(&begin, 0);
    LocalStiffnessMatricesMemoryDistribution localStiffnessMatrices_MC_Hier(grid, stencilSGppMC_Hier, n);
    MPI_Barrier(MPI_COMM_WORLD);
    gettimeofday(&end, 0);
    seconds = end.tv_sec - begin.tv_sec;
    microseconds = end.tv_usec - begin.tv_usec;
    double duration_MC_Hier = seconds + microseconds * 1e-6;
    mpi_cout("duration MC_Hier " + to_string(duration_MC_Hier));


    x = 1.0;
    MPI_Barrier(MPI_COMM_WORLD);
    gettimeofday(&begin, 0);
    m.multiplication(x, Ax4, localStiffnessMatrices_MC_Hier);
    MPI_Barrier(MPI_COMM_WORLD);


    gettimeofday(&end, 0);
    seconds = end.tv_sec - begin.tv_sec;
    microseconds = end.tv_usec - begin.tv_usec;
    duration_AN = seconds + microseconds * 1e-6;
    mpi_cout("duration MV  MC_hier " + to_string(duration_AN));
    d1= Ax1-Ax4;
    mpi_cout(" l_infty " + to_string(L_infty(Ax4))+ " error " + to_string(L_infty(d1)));
    localStiffnessMatrices_MC_Hier.releaseData();
    mpi_cout(" --------------------------------------------- ");*/
    }
    MPI_Finalize();

    return 0;

}