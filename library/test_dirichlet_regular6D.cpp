//
// Created by to35jepo on 11/16/22.
//

#include "source/sparseEXPDE.h"
#include "source/iterator/depthIterator.h"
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
        cout << s << endl;
#endif


}


int main(int argc, char **argv) {
    int rank = 0;
#ifdef MY_MPI_ON
    MPI_Init(&argc,&argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif







    mpi_cout("TEST Dirichlet regular DIMENSION "+ to_string(DimensionSparseGrid) );
    int level_start=1;

    AdaptiveSparseGrid grid;





    double Linfty_old = 1.0;
    string st = "Level \t Max |T| \t  Max Depth x \t Max Depth y \tdofs \t hangingnodes \t neumann dofs \t L_infty(usolution-uexact) \t L_infty_old/L_infty \t cg-iterations\t| TIME: total \t MV-Multiplication \t CG " ;
    mpi_cout(st);

    IndexDimension centerPoint;

    for (int level = level_start; level <8; level++)
    {
        // Start measuring time
        struct timeval begin_all, end_all;
        gettimeofday(&begin_all, 0);


        grid.AddRecursiveSonsOfPoint(centerPoint,level);








        DepthList list2(grid);



        st =std::to_string(level);


        st += "\t"+std::to_string(list2.getMaxLOne());
        st += "\t" + std::to_string(list2.getMaxDepth().at(0));
        st +="\t"+ std::to_string(list2.getMaxDepth().at(1));


        MultiLevelAdaptiveSparseGrid mgrid;

        mgrid.createbysparsegrid(&grid);

        VectorSparseG u(grid), f(grid);




        double val_u = 0.0;
        double val_f = 0.0;

        for (unsigned long i = 0; i < grid.getMaximalOccupiedSecondTable(); i++) {
            if (grid.getActiveTable()[i]) {
                IndexDimension I = grid.getIndexOfTable(i);

                val_u = func(I);
                val_f = laplace_f(I)+ var_coeff_Index(I)*val_u;
                u.setValue(i,val_u);
                f.setValue(i,val_f);



            }
        }




        VectorSparseG f_rhs(grid);

        MatrixVectorHomogen m(grid,mgrid);

        HelmHoltz helmHoltz(&grid);
        Poisson stencilPoisson(&grid);
        VectorSparseG prew(grid);
        prew = 0.0;
        calcPrewByNodal(prew,f);
        StencilInterface<double (*) (const std::array<double, DimensionSparseGrid>&)> stencilInterface(&grid,&var_coeff);


        // Start measuring time
        struct timeval begin, end;

        gettimeofday(&begin, 0);

        mpi_cout("start mv");

        f = 0.0;
        m.stencil_count=0;
        m.multiplication(prew,f,helmHoltz);


        gettimeofday(&end, 0);

        long seconds = end.tv_sec - begin.tv_sec;
        long microseconds = end.tv_usec - begin.tv_usec;
        double duration_mv = seconds + microseconds*1e-6;

        mpi_cout(to_string(duration_mv));


        gettimeofday(&begin, 0);

        mpi_cout("start mv");

        f = 0.0;
        m.multiplication(prew,f,stencilInterface);




        gettimeofday(&end, 0);


        seconds = end.tv_sec - begin.tv_sec;
        microseconds = end.tv_usec - begin.tv_usec;
        duration_mv = seconds + microseconds*1e-6;

        mpi_cout(to_string(duration_mv));

        f = 0.0;
        m.multiplication(prew,f,helmHoltz);



        int iterations;
        prew = 0.0;



        ADD<Poisson,StencilInterface<double (*) (const std::array<double, DimensionSparseGrid>&)>> stencil(stencilPoisson, stencilInterface);

        gettimeofday(&begin, 0);
        CG::solveHomogen<ADD<Poisson,StencilInterface<double (*) (const std::array<double, DimensionSparseGrid>&)>>>(1e-10, prew, f, &iterations, u, m,stencil);
        gettimeofday(&end, 0);
        seconds = end.tv_sec - begin.tv_sec;
        microseconds = end.tv_usec - begin.tv_usec;
        double duration_cg = seconds + microseconds*1e-6;


        VectorSparseG w(grid),uSolution(grid),d(grid);
        calcNodalByPrew(prew, w);
        uSolution = w;





        d = u - uSolution;

        double linfty= L_infty(d);





        st += "\t"+ to_string(grid.getDOFS())+"\t"+ to_string(grid.getHangingNodes())+ "\t"+ to_string(linfty)+"\t"+ to_string(Linfty_old/linfty) +"\t"+
                to_string(iterations) ;
        st += "\t"+ to_string(mgrid.getDOFS());



        gettimeofday(&end_all, 0);
        seconds = end_all.tv_sec - begin_all.tv_sec;
        microseconds = end_all.tv_usec - begin_all.tv_usec;
        double duration = seconds + microseconds*1e-6;
        st += "\t|" + to_string(duration)+ "\t" + to_string(duration_mv)+ "\t"+ to_string(duration_cg);

        mpi_cout(st);








        Linfty_old = linfty;

    }
#ifdef MY_MPI_ON
    MPI_Finalize();
#endif
    return 0;


}