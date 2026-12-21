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
double func(double x, double y, double z) {

   return  sin(M_PI*x)*sin(M_PI*y)*sin(M_PI*z);

}


double laplace_f(double x, double y, double z) {

    return 3.0*M_PI*M_PI*sin(M_PI*x)*sin(M_PI*y)*sin(M_PI*z);

}

double var_coeff( const std::array<double, DimensionSparseGrid>& x )
{
    double val = 1.0;
    for(size_t d= 0;d<DimensionSparseGrid; d++ ){
        double t = x.at(d);
        val += (t*t);
    }

    return 1.0/val;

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







    mpi_cout("test im Inneren" );
    int level_start=1;

    AdaptiveSparseGrid grid;





    double Linfty_old = 1.0;
    string st = "Level \t Max |T| \t  Max Depth x \t Max Depth y \tdofs \t hangingnodes \t neumann dofs \t L_infty(usolution-uexact) \t L_infty_old/L_infty \t cg-iterations\t| TIME: total \t MV-Multiplication \t CG \t grid generation  " ;
    mpi_cout(st);

    IndexDimension centerPoint;

    for (int level = level_start; level <10; level++)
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
                double x = I.coordinate(0);
                double y = I.coordinate(1);
                double z = I.coordinate(2);
                std::array<double, DimensionSparseGrid> c;
                c[0]=x;c[1]=y;c[2]=z;
                val_u = func(x,y,z);
                val_f = laplace_f(x,y,z)+ var_coeff(c)*val_u;
                u.setValue(i,val_u);
                f.setValue(i,val_f);



            }
        }




        VectorSparseG f_rhs(grid);

        MatrixVectorHomogen m(grid,mgrid);

        HelmHoltz helmHoltz(&grid);

        VectorSparseG prew(grid);
        prew = 0.0;
        calcPrewByNodal(prew,f);
        StencilInterface<double (*) (const std::array<double, DimensionSparseGrid>&)> stencilInterface(&grid,&var_coeff);

        // Start measuring time
        struct timeval begin, end;
        gettimeofday(&begin, 0);

        f = 0.0;
        m.multiplication(prew,f, stencilInterface);
        gettimeofday(&end, 0);
        long seconds = end.tv_sec - begin.tv_sec;
        long microseconds = end.tv_usec - begin.tv_usec;
        double duration_mv = seconds + microseconds*1e-6;
        f = 0.0;
        m.multiplication(prew,f,helmHoltz);
/*
        prew = 0.0;
        calcPrewByNodal(prew,u);


        StencilInterface<double (*) (const std::array<double, DimensionSparseGrid>&)> stencilInterface(&grid,&var_coeff);
        m.multiplication(prew,f_rhs, stencilInterface);

        f = f + f_rhs;*/


        int iterations;
        prew = 0.0;
/*

        CG::solveHomogen<Poisson>(1e-15, prew, f, &iterations, u, m,stencilPoisson);*/

        prew = 0.0;
        Poisson stencilPoisson(&grid);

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
                to_string(iterations);


        gettimeofday(&end_all, 0);
        seconds = end_all.tv_sec - begin_all.tv_sec;
        microseconds = end_all.tv_usec - begin_all.tv_usec;
        double duration = seconds + microseconds*1e-6;
        st += "\t" + to_string(duration)+ "\t" + to_string(duration_mv)+ "\t"+ to_string(duration_cg);

        mpi_cout(st);







        Linfty_old = linfty;

    }
#ifdef MY_MPI_ON
    MPI_Finalize();
#endif
    return 0;


}