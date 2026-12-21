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
    //create_my_communicator();
#endif


    mpi_cout(" Dimension " + to_string( DimensionSparseGrid));
    int level_start=8;

    AdaptiveSparseGrid grid;





    double Linfty_old = 1.0;
    string st = "Level \t Max |T| \t  Max Depth x \t Max Depth y \tdofs \t hangingnodes \t  L_infty(usolution-uexact) \t L_infty_old/L_infty \t cg-iterations\tmultilevel nodes| TIME: total \t setup \t MV-Multiplication \t precond \tCG " ;


    mpi_cout(st);
    // Start measuring time
    struct timeval begin, end;

    // Start measuring time
    struct timeval begin_total, end_total;

    for (int level = level_start; level <15; level++)
    {
        gettimeofday(&begin_total, 0);

        IndexDimension centerPoint;
        grid.AddRecursiveSonsOfPoint(centerPoint,level);


        DepthList list2(grid);



        st =std::to_string(level);


        st += "\t"+std::to_string(list2.getMaxLOne());
        st += "\t" + std::to_string(list2.getMaxDepth().at(0));
        st +="\t"+ std::to_string(list2.getMaxDepth().at(1));


        MultiLevelAdaptiveSparseGrid mgrid;

        mgrid.createbysparsegrid(&grid);

        VectorSparseG u(grid), f(grid), f_test(grid);


        double val_u = 0.0;
        double val_f = 0.0;



        for (unsigned long i = 0; i < grid.getMaximalOccupiedSecondTable(); i++) {
                IndexDimension I = grid.getIndexOfTable(i);

                val_u = func(I);
                val_f = laplace_f(I)+ var_coeff_Index(I)*val_u;
                u.setValue(i,val_u);
                f.setValue(i,val_f);
                f_test.setValue(i, laplace_f(I));

        }




        VectorSparseG cu(grid);

        MatrixVectorHomogen m(grid,mgrid,0,0);

        HelmHoltz helmHoltz(&grid);
        Poisson stencilPoisson(&grid);
        VectorSparseG prew(grid);
        prew = 0.0;
        calcPrewByNodal(prew,f);
        StencilInterface<double (*) (const std::array<double, DimensionSparseGrid>&)> stencilInterface(&grid,&var_coeff);
        VariableCoefficientMass stencilVarCoeff(&grid);








        gettimeofday(&begin, 0);
        cu = 0.0;
        prew=0.0;
        calcPrewByNodal(prew,u);
        m.multiplication(prew,cu,stencilVarCoeff);

        prew = 0.0;
        calcPrewByNodal(prew,f_test);
        f_test=0.0;
        m.multiplication(prew,f_test,helmHoltz);

        f = f_test+cu;


        gettimeofday(&end, 0);
        long seconds = end.tv_sec - begin.tv_sec;
        long microseconds = end.tv_usec - begin.tv_usec;
        double duration_setup = seconds + microseconds*1e-6;








        int iterations;
        prew = 0.0;

        double time_p;


        //ADD<Poisson,StencilInterface<double (*) (const std::array<double, DimensionSparseGrid>&)>> stencil(stencilPoisson, stencilInterface);

        ADD<Poisson,VariableCoefficientMass> stencil(stencilPoisson,stencilVarCoeff);
        gettimeofday(&begin, 0);
        prew = 1.0;
        m.multiplication(prew,f_test,stencil);
        // Stop measuring time and calculate the elapsed time
        gettimeofday(&end, 0);
        seconds = end.tv_sec - begin.tv_sec;
        microseconds = end.tv_usec - begin.tv_usec;
        double duration_mv = seconds + microseconds*1e-6;


        prew = 0.0;
        gettimeofday(&begin, 0);
        //CG::solveHomogen(1e-10, prew, f, &iterations, u, m,stencil, &time_p);
        gettimeofday(&end, 0);
        seconds = end.tv_sec - begin.tv_sec;
        microseconds = end.tv_usec - begin.tv_usec;
        double duration_cg = seconds + microseconds*1e-6;




        VectorSparseG w(grid),uSolution(grid),d(grid);
        w=0.0;
        calcNodalByPrew(prew, w);
        uSolution = w;


        gettimeofday(&end_total, 0);
        seconds = end_total.tv_sec - begin_total.tv_sec;
        microseconds = end_total.tv_usec - begin_total.tv_usec;
        double duration_total = seconds + microseconds*1e-6;


        d = u - uSolution;

        double linfty= L_infty(d);





        st += "\t"+ to_string(grid.getDOFS())+"\t"+ to_string(grid.getHangingNodes())+ "\t"+ to_string(linfty)+"\t"+ to_string(Linfty_old/linfty) +"\t"+
                to_string(iterations) ;
        st += "\t"+ to_string(mgrid.getDOFS())+"\t"+ to_string(duration_total-duration_mv)+"\t"+ to_string(duration_setup)+"\t"+ to_string(duration_mv)+"\t"+ to_string(time_p)+"\t"+ to_string(duration_cg);




        mpi_cout(st);










        Linfty_old = linfty;

    }
#ifdef MY_MPI_ON
    MPI_Finalize();
#endif
    return 0;


}