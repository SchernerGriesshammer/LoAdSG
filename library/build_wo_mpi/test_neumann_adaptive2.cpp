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

/*    double val = 1.0;
    for(int d=0; d<DimensionSparseGrid; d++){
        //val*=exp(I.coordinate(d));
        val*=(sin(M_PI*I.coordinate(d)));
    }

    return val;*/

}

double laplace_f(IndexDimension I) {

    return  0.0;
    //double dim = double(DimensionSparseGrid);
    //return double(DimensionSparseGrid)*func(I);
    //return -1.0*double(DimensionSparseGrid)*M_PI*M_PI* f(I);

}


double coefficient_c(IndexDimension I){
    double r=1.0;
    for(int d=0;d<DimensionSparseGrid;d++){
        r*=(1-I.coordinate(d)*I.coordinate(d));
    }
    return r;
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

    int rank;
#ifdef MY_MPI_ON

    MPI_Init(&argc,&argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    create_my_communicator();
    MPI_Barrier(MPI_COMM_WORLD);
#endif
    if(DimensionSparseGrid!=2){
        cout << "Dimension has to be 2! " << endl;
        exit(1);
    }


    int level_start=1;

    AdaptiveSparseGrid grid;
    IndexDimension I;
    grid.AddRecursiveSonsOfPoint(I,level_start);



    double Linfty_old = 1.0;
    string st = "Level \tMax |T|\tMax Tx \t Max Ty \tdofs \t hangingnodes \t neumann dofs \t L_infty(usolution-uexact) \t L_infty_old/L_infty \t cg-iterations \t| TIME: total \t set-up \t MV-Multiplication \t CG \t grid generation  " ;
    mpi_cout(st);
    double eps1 = 0.001;


    AdaptiveSparseGrid dirichlet_grid;
    AdaptiveSparseGrid neumann_grid;



    for (int level = level_start; level <12; level++)
    {
#ifdef MY_MPI_ON


        MPI_Barrier(MPI_COMM_WORLD);
#endif
        // Start measuring time
        struct timeval begin_all, end_all;
        gettimeofday(&begin_all, 0);



        dirichlet_grid.clear();
        dirichlet_grid.copy_inner(grid);
        // Start measuring time
        struct timeval begin, end;
        gettimeofday(&begin, 0);
        dirichlet_grid.completeDirichletGrid();

        // Stop measuring time and calculate the elapsed time
        gettimeofday(&end, 0);
        long seconds = end.tv_sec - begin.tv_sec;
        long microseconds = end.tv_usec - begin.tv_usec;
        double duration_def = seconds + microseconds*1e-6;







        neumann_grid.copy(dirichlet_grid);
        neumann_grid.completeNeumannGrid();

        grid.clear();

        double eps = 1e-15;
        DepthList list2(dirichlet_grid);



        st =std::to_string(level);
        st += "\t"+std::to_string(list2.getMaxLOne());
        st += "\t" + std::to_string(list2.getMaxDepth().at(0));
        st +="\t"+ std::to_string(list2.getMaxDepth().at(1));


        MultiLevelAdaptiveSparseGrid mgrid;
        mgrid.createbysparsegrid(&dirichlet_grid);


        VectorSparseG uExact(dirichlet_grid),f_dirichlet(dirichlet_grid), u0_dirichlet(dirichlet_grid), prew(dirichlet_grid);
        VectorSparseG uExact_neumann(neumann_grid),f_hierRHS(neumann_grid),u0(neumann_grid);

        double val_u = 0.0;
        double val_f = 0.0;

            for (unsigned long i = 0; i < dirichlet_grid.getMaximalOccupiedSecondTable(); i++) {
                if (dirichlet_grid.getActiveTable()[i]) {
                    IndexDimension I = dirichlet_grid.getIndexOfTable(i);
                    val_u = f(I);
                    uExact.setValue(i,val_u);

                }
            }




            for (unsigned long i = 0; i < neumann_grid.getMaximalOccupiedSecondTable(); i++) {
                if (neumann_grid.getActiveTable()[i]) {
                    IndexDimension I = neumann_grid.getIndexOfTable(i);

                    val_u = f(I);
                    val_f = laplace_f(I);


                    uExact_neumann.setValue(i,val_u);
                    f_hierRHS.setValue(i,-1.0*val_f+val_u* coefficient_c(I));
                    Depth T(I);
                    if(!(T>>0)){
                        u0.setValue(i,val_u);
                    }
                }
            }



            MatrixVectorHomogen m(dirichlet_grid,mgrid,0,0);
            //PDE_Poisson_InHomRHS pde(neumann_grid,dirichlet_grid,m);
            PDE_Helmholtz_VariableCoeff pdeVariableCoeff(neumann_grid,dirichlet_grid,m);

            PDE_Helmholtz_VariableCoeff_interface pdeHelmholtzVariableCoeffInterface(neumann_grid,dirichlet_grid,m);








            // Start measuring time
            gettimeofday(&begin, 0);

/*            f_dirichlet=0.0;
            pdeHelmholtzVariableCoeffInterface.SetUp<double (*) (const std::array<double, DimensionSparseGrid>&)>(f_hierRHS,u0, var_coeff);
            f_dirichlet= pdeHelmholtzVariableCoeffInterface.getRHS();*/

           f_dirichlet=0.0;
           pdeVariableCoeff.SetUp(f_hierRHS,u0);
           f_dirichlet = pdeVariableCoeff.getRHS();




            // Stop measuring time and calculate the elapsed time
            gettimeofday(&end, 0);
            seconds = end.tv_sec - begin.tv_sec;
            microseconds = end.tv_usec - begin.tv_usec;
            double duration_setup = seconds + microseconds*1e-6;




            CalcNodalBasis(u0);
            u0_dirichlet = 0.0;
            u0_dirichlet = u0;

            //Poisson stencil(&dirichlet_grid);


            VectorSparseG w(dirichlet_grid);
            VectorSparseG d(dirichlet_grid);
            VectorSparseG uSolution(dirichlet_grid);
            VectorSparseG uSolution_Neumann(neumann_grid);

            StencilInterface<double (*) (const std::array<double, DimensionSparseGrid>&)> stencilInterface(&dirichlet_grid,&var_coeff);
            VariableCoefficientMass variableCoefficientMass(&dirichlet_grid);
            Poisson stencilPoisson(&dirichlet_grid);




            int iterations;
    /*      prew = 0.0;
            CG::solveHomogen<Poisson>(eps, prew, f_dirichlet, &iterations, uExact, matrix,stencil);*/
            prew = 0.0;
            ADD<Poisson,VariableCoefficientMass> stencil(stencilPoisson, variableCoefficientMass);

      /*      prew = 0.0;
            ADD<Poisson, StencilInterface<double (*) (const std::array<double, DimensionSparseGrid>&)> > stencil(stencilPoisson, stencilInterface);*/



            // Start measuring time
            gettimeofday(&begin, 0);


            prew = 1.0;
            m.multiplication(prew,w,stencil);

            // Stop measuring time and calculate the elapsed time
            gettimeofday(&end, 0);
            seconds = end.tv_sec - begin.tv_sec;
            microseconds = end.tv_usec - begin.tv_usec;
            double duration_m = seconds + microseconds*1e-6;

            prew= 0.0;
            w=0.0;


            // Start measuring time
            gettimeofday(&begin, 0);


            double time_precon;
            CG::solveHomogen(1e-10, prew, f_dirichlet, &iterations, uExact, m,stencil,&time_precon);

            // Stop measuring time and calculate the elapsed time
            gettimeofday(&end, 0);
            seconds = end.tv_sec - begin.tv_sec;
            microseconds = end.tv_usec - begin.tv_usec;
            double duration_CG = seconds + microseconds*1e-6;




            calcNodalByPrew(prew, w);


            uSolution_Neumann=w;
            uSolution_Neumann = uSolution_Neumann+u0;
            uSolution= w+u0_dirichlet;

            uSolution.Print_gnu("../results/solution_varCoeff_Ref2_"+ to_string(level)+".gnu");
            neumann_grid.Print_gnu("../results/neumann_grid"+ to_string(level)+".gnu");
            dirichlet_grid.Print_gnu("../results/dirichlet_grid"+ to_string(level)+".gnu");




            d = uExact - uSolution;



            double linfty= L_infty(d);
            if(linfty>0.9){
               cout << L_infty(f_dirichlet) << endl;
               cout << L_infty(prew) << endl;
               exit(1);
            }


            st += "\t"+ to_string(dirichlet_grid.getDOFS())+"\t"+ to_string(dirichlet_grid.getHangingNodes())+ "\t"+
                    to_string( neumann_grid.getDOFS())+"\t"+ to_string(linfty)+"\t"+ to_string(Linfty_old/linfty) +"\t"+
                    to_string(iterations);
            st += "\t"+ to_string(eps1);
            st += "\t"+ to_string(mgrid.getDOFS());


            if(Linfty_old/linfty<=1.0) eps1=0.1*eps1;

            grid.clear();
            AdaptiveRefinement(neumann_grid,grid,uSolution_Neumann,eps1);
            neumann_grid.clear();

/*          AdaptiveRefinement(neumann_grid,uSolution_Neumann,eps1);
            grid.clear();
            grid.copy(neumann_grid);*/
/*            IndexDimension centerP;
            grid.AddRecursiveSonsOfPoint(centerP,level+1);*/


            gettimeofday(&end_all, 0);
            seconds = end_all.tv_sec - begin_all.tv_sec;
            microseconds = end_all.tv_usec - begin_all.tv_usec;
            double duration = seconds + microseconds*1e-6;


            st += "\t"+ to_string(duration) + "\t" + to_string(duration_setup)+"\t" + to_string(duration_m)+"\t" + to_string(duration_CG)+ "\t" + to_string(duration_def)+"\t" + to_string(time_precon);
            if(level==11) {
                mpi_cout(st);
            }


            Linfty_old = linfty;

    }
#ifdef MY_MPI_ON
    MPI_Finalize();
#endif
    return 0;


}