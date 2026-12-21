//
// Created by to35jepo on 11/16/22.
//

#include "source/sparseEXPDE.h"
#include "source/iterator/depthIterator.h"
//#define testNOW
//#define goolePerf
#include <string>
double f(IndexDimension I) {

    //return  exp(10*x-20+10*y);
    //return x*x*x*exp(y);
    //return    sin(M_PI*x)*sin(M_PI*y)*sin(M_PI*z);
    // return exp(x)*exp(y);
    double x =I.coordinate(0);
    double y =I.coordinate(1);
    return sin(0.5 * atan2(y,x - 0.5)) * sqrt(sqrt((x - 0.5) * (x - 0.5) + y * y));
    //return (cos(4.0*M_PI*(x-y))*sinh(4.0*M_PI*(x+y)))/sinh((8.0*M_PI))*0.5;
    //return exp(x+y+z);
    //return x*x*x*exp(y);
    //return sin(M_PI*x)*sinh(M_PI*y);
    //return x*x*x*x*x*y*y*y*y*y;
}


double laplace_f(IndexDimension I) {

    //return 20.0*x*x*x*y*y*y*(x*x+y*y);
/*    double term1 = 3.0* exp(x)* exp(y)*exp(z);
    return term1;*/
    //return 3.0*M_PI*M_PI* sin(M_PI*x)*sin(M_PI*y)*sin(M_PI*z);
    //return - 200.0* f(x,y,1.0);
    //   return exp(y)*x*(6.0+x*x);

    //return 2.0*exp(x)*exp(y);
    //return -1.0*exp(y)*x*(6.0+(x*x));
    return 0;
    //return -2.0*exp(x)*exp(y);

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
    mpi_cout(" ");
    std::ofstream Datei;
    Datei.open("../results/convergence.txt", std::ios::out);

    mpi_cout("test im Inneren" );
    int level_start=1;

    AdaptiveSparseGrid oldgrid;
    AdaptiveSparseGrid old_neumann;
    IndexDimension I;

    old_neumann.AddRecursiveSonsOfPoint(I,level_start);



    double Linfty_old = 1.0;
    string st = "Level \t Max |T| \t  Max Depth x \t Max Depth y \tdofs \t hangingnodes \t neumann dofs \t L_infty(usolution-uexact) \t L_infty_old/L_infty \t cg-iterations";
    mpi_cout(st);
    double eps1 = 0.1;
    AdaptiveSparseGrid dirichlet_grid;
    AdaptiveSparseGrid neumann_grid;
    neumann_grid.AddRecursiveSonsOfPoint(I,level_start);
    for (int level = level_start; level <15; level++)
    {



    dirichlet_grid.clear();
    dirichlet_grid.copy_inner(neumann_grid);
    dirichlet_grid.completeDirichletGrid();


    neumann_grid.completeNeumannGrid();



    old_neumann.clear();




    double L2_old = 1.0;
    double eps = 1e-15;










        DepthList list2(dirichlet_grid);



        st =std::to_string(level);


        st += "\t"+std::to_string(list2.getMaxLOne());
        st += "\t" + std::to_string(list2.getMaxDepth().at(0));
        st +="\t"+ std::to_string(list2.getMaxDepth().at(1));


        MultiLevelAdaptiveSparseGrid mgrid;

        mgrid.createbysparsegrid(&dirichlet_grid);
        MultiLevelVector gM(mgrid);
        MultiLevelVector nodal(mgrid), P(mgrid);

        VectorSparseG uExact(dirichlet_grid),f_dirichlet(dirichlet_grid),u0_dirichlet(dirichlet_grid),prew(dirichlet_grid);
        VectorSparseG uExact_neumann(neumann_grid),f_hierRHS(neumann_grid),u0(neumann_grid);









        double val_u = 0.0;
        double val_f = 0.0;

        for (unsigned long i = 0; i < dirichlet_grid.getMaximalOccupiedSecondTable(); i++) {
            if (dirichlet_grid.getActiveTable()[i]) {
                IndexDimension I = dirichlet_grid.getIndexOfTable(i);
                val_u = f(I);
                //val_u = f_sin(I);
                uExact.setValue(i,val_u);

            }
        }




        for (unsigned long i = 0; i < neumann_grid.getMaximalOccupiedSecondTable(); i++) {
            if (neumann_grid.getActiveTable()[i]) {
                IndexDimension I = neumann_grid.getIndexOfTable(i);
                val_f = laplace_f(I);
                val_u = f(I);
                //val_u = f_sin(I);
                //val_f = lap_f_sin(I);



                uExact_neumann.setValue(i,val_u);
                f_hierRHS.setValue(i,val_f+val_u* coefficient_c(I));
                Depth T(I);
                if(!(T>>0)){
                    u0.setValue(i,val_u);
                }
            }
        }



        MatrixVectorHomogen m2(dirichlet_grid,mgrid);
        PDE_Poisson_InHomRHS pde(neumann_grid,dirichlet_grid,m2);
        PDE_Helmholtz_VariableCoeff pdeVariableCoeff(neumann_grid,dirichlet_grid,m2);


        f_dirichlet=0.0;
        pdeVariableCoeff.SetUp(f_hierRHS,u0);
        f_dirichlet= pdeVariableCoeff.getRHS();





    }
#ifdef MY_MPI_ON
    MPI_Finalize();
#endif
    return 0;


}