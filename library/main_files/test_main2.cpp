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




void mpi_cout(const string& s){

#ifdef MY_MPI_ON
    int rank = 0;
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
#endif
    mpi_cout(" ");
    std::ofstream Datei;
    Datei.open("../results/convergence.txt", std::ios::out);

    mpi_cout("test im Inneren" );
    int level_start=1;

    AdaptiveSparseGrid oldgrid;

    IndexDimension I;

    oldgrid.AddRecursiveSonsOfPoint(I,level_start);



    double Linfty_old = 1.0;
    string st = "Level \t Max |T| \t  Max Depth x \t Max Depth y \tdofs \t hangingnodes \t neumann dofs \t L_infty(usolution-uexact) \t L_infty_old/L_infty \t cg-iterations";
    mpi_cout(st);
    double eps1 = 0.001;
    AdaptiveSparseGrid dirichlet_grid;
    AdaptiveSparseGrid neumann_grid;



    for (int level = level_start; level <21; level++)
    {



    dirichlet_grid.clear();
    dirichlet_grid.copy_inner(oldgrid);
    if(level>level_start)  dirichlet_grid.completeDirichletGrid();

    neumann_grid.clear();
    neumann_grid.copy(dirichlet_grid);
    neumann_grid.completeNeumannGrid();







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



        MatrixVectorHomogen m(dirichlet_grid,mgrid);
        //PDE_Poisson_InHomRHS pde(neumann_grid,dirichlet_grid,m);
        PDE_Helmholtz_VariableCoeff pdeVariableCoeff(neumann_grid,dirichlet_grid,m);


        f_dirichlet=0.0;
        pdeVariableCoeff.SetUp(f_hierRHS,u0);
        f_dirichlet= pdeVariableCoeff.getRHS();





/*        f_dirichlet=0.0;
        pde.SetUp(f_hierRHS,u0);
        f_dirichlet = pde.getRHS();*/



        CalcNodalBasis(u0);

        u0_dirichlet = u0;

        //Poisson stencil(&dirichlet_grid);


        VectorSparseG w(dirichlet_grid);
        VectorSparseG d(dirichlet_grid);
        VectorSparseG uSolution(dirichlet_grid);
        VectorSparseG uSolution_Neumann(neumann_grid);



        int iterations;
/*        prew = 0.0;
        Poisson stencil(&dirichlet_grid);
        CG::solveHomogen<Poisson>(eps, prew, f_dirichlet, &iterations, uExact, matrix,stencil);*/

        prew = 0.0;
        ADD<Poisson,VariableCoefficientMass> stencil(&dirichlet_grid);
        CG::solveHomogen<ADD<Poisson,VariableCoefficientMass>>(eps, prew, f_dirichlet, &iterations, uExact, m,stencil);



 /*       std::ofstream Datei;
        std::ofstream DateiCoord;
        VectorSparseG u(dirichlet_grid),v(dirichlet_grid);
        Datei.open("../results/matrix"+ to_string(dirichlet_grid.getDOFS())+".txt", std::ios::out);
        DateiCoord.open("../results/Coordmatrix"+ to_string(dirichlet_grid.getDOFS())+".txt", std::ios::out);


        for (unsigned long k = 0; k < dirichlet_grid.getMaximalOccupiedSecondTable(); k++) {
            if(dirichlet_grid.getActiveTable()[k]) {
                IndexDimension J = dirichlet_grid.getIndexOfTable(k);

                u.setValue(k, 1.0);
                matrix.multiplication(u, v, stencil);

                for (unsigned long j = 0; j < dirichlet_grid.getMaximalOccupiedSecondTable(); j++) {
                    if (dirichlet_grid.getActiveTable()[j]) {
                        Datei << v.getValue(j) << "\t";
                        IndexDimension I = dirichlet_grid.getIndexOfTable(j);
                        for (int d=0; d<DimensionSparseGrid; d++){
                            DateiCoord << J.coordinate(d) << " ";
                        }
                        DateiCoord << "/ " ;
                        for (int d=0; d<DimensionSparseGrid; d++){
                            DateiCoord << I.coordinate(d) << " ";
                        }
                        DateiCoord << "\t";
                    }


                }
                Datei << endl;
                DateiCoord << endl;
                u.setValue(k, 0.0);
                v = 0;
            }
        }
        Datei.close();

        DateiCoord.close();*/

        calcNodalByPrew(prew, w);


        uSolution_Neumann=w;
        uSolution_Neumann = uSolution_Neumann+u0;
        uSolution= w+u0_dirichlet;




        d = uExact - uSolution;



        double linfty= L_infty(d);

        string name = "../results/plotdata/grid"+ to_string(level)+ ".gnu";
        neumann_grid.Print_gnu(name);

         name = "../results/plotdata/solution" + to_string(level)+".gnu";

        uSolution.Print_gnu(name);

        name = "../results/plotdata/prew" + to_string(level)+".gnu";
        prew.Print_gnu(name);

        name = "../results/plotdata/error" + to_string(level)+".gnu";
        d.Print_gnu(name);

        name = "../results/plotdata/solution_neumann"+ to_string(level)+ ".gnu";
        uSolution_Neumann.Print_gnu(name);


        name = "../results/plotdata/exact"+ to_string(level)+ ".gnu";
        uExact.Print_gnu(name);



        st += "\t"+ to_string(dirichlet_grid.getDOFS())+"\t"+ to_string(dirichlet_grid.getHangingNodes())+ "\t"+
                to_string( neumann_grid.getDOFS())+"\t"+ to_string(linfty)+"\t"+ to_string(Linfty_old/linfty) +"\t"+
                to_string(iterations);
        st += "\t"+ to_string(eps1);
        st += "\t"+ to_string(mgrid.getDOFS());

        mpi_cout(st);
        Datei << st << endl;

        if(Linfty_old/linfty<= 1.0)eps1=0.1*eps1;

        oldgrid.clear();
        AdaptiveRefinement(neumann_grid,oldgrid,uSolution_Neumann,eps1, false);


        Linfty_old = linfty;

    }
#ifdef MY_MPI_ON
    MPI_Finalize();
#endif
    return 0;


}