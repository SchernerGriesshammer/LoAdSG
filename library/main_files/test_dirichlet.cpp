//
// Created by to35jepo on 11/16/22.
//

#include "source/sparseEXPDE.h"
#include "source/iterator/depthIterator.h"
//#define testNOW
//#define goolePerf
#include <string>
double f(double x, double y, double z) {

   return  sin(5.0*M_PI*x)*sin(M_PI*y);

}


double laplace_f(double x, double y, double z) {

    return 26.0*M_PI*M_PI*sin(5.0*M_PI*x)*sin(M_PI*y);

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

    AdaptiveSparseGrid oldgrid;
    AdaptiveSparseGrid old_neumann;
    IndexDimension I;
    old_neumann.AddRecursiveSonsOfPoint(I,level_start);




    double Linfty_old = 1.0;
    string st = "Level \t Max |T| \t  Max Depth x \t Max Depth y \tdofs \t hangingnodes \t neumann dofs \t L_infty(usolution-uexact) \t L_infty_old/L_infty \t cg-iterations";
    mpi_cout(st);
    double eps1 = 0.1;

    for (int level = level_start+1; level <30; level++)
    {




    AdaptiveSparseGrid dirichlet_grid;
    dirichlet_grid.copy(old_neumann);
    dirichlet_grid.completeDirichletGrid();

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






        VectorSparseG f_dirichlet(dirichlet_grid);



        VectorSparseG uExact(dirichlet_grid);

        VectorSparseG u0_dirichlet(dirichlet_grid);
        VectorSparseG prew(dirichlet_grid);




        double val_u = 0.0;
        double val_f = 0.0;

        for (unsigned long i = 0; i < dirichlet_grid.getMaximalOccupiedSecondTable(); i++) {
            if (dirichlet_grid.getActiveTable()[i]) {
                IndexDimension I = dirichlet_grid.getIndexOfTable(i);
                double x = I.coordinate(0);
                double y = I.coordinate(1);
                double z = 1.0;
                val_u = f(x, y, z);
                val_f = laplace_f(x,y,z);

                uExact.setValue(i,val_u);
                f_dirichlet.setValue(i,val_f);

            }
        }





        MatrixVectorHomogen m2(dirichlet_grid,mgrid);

        prew = 0.0;
        calcPrewByNodal(prew,f_dirichlet);

        MassStencil stencil1;


        f_dirichlet=0.0;
        m2.multiplication<MassStencil>(prew,f_dirichlet,stencil1);










        //Poisson stencil(&dirichlet_grid);


        VectorSparseG w(dirichlet_grid);
        VectorSparseG d(dirichlet_grid);
        VectorSparseG uSolution(dirichlet_grid);

        MatrixVectorHomogen matrix(dirichlet_grid,mgrid);

        int iterations;
        prew = 0.0;
        Poisson stencil(&dirichlet_grid);
        CG::solveHomogen<Poisson>(eps, prew, f_dirichlet, &iterations, uExact, matrix,stencil);

/*        prew = 0.0;
        ADD<Poisson,VariableCoefficientMass> stencil(&dirichlet_grid);
        CG::solveHomogen<ADD<Poisson,VariableCoefficientMass>>(eps, prew, f_dirichlet, &iterations, uExact, matrix,stencil);*/



        calcNodalByPrew(prew, w);
        uSolution = w;





        d = uExact - uSolution;

        double linfty= L_infty(d);

        string name = "../results/plotdata/grid"+ to_string(level)+ ".gnu";
        dirichlet_grid.Print_gnu(name);

         name = "../results/plotdata/solution" + to_string(level)+".gnu";

        uSolution.Print_gnu(name);

        name = "../results/plotdata/prew" + to_string(level)+".gnu";
        prew.Print_gnu(name);

        name = "../results/plotdata/error" + to_string(level)+".gnu";
        d.Print_gnu(name);




        st += "\t"+ to_string(dirichlet_grid.getDOFS())+"\t"+ to_string(dirichlet_grid.getHangingNodes())+ "\t"+ to_string(linfty)+"\t"+ to_string(Linfty_old/linfty) +"\t"+
                to_string(iterations);
        st += "\t"+ to_string(eps1);
        mpi_cout(st);



        bool changed;
        old_neumann.clear();

/*
        IndexDimension c;
        old_neumann.AddRecursiveSonsOfPoint(c,level);
*/




        bool all = false;
        if(Linfty_old/linfty<3.5){
            eps1=eps1*0.1;
            all = true;
        }



        changed = AdaptiveRefinement(dirichlet_grid,old_neumann,uSolution,eps1, all);





        if(!changed){
            cout << "no points added" << endl;
            exit(1);
        }





        Linfty_old = linfty;

    }
#ifdef MY_MPI_ON
    MPI_Finalize();
#endif
    return 0;


}