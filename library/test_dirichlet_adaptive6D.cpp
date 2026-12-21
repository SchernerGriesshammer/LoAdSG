//
// Created by to35jepo on 11/16/22.
//

#include "source/sparseEXPDE.h"
#include "source/applications/H1_Norm.h"
#include "source/functions/functions.h"


//#define testNOW
//#define goolePerf
#include <string>
#include <ctime>
#include <sys/time.h>
#include <iomanip>

void mpi_cout(string s){
    int rank = 0;
#ifdef MY_MPI_ON
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        if(rank ==0){
        cout << s << endl;
    }
#else
    cout << s  << endl;
#endif


}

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

/*
double var_coeff( const std::array<double, DimensionSparseGrid>& x )
{
    double val = 1.0;
    for(size_t d= 0;d<DimensionSparseGrid; d++ ){
        double t = x.at(d);
        val *=(1-(t*t));
    }

    return val;

}
*/



double var_coeff( double* x)
{

    double val = 1.0;
    double sum=1.0;

    for(size_t d= 0;d<DimensionSparseGrid; d++ ){
        double t = x[d];
        val =t*t;
        sum+=val;
    }


    return val/sum;

}


double var_coeff4D( double* x)
{

    double val = 1.0;
    double sum=((x[0]-x[2])*(x[0]-x[2]));//+((x[1]-x[3])*(x[1]-x[3]));

    return val/sum;

}

double var_coeff_Index( IndexDimension I )
{
    return 1.0;
    double x[DimensionSparseGrid];

    for(size_t d= 0;d<DimensionSparseGrid; d++ ){
        x[d]=I.coordinate(d);

    }

    return var_coeff(x);

}





void mpi_cout_end(string s){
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



double sin_func(IndexDimension I) {

    double val = 1.0;
    for(int d=0; d<DimensionSparseGrid; d++){
        val*=sin(M_PI*I.coordinate(d));
    }

    return val;

}


double laplace_sin_func(IndexDimension I) {

    double dim = double(DimensionSparseGrid);
    return dim*M_PI*M_PI*sin_func(I);

}


int main(int argc, char **argv) {

    int rank = 0;
    int num_tasks = 1;
#ifdef MY_MPI_ON
    MPI_Init(&argc,&argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    MPI_Comm_size(MPI_COMM_WORLD, &num_tasks);
#endif



    mpi_cout(" Dimension " + to_string( DimensionSparseGrid));
    mpi_cout(" adaptive grid,constant coefficient, solve: -lap u + u = f "); 
    mpi_cout(to_string( omp_get_num_threads()));

    int level_start=4;



    //MPI_Comm_size(MPI_COMM_WORLD, &num_tasks);
    #pragma omp parallel
    {
        #pragma omp single
        {
            int total_threads = omp_get_num_threads();
            mpi_cout("number of mpi_tasks " + to_string(num_tasks));
            mpi_cout("number of omp_threads " + to_string(total_threads));
        }
    }
    
    
    int numberMVprocesses=32;
    int numberLSprocesses=num_tasks - numberMVprocesses;
    mpi_cout("use " + to_string(numberLSprocesses)+ " for LocalStiffnessmatrices ");
    mpi_cout("use " + to_string(num_tasks - numberLSprocesses)+ " for MV ");


    double Linfty_old = 1.0;
    double L2_old = 1.0;
    double H1_old =1.0;

    double adaptive_eps=0.1;


    IndexDimension centerPoint;


    AdaptiveSparseGrid old_grid;
    old_grid.AddRecursiveSonsOfPoint(centerPoint,level_start);
    mpi_cout("fgv");
    mpi_cout("a=-10.0 c=1e+12");

    mpi_cout("const coeff");
    for (int level = level_start; level <8; level++)
    {


        AdaptiveSparseGrid grid;
        grid.copy_inner(old_grid);
        
        if(level>level_start)
        grid.completeDirichletGrid();






        MultiLevelAdaptiveSparseGrid mgrid(&grid);



        VectorSparseG u(grid), f_vec(grid), f_test(grid),fpu(grid);
        u=0.0;


        double val_u = 0.0;
        double val_f = 0.0;

        double a = -10.0;
        double b = 0.5;
        double c=1e+12;


      for (unsigned long i = 0; i < grid.getMaximalOccupiedSecondTable(); i++) {
            if(grid.getActiveTable()[i]) {
                IndexDimension I = grid.getIndexOfTable(i);
                double x[DimensionSparseGrid];
                for (int d = 0; d < DimensionSparseGrid; d++) x[d] = I.coordinate(d);

                double f2 = c*g(x)*f(x,b,a)*v(x);
       

                val_u = f2;


                double r2 = -1.0*c*laplacian_fgv(x,b,a);

                val_f = r2;


                u.setValue(i, val_u);
                f_vec.setValue(i, val_f);
                f_test.setValue(i, val_f);

     /*           double val_u = sin_func(I);
                double lapf = laplace_sin_func(I);
                double val_f = lapf;

                u.setValue(i, val_u);
                f_vec.setValue(i, val_f);
                f_test.setValue(i, val_f);
                fpu=f_vec+u;*/



            }

        }



        VectorSparseG cu(grid);

        MatrixVectorHomogen m(grid,mgrid,1,0);

        HelmHoltz helmHoltz(grid);
        Poisson stencilPoisson(grid);
        VectorSparseG prew(grid);
        prew = 0.0;
        

        
        calcPrewByNodal(prew,f_vec);


        

        //VariableCoefficientMass stencilVarCoeff(grid);

        HelmHoltz stencilVarCoeff(grid);
        //ConstantCoefficientMass stencilVarCoeff(grid);
        //StencilSGpp<double (*)(double *)> stencilVarCoeff(grid, &var_coeff, level+1,MonteCarloFixed);
        //StencilMC<double (*)(double *)> stencilVarCoeff(grid,&var_coeff,1);





        LocalStiffnessMatricesDynamicDistribution localStiffnessMatrices_VarCoeff(grid, stencilVarCoeff,numberLSprocesses);



        cu = 0.0;
        prew=0.0;



        calcPrewByNodal(prew,u);

        m.multiplication(prew,cu,localStiffnessMatrices_VarCoeff);




        prew = 0.0;


        calcPrewByNodal(prew,f_test);
        f_test=0.0;
        m.multiplication(prew,f_test,helmHoltz);



        f_vec = f_test+cu;


        int iterations;
        prew = 0.0;

        double time_p;

        localStiffnessMatrices_VarCoeff.addStencil(stencilPoisson);
               
        //ADD<Poisson,HelmHoltz> stencil(stencilPoisson,stencilVarCoeff,grid);


        CG::solveHomogen(1e-15, prew, f_vec, &iterations, u, m, localStiffnessMatrices_VarCoeff, &time_p);




        time_p=0.0;


        grid.WorkOnHangingNodes=false;

        VectorSparseG w(grid),uSolution(grid),d(grid);
        w=0.0;
        calcNodalByPrew(prew, w);
        uSolution = w;


        d = u - uSolution;
        double linfty= L_infty(d);


        L2 L2_(grid,mgrid);
        double l2=L2_.getValue(d);

        
        H1 h1(grid,mgrid);
        double h1_ = h1.getValue(d);
        h1_ =l2+h1_;


        old_grid.clear();
        f_test=u;

       
        
        int rank=0;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
          if(rank ==0){
              cout << level << " " << grid.getDOFS() << "  " << linfty << " " << Linfty_old/linfty << "  " <<  l2 << " " << L2_old/l2 <<   "    " <<  h1_ << " " <<H1_old/h1_<< "  " << to_string(iterations) << " ";
          }

       
        bool changed= AdaptiveRefinement(grid, old_grid, uSolution, adaptive_eps);

        while(!changed) {
            adaptive_eps*=0.1;
            changed = AdaptiveRefinement(grid, old_grid, uSolution, adaptive_eps);

        }

        if(rank ==0) cout << adaptive_eps <<  endl;
        Linfty_old = linfty;
        L2_old = l2;
        H1_old=h1_;


/*
        double condition1 = condition(100,grid,mgrid,true);
        cout <<level << "  " << condition1 << endl;
*/

        prew=0.0;
        u=0.0;
    }
#ifdef MY_MPI_ON
    MPI_Finalize();
#endif
    return 0;


}