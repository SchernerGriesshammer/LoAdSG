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
        //val =t*t;
        sum+=t*t;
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

double f2D(double x, double y, double a, double b) {
    double exp_part = exp(a * ((x - b) * (x - b) + (y - b) * (y - b)));
    double poly_part = pow(x, 3) * pow(x - 1.0, 3) * pow(y, 3) * pow(y - 1.0, 3);
    return exp_part * poly_part;
}

double f02D(double x, double y) {
    double powx_3=x*x*x;
    double powy_3=y*y*y;
    double powxmin1_3 =(x-1.0)*(x-1.0)*(x-1.0);
    double powymin1_3 =(y-1.0)*(y-1.0)*(y-1.0);
    double poly_part = powx_3 * powxmin1_3 *powy_3 * powymin1_3;
    return poly_part;
}

double laplacian02D(double x, double y) {

    double powx_3=x*x*x;
    double powx_2=x*x;
    double powx_4=x*x*x*x;
    double powy_3=y*y*y;
    double powy_4=y*y*y*y;
    double powy_2=y*y;
    double powxmin1_3 =(x-1.0)*(x-1.0)*(x-1.0);
    double powymin1_3 =(y-1.0)*(y-1.0)*(y-1.0);
    double powymin1_2 =(y-1.0)*(y-1.0);

    double term1 = powymin1_2 * powy_2;
    double term2 = -5.0 * x * powymin1_2 *  powy_2;
    double term3 = -2.0 * powx_3 * (1.0 - 5.0 * y + 5.0 * powy_2);
    double term4 = powx_4 * (1.0 - 5.0 * y + 5.0 * powy_2);
    double term5 = powx_2 * (1.0 - 5.0 * y + 10.0 *  powy_2 - 10.0 *  powy_3 + 5.0 * powy_4);

    double result = 6.0 * (x - 1.0) * x * (y - 1.0) * y * (term1 + term2 + term3 + term4 + term5);

    return result;
}

double laplacian2D(double x, double y, double a, double b) {
    double term1 = 2.0 * a * a * pow(x - 1.0, 2) * pow(x - 0.5, 2) * x * x * pow(y - 1.0, 2) * y * y;
    double term2 = 2.0 * a * a * pow(x - 1.0, 2) * x * x * pow(y - 1.0, 2) * pow(y - 0.5, 2) * y * y;
    double term3 = 2.0 * a * pow(x - 1.0, 2) * x * x * pow(y - 1.0, 2) * y * y;
    double term4 = 6.0 * a * (x - 1.0) * (x - 0.5) * x * x * pow(y - 1.0, 2) * y * y;
    double term5 = 6.0 * a * pow(x - 1.0, 2) * x * x * (y - 1.0) * (y - 0.5) * y * y;
    double term6 = 6.0 * a * pow(x - 1.0, 2) * x * x * pow(y - 1.0, 2) * (y - 0.5) * y;
    double term7 = 6.0 * a * pow(x - 1.0, 2) * (x - 0.5) * x * pow(y - 1.0, 2) * y * y;
    double term8 = 3.0 * pow(x - 1.0, 2) * x * x * y * y;
    double term9 = 3.0 * x * x * pow(y - 1.0, 2) * y * y;
    double term10 = 3.0 * pow(x - 1.0, 2) * x * x * pow(y - 1.0, 2);
    double term11 = 9.0 * pow(x - 1.0, 2) * x * x * (y - 1.0) * y;
    double term12 = 9.0 * (x - 1.0) * x * pow(y - 1.0, 2) * y * y;
    double term13 = 3.0 * pow(x - 1.0, 2) * pow(y - 1.0, 2) * y * y;

    double exp_part = exp(a * (pow(x - 0.5, 2) + pow(y - 0.5, 2)));

    double result = 2.0 * (x - 1.0) * x * (y - 1.0) * y * exp_part *
                    (term1 + term2 + term3 + term4 + term5 + term6 + term7 + term8 + term9 + term10 + term11 + term12 + term13);

    return result;
    }

    double f3D(double x, double y,double z, double a){
        double exp_part = exp(a * ((x - 0.5) * (x - 0.5) + (y - 0.5) * (y - 0.5) + (z - 0.5) * (z - 0.5)));
        double poly_part = pow(x, 3) * pow(x - 1.0, 3) * pow(y, 3) * pow(y - 1.0, 3) * pow(z, 3) * pow(z - 1.0, 3);
        return 100.0 * exp_part * poly_part;
}
    double laplacian3D(double x, double y, double z){
        double exp_part = exp(-10.0 * (x * x - x + y * y - y + z * z - z + 0.75));
        double poly_part =
                3.0 * pow(x - 1.0, 2) * pow(x, 2) * pow(y - 1.0, 2) * pow(y, 2) * pow(z, 2) +
                3.0 * pow(x - 1.0, 2) * pow(x, 2) * pow(y, 2) * pow(z - 1.0, 2) * pow(z, 2) -
                30.0 * pow(x - 1.0, 2) * pow(x, 2) * pow(y - 1.0, 2) * pow(y, 2) * pow(z - 1.0, 2) * pow(z, 2) +
                200.0 * pow(x - 1.0, 2) * pow(x - 0.5, 2) * pow(x, 2) * pow(y - 1.0, 2) * pow(y, 2) * pow(z - 1.0, 2) * pow(z, 2) -
                60.0 * (x - 1.0) * (x - 0.5) * pow(x, 2) * pow(y - 1.0, 2) * pow(y, 2) * pow(z - 1.0, 2) * pow(z, 2) +
                3.0 * pow(x, 2) * pow(y - 1.0, 2) * pow(y, 2) * pow(z - 1.0, 2) * pow(z, 2) +
                200.0 * pow(x - 1.0, 2) * pow(x, 2) * pow(y - 1.0, 2) * pow(y - 0.5, 2) * pow(y, 2) * pow(z - 1.0, 2) * pow(z, 2) -
                60.0 * pow(x - 1.0, 2) * pow(x, 2) * (y - 1.0) * (y - 0.5) * pow(y, 2) * pow(z - 1.0, 2) * pow(z, 2) +
                200.0 * pow(x - 1.0, 2) * pow(x, 2) * pow(y - 1.0, 2) * pow(y, 2) * pow(z - 1.0, 2) * pow(z - 0.5, 2) * pow(z, 2) -
                60.0 * pow(x - 1.0, 2) * pow(x, 2) * pow(y - 1.0, 2) * pow(y, 2) * (z - 1.0) * (z - 0.5) * pow(z, 2) +
                3.0 * pow(x - 1.0, 2) * pow(x, 2) * pow(y - 1.0, 2) * pow(y, 2) * pow(z - 1.0, 2) +
                9.0 * pow(x - 1.0, 2) * pow(x, 2) * pow(y - 1.0, 2) * pow(y, 2) * (z - 1.0) * z -
                60.0 * pow(x - 1.0, 2) * pow(x, 2) * pow(y - 1.0, 2) * pow(y, 2) * pow(z - 1.0, 2) * (z - 0.5) * z +
                9.0 * pow(x - 1.0, 2) * pow(x, 2) * (y - 1.0) * y * pow(z - 1.0, 2) * pow(z, 2) -
                60.0 * pow(x - 1.0, 2) * pow(x, 2) * pow(y - 1.0, 2) * (y - 0.5) * y * pow(z - 1.0, 2) * pow(z, 2) +
                3.0 * pow(x - 1.0, 2) * pow(x, 2) * pow(y - 1.0, 2) * pow(z - 1.0, 2) * pow(z, 2) +
                3.0 * pow(x - 1.0, 2) * pow(y - 1.0, 2) * pow(y, 2) * pow(z - 1.0, 2) * pow(z, 2) +
                9.0 * (x - 1.0) * x * pow(y - 1.0, 2) * pow(y, 2) * pow(z - 1.0, 2) * pow(z, 2) -
                60.0 * pow(x - 1.0, 2) * (x - 0.5) * x * pow(y - 1.0, 2) * pow(y, 2) * pow(z - 1.0, 2) * pow(z, 2);
        return 200.0 * (x - 1.0) * x * (y - 1.0) * y * (z - 1.0) * z * exp_part * poly_part;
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

    int level_start=5;

    double adaptivity_coeff=0.1;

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
    double Linfty_old2 = 1.0;
    double L2_old = 1.0;
    double H1_old =1.0;
    string st = "Level \t Max |T| \t Level theo \t tdofs \t hangingnodes \t  L_infty(usolution-uexact) \t L_infty_old/L_infty \t cg-iterations\tmultilevel nodes| TIME: total \t setup \t LS \t MV-Multiplication \t precond \tCG " ;


    mpi_cout(st);
    // Start measuring time
    struct timeval begin, end;

    // Start measuring time
    struct timeval begin_total,mitte_total, end_total;
    IndexDimension centerPoint;


    AdaptiveSparseGrid old_grid;
    old_grid.AddRecursiveSonsOfPoint(centerPoint,level_start);


    for (int level = level_start; level <11; level++)
    {
        gettimeofday(&begin_total, 0);

        AdaptiveSparseGrid grid;
        grid.copy_inner(old_grid);
        
        //if(level>level_start)
        //grid.completeDirichletGrid_NEU();




        DepthList depthList(grid);
        depthList.sortFineToCoarse();



        st =std::to_string(level);


        st += "\t"+std::to_string(depthList.getMaxLOne());
        st += "\t"+std::to_string(depthList.getMaxLOne()-DimensionSparseGrid+1);



        MultiLevelAdaptiveSparseGrid mgrid(&grid);



        VectorSparseG u(grid), f_vec(grid), f_test(grid);
        u=0.0;


        double val_u = 0.0;
        double val_f = 0.0;

        double a = -100.0;
        double b = 0.5;
        double c=1e+10;


      for (unsigned long i = 0; i < grid.getMaximalOccupiedSecondTable(); i++) {
            if(grid.getActiveTable()[i]) {
                IndexDimension I = grid.getIndexOfTable(i);
                double x[DimensionSparseGrid];
                for (int d = 0; d < DimensionSparseGrid; d++) x[d] = I.coordinate(d);

                double f2 = c*g(x)*f(x,b,a);
       

                val_u = f2;


                double r2 = -1.0*c*laplacian_fg(x,b,a);

                val_f = r2;


                u.setValue(i, val_u);
                f_vec.setValue(i, val_f);
                f_test.setValue(i, val_f);


            }

        }



        VectorSparseG cu(grid);

        MatrixVectorHomogen m(grid,mgrid,1,0);

        HelmHoltz helmHoltz(grid);
        Poisson stencilPoisson(grid);
        VectorSparseG prew(grid);
        prew = 0.0;
        
                MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&end_total, 0);
        double seconds = end_total.tv_sec - begin_total.tv_sec;
        double microseconds = end_total.tv_usec - begin_total.tv_usec;
        double duration_total = seconds + microseconds*1e-6;

        mpi_cout("time setup 1:" + to_string(duration_total));
        
                gettimeofday(&begin, 0);
        
        
        calcPrewByNodal(prew,f_vec);

        MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&end_total, 0);
         seconds = end_total.tv_sec - begin_total.tv_sec;
        microseconds = end_total.tv_usec - begin_total.tv_usec;
        duration_total = seconds + microseconds*1e-6;

        mpi_cout("time prew:" + to_string(duration_total));
        
                gettimeofday(&begin, 0);
        //VariableCoefficientMass stencilVarCoeff(grid);

        HelmHoltz stencilVarCoeff(grid);
        //StencilSGpp<double (*)(double *)> stencilVarCoeff(grid, &var_coeff, level+1,MonteCarloFixed);
        //StencilMC<double (*)(double *)> stencilVarCoeff(grid,&var_coeff);



        //MPI_Barrier(MPI_COMM_WORLD);

        LocalStiffnessMatricesDynamicDistribution localStiffnessMatrices_VarCoeff(grid, stencilVarCoeff,numberLSprocesses);
        MPI_Barrier(MPI_COMM_WORLD);
      
   
      
        


        //LocalStiffnessMatricesDynamicDistribution localStiffnessMatrices_Poisson(grid,stencilPoisson,numberLSprocesses);





        gettimeofday(&begin, 0);
        cu = 0.0;
        prew=0.0;



        calcPrewByNodal(prew,u);
       

        m.multiplication(prew,cu,localStiffnessMatrices_VarCoeff);
        MPI_Barrier(MPI_COMM_WORLD);

        prew = 0.0;


        calcPrewByNodal(prew,f_test);
        f_test=0.0;
        m.multiplication(prew,f_test,helmHoltz);



        f_vec = f_test+cu;






        int iterations;
        prew = 0.0;

        double time_p;

   
        MPI_Barrier(MPI_COMM_WORLD);
        //LocalStiffnessMatricesFixedDistribution localStiffnessMatrices_Poisson(grid,stencilPoisson,numberLSprocesses,localStiffnessMatrices_VarCoeff.getDistributedDepthsHashtable());
       // localStiffnessMatrices_Poisson+=localStiffnessMatrices_VarCoeff;
        
        localStiffnessMatrices_VarCoeff.addStencil(stencilPoisson);
               
               MPI_Barrier(MPI_COMM_WORLD);

  
  MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&end_total, 0);
        seconds = end_total.tv_sec - begin_total.tv_sec;
        microseconds = end_total.tv_usec - begin_total.tv_usec;
        duration_total = seconds + microseconds*1e-6;

        mpi_cout("time setup2:" + to_string(duration_total));
     gettimeofday(&begin_total, 0);

        prew = 0.0;



        time_p=0.0;


        CG::solveHomogen(1e-10, prew, f_vec, &iterations, u, m,localStiffnessMatrices_VarCoeff, &time_p);
        
  
  MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&end_total, 0);
        seconds = end_total.tv_sec - begin_total.tv_sec;
        microseconds = end_total.tv_usec - begin_total.tv_usec;
        duration_total = seconds + microseconds*1e-6;

        mpi_cout("time cg:" + to_string(duration_total));
     gettimeofday(&begin_total, 0); 

        MPI_Barrier(MPI_COMM_WORLD);
      

    

        grid.WorkOnHangingNodes=false;

        VectorSparseG w(grid),uSolution(grid),d(grid);
        w=0.0;
        calcNodalByPrew(prew, w);
        uSolution = w;



  MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&end_total, 0);
        seconds = end_total.tv_sec - begin_total.tv_sec;
        microseconds = end_total.tv_usec - begin_total.tv_usec;
       duration_total = seconds + microseconds*1e-6;

        mpi_cout("time calcNodal:" + to_string(duration_total));
     gettimeofday(&begin_total, 0); 
     


        d = u - uSolution;

        double linfty= L_infty(d);
        
          MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&end_total, 0);
        seconds = end_total.tv_sec - begin_total.tv_sec;
        microseconds = end_total.tv_usec - begin_total.tv_usec;
      duration_total = seconds + microseconds*1e-6;

        mpi_cout("time Linfty" + to_string(duration_total));
     gettimeofday(&begin_total, 0); 
        
        L2 L2_(grid,mgrid);
        double l2=L2_.getValue(d);
        
          MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&end_total, 0);
        seconds = end_total.tv_sec - begin_total.tv_sec;
        microseconds = end_total.tv_usec - begin_total.tv_usec;
        duration_total = seconds + microseconds*1e-6;

        mpi_cout("time L2:" + to_string(duration_total));
     gettimeofday(&begin_total, 0); 

        H1 h1(grid,mgrid);
        double h1_ = h1.getValue(d);
        h1_ =l2+h1_;
          MPI_Barrier(MPI_COMM_WORLD);
        gettimeofday(&end_total, 0);
        seconds = end_total.tv_sec - begin_total.tv_sec;
        microseconds = end_total.tv_usec - begin_total.tv_usec;
        duration_total = seconds + microseconds*1e-6;

        mpi_cout("time H1:" + to_string(duration_total));
     gettimeofday(&begin_total, 0); 
        
        //mpi_cout(to_string(level)+ "   " + to_string(grid.getDOFS())+ " "+ to_string(linfty)+ " "+ to_string(Linfty_old/linfty)+" "+ to_string(l2)+ " "+ to_string(L2_old/l2)+ " "+ to_string(h1_)+ " "+ to_string(H1_old/h1_)+ " "+  to_string(iterations));





        st += "\t"+ to_string(grid.getDOFS())+"\t"+ to_string(grid.getHangingNodes())+ "\t"+ to_string(l2)+"\t"+ to_string(L2_old/l2) +"\t"+
                to_string(iterations) ;
        st += "\t"+ to_string(mgrid.getDOFS());



      /*  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        if(rank ==0){
            cout << level << " " << grid.getDOFS() << "  " << c << "  " <<  l2 << " " << L2_old/l2 <<   "    " <<  linfty << " " << Linfty_old/linfty<<   endl;
        }*/
        //mpi_cout(st);
        //AdaptiveRefinement(grid,uSolution,adaptivity_coeff);
        //grid.AddRecursiveSonsOfPoint(centerPoint,level);



        old_grid.clear();
        f_test=u;

         //adaptivity_coeff = pow(4.0,-level)*0.01;
       //if(level%2==0) adaptivity_coeff*=0.1;
       //bool changed1 =AdaptiveRefinement(grid,old_grid,uSolution, adaptivity_coeff);
        
        
        
          //AdaptiveRefinementEnergy(old_grid,prew,adaptivity_coeff); 

        //adaptivity_coeff =0.1*adaptivity_coeff;
        
        /*if(!changed1){
            adaptivity_coeff =0.1*adaptivity_coeff;
            changed1=AdaptiveRefinement(grid,old_grid,uSolution, adaptivity_coeff);         
        }*/
       old_grid.AddRecursiveSonsOfPoint(centerPoint,level+1);
       // mpi_cout(to_string(level)+ "   " + to_string(grid.getDOFS())+ " "+ to_string(linfty)+ " "+ to_string(Linfty_old/linfty)+" "+ to_string(l2)+ " "+ to_string(L2_old/l2)+ " "+ to_string(h1_)+ " "+ to_string(H1_old/h1_)+ " "+  to_string(iterations));
       int rank=0;
       MPI_Comm_rank(MPI_COMM_WORLD, &rank);
          if(rank ==0){
              cout << level << " " << grid.getDOFS() << "  " << linfty << " " << Linfty_old/linfty << "  " <<  l2 << " " << L2_old/l2 <<   "    " <<  h1_ << " " <<H1_old/h1_<< "  " << to_string(iterations) << " " << adaptivity_coeff <<  endl;
          }
        //bool changed2 = AdaptiveRefinement(grid,old_grid,uSolution,0.0001);
        //cout << adaptivity_coeff << endl;

       
        



        Linfty_old = linfty;
        L2_old = l2;
        H1_old=h1_;


        //MPI_Barrier(MPI_COMM_WORLD);

    }
#ifdef MY_MPI_ON
    MPI_Finalize();
#endif
    return 0;


}