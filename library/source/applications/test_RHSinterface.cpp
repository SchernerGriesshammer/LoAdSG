//
// Created by to35jepo on 11/16/22.
//

#include "../sparseEXPDE.h"
#include "../iterator/depthIterator.h"
//#define testNOW
//#define goolePerf
#include <string>
#include <ctime>
#include <iomanip>

double f(IndexDimension I) {


    double x =I.coordinate(0);
    double y =I.coordinate(1);
    return sin(0.5 * atan2(y,x - 0.5)) * sqrt(sqrt((x - 0.5) * (x - 0.5) + y * y));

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
    int rank = 0;
#ifdef MY_MPI_ON
    MPI_Init(&argc,&argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif

   AdaptiveSparseGrid grid;
   IndexDimension centerPoint;

   grid.AddRecursiveSonsOfPoint(centerPoint,4);
   MultiLevelAdaptiveSparseGrid mgrid;
   mgrid.createbysparsegrid(&grid);

    AdaptiveSparseGrid ngrid;
    ngrid.copy(grid);
    ngrid.completeNeumannGrid();



    MatrixVectorHomogen m(grid,mgrid);

    PDE_Helmholtz_VariableCoeff pdeVariableCoeff(ngrid,grid,m);

    PDE_Helmholtz_VariableCoeff_interface pdeHelmholtzVariableCoeffInterface(ngrid,grid,m);

    VectorSparseG fhier(ngrid);
    VectorSparseG u0(ngrid);

    for(unsigned long j=0; j< ngrid.getMaximalOccupiedSecondTable(); j++) {
            IndexDimension I = ngrid.getIndexOfTable(j);
            Depth T(I);
            fhier.setValue(j,1.0);

        if(!(T>>0)){
            u0.setValue(j,1.0);
        }
    }





        VectorSparseG f1(grid),f2(grid);

        pdeVariableCoeff.SetUp(fhier,u0);
        f1= pdeVariableCoeff.getRHS();

        pdeHelmholtzVariableCoeffInterface.SetUp<double (*) (const std::array<double, DimensionSparseGrid>&)> (fhier,u0, var_coeff);
        f2= pdeHelmholtzVariableCoeffInterface.getRHS();

        f1 = f1-f2;
        cout << L_infty(f1) << endl;














#ifdef MY_MPI_ON
    MPI_Finalize();
#endif
    return 0;


}