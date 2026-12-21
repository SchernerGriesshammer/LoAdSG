//
// Created by to35jepo on 11/16/22.
//

#include "source/sparseEXPDE.h"
#include "source/iterator/depthIterator.h"
//#define testNOW
//#define goolePerf
#include <string>





static double var_coeff( const std::array<double, DimensionSparseGrid>& x )
{
    double val = 1.0;
    for(size_t d= 0;d<DimensionSparseGrid; d++ ){
        double t = x.at(d);
        val *= (1-t*t);
    }
    return val;

}


int main(int argc, char **argv) {

    AdaptiveSparseGrid dirichlet_grid;
    IndexDimension I;
    dirichlet_grid.AddRecursiveSonsOfPoint(I,3);


    MultiLevelAdaptiveSparseGrid mgrid;
    mgrid.createbysparsegrid(&dirichlet_grid);
    MatrixVectorHomogen m(dirichlet_grid,mgrid);
    VariableCoefficientMass variableCoefficientMass(&dirichlet_grid);

    StencilInterface<double (*) (const std::array<double, DimensionSparseGrid>&)> stencilInterface(&dirichlet_grid,&var_coeff);

    VectorSparseG x(dirichlet_grid),Ax(dirichlet_grid), Ax_test(dirichlet_grid);

    x=1.0;
    m.multiplication(x,Ax,variableCoefficientMass);


    m.multiplication(x,Ax_test,stencilInterface);

    Ax = Ax-Ax_test;
    cout << L_infty(Ax) << endl;

    return  0;




}