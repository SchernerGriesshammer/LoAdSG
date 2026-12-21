// ------------------------------------------------------------
// Test: local tensorproduct grid
//
// ------------------------------------------------------------



//test NOW
using namespace std;

#include "source/sparseEXPDE.h"


int main(int argc, char **argv) {

    AdaptiveSparseGrid grid;

    IndexDimension centerPoint;
    grid.AddRecursiveSonsOfPoint(centerPoint, 2);

    grid.CompleteToLocalTensorProductGrid2();


    grid.PrintActiveHanging(3);

    VectorSparseG u(grid);
    VectorSparseG u_test(grid);
    VectorSparseG prew(grid);
    VectorSparseG prew_test(grid);


    ListOfDepthOrderedSubgrids subgrids(grid);
    Coordinate X(grid, 0);
    Coordinate Y(grid, 1);

    ListOfDepthOrderedSubgrids::iterator iter(subgrids);

    prew = 1.0;
    iter.gotoEnd();
    Depth zero_depth(0);
    // T>0
    do {
        Depth T = iter.getSubgrid()->getT();
        if (!(T > zero_depth))
            prew = 0.0 | *iter.getSubgrid();

    } while (iter.previous());


    VectorSparseG d(grid);
    VectorSparseG vergleich(grid);
    vergleich = prew;

    // use CalcUbyPrew for Dirichlet Prewavelets
    CalcUbyPrew_Neumann(prew, u);
    prew = 0;
    CalcPrew_inhomogen(prew, u);

    prew.PrintDouble(4);

    d = prew - vergleich;

    cout << L_infty(d) << endl;


}
