// ------------------------------------------------------------
// easy grid operations like create grid, add point, create coordinates etc.
//
// ------------------------------------------------------------

#include <iostream>
#include <fstream>
#include <math.h>
#include <stdio.h>
//test NOW
using namespace std;

#include "source/sparseEXPDE.h"


int main(int argc, char **argv) {


    //1. Gitter generieren
    AdaptiveSparseGrid grid;

    //AdaptivePrewaveletSparseGrid grid;

    IndexDimension centerPoint;

    grid.AddPoint(centerPoint);
    grid.AddPoint(centerPoint.leftSon(0));

    grid.AddRecursiveSonsOfPoint(centerPoint, 2);
    grid.completeGrid();


    grid.PrintActiveHanging(3);


    // Werte auf Gitter
    Coordinate X(grid, 0);
    Coordinate Y(grid, 1);


    VectorSparseG u(grid);

    //  u = 2.0;

    IteratorObject inner;
    u = X * Y | inner;

    u.PrintDouble(4);


    ListOfDepthOrderedSubgrids orderedSubgrids(grid);

    std::cout << " Liste aller Punkte: " << std::endl;
    std::cout << " ~~~~~~~~~~~~~~~~~ " << std::endl;

    ListOfDepthOrderedSubgrids::iterator iterSubgrids(orderedSubgrids);
    do {
        Depth T = iterSubgrids.getSubgrid()->getT();
        std::cout << " mit Tiefe: ";
        T.Print();
        std::cout << std::endl;
        std::cout << " ----------------- " << std::endl;

        SubgridFixedDepth::iterator iterPoints(*iterSubgrids.getSubgrid());
        do {
            iterPoints.getPoint().PrintCoord();
            std::cout << std::endl;
        } while (iterPoints.next());

        std::cout << std::endl;

    } while (iterSubgrids.previous());


    std::cout << " Liste der inneren Punkte: " << std::endl;
    std::cout << " ~~~~~~~~~~~~~~~~~~~~~~~~~~~ " << std::endl;
    Depth Tcenter(1);
    Tcenter.set(1, 0);
    Tcenter.set(2, 1);

    iterSubgrids.gotoEnd();
    do {
        Depth T = iterSubgrids.getSubgrid()->getT();
        if (Tcenter == T) {
            std::cout << " mit Tiefe: ";
            T.Print();
            std::cout << std::endl;
            std::cout << " ----------------- " << std::endl;

            SubgridFixedDepth::iterator iterPoints(*iterSubgrids.getSubgrid());
            do {
                iterPoints.getPoint().PrintCoord();
                std::cout << std::endl;
            } while (iterPoints.next());

            std::cout << std::endl;
        }
    } while (iterSubgrids.previous());


}
