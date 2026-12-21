}
// ------------------------------------------------------------
// Test: Calculation of hierachical basis coefficients
//
// ------------------------------------------------------------

#include <iostream>
#include <fstream>
#include <math.h>
#include <stdio.h> 
//test NOW
using namespace std;

#include "source/sparseEXPDE.h"

// Teste Berechnung hierarchische - nodale Basis

int main(int argc, char** argv) {

    // Gitter generieren
    AdaptiveSparseGrid grid;

    IndexDimension centerPoint;
    grid.AddRecursiveSonsOfPoint(centerPoint,2);
    grid.AddPoint(centerPoint.leftSon(0).leftSon(0).leftSon(1).leftSon(1));
    grid.AddPoint(centerPoint.rightSon(0).rightSon(0).rightSon(1).rightSon(1));
    grid.AddPoint(centerPoint.rightSon(0).rightSon(0).leftSon(1).leftSon(1));

    grid.completeGrid();

    // Vektoren generieren
    VectorSparseG nodal(grid);
    VectorSparseG nodal_test(grid);
    VectorSparseG hier(grid);
    VectorSparseG hier_test(grid);

    Coordinate X(grid,0);
    Coordinate Y(grid,1);


    IteratorObject inner;
    nodal = X*Y*Y*+2.0+X | inner;

    //alte Berechnung hierarchische Basis
    SparseGridOperation::calcHier(hier,nodal);


    //neue Berechnung
    ListOfDepthOrderedSubgrids orderedSubgrids(grid);
    ListOfDepthOrderedSubgrids::iterator iterSubgrids(orderedSubgrids);

    hier_test = nodal;
    for(int d=0; d<DimensionSparseGrid; ++d) {
        ShiftOperator Links( d, Left);
        ShiftOperator Rechts(d, Right);

        iterSubgrids.gotoEnd();
        do {
            Depth T = iterSubgrids.getSubgrid()->getT();
            if(T.at(d)!=0) {
                hier_test = hier_test - 0.5 *(Links(hier_test) + Rechts(hier_test)) | *iterSubgrids.getSubgrid();
            }
        } while(iterSubgrids.previous());
    }

    // Rückrechnung von nodalen Werten mit altem Code
    nodal_test = 0.0;
    SparseGridOperation::calcU(hier_test,nodal_test);
    VectorSparseG d(grid);




    // Differenz
    d = nodal - nodal_test;

    nodal.PrintDouble(4);
    nodal_test.PrintDouble(4);
    d.PrintDouble(4);
    cout << L_infty(d) << endl;


    cout << "Ende!" << endl;


}
