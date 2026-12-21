#include <iomanip>
#include "source/sparseEXPDE.h"



int main(int argc, char **argv) {
   AdaptiveSparseGrid dGrid;
   IndexDimension centerPoint;
   dGrid.AddRecursiveSonsOfPoint(centerPoint,1);
   dGrid.AddPoint(centerPoint.rightSon(0).rightSon(0).leftSon(1).leftSon(1));



    dGrid.PrintActiveHanging(5);


    dGrid.completeDirichletGrid();
    dGrid.Print_gnu("../results/grid.gnu");


    dGrid.PrintActiveHanging(5);

    //dGrid.PrintActiveHanging(4);


    MultiLevelAdaptiveSparseGrid MdGrid(&dGrid);




    checkgrid_dirichlet(dGrid,MdGrid);



    //checkgrid(dGrid,MdGrid);

}