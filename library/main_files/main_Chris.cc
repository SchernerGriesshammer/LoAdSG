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


int main(int argc, char** argv) {

    
    //1. Gitter generieren
    AdaptiveSparseGrid grid;
    
    //AdaptivePrewaveletSparseGrid grid;
    
    IndexDimension centerPoint;
    
    grid.AddPoint(centerPoint);
    grid.AddPoint(centerPoint.leftSon(0));
    
    grid.AddRecursiveSonsOfPoint(centerPoint,1);
    
    grid.CompleteToLocalTensorProductGrid();
    
//    grid.completeGrid();
    
    
    grid.PrintActiveHanging(3);
    
    
    // Werte auf Gitter
    Coordinate X(grid,0);
    Coordinate Y(grid,1);
    
    
    VectorSparseG u(grid);
    
  //  u = 2.0;
    
    IteratorObject inner;    
    u = X*Y | inner;
    
    ListOfDepthOrderedSubgrids orderedSubgrids(grid);


    
    ListOfDepthOrderedSubgrids::iterator iterSubgrids(orderedSubgrids);
    
    Depth Tcenter(1);    
    
    std::cout << " Liste aller Punkte: " <<std::endl; 
    std::cout << " ~~~~~~~~~~~~~~~~~ " <<std::endl;    
    do {
       Depth T = iterSubgrids.getSubgrid()->getT();
       std::cout << " mit Tiefe: "; T.Print(); std::cout << std::endl; 
       std::cout << " ----------------- " <<std::endl; 
      
      SubgridFixedDepth::iterator iterPoints(*iterSubgrids.getSubgrid());
      do {
	  iterPoints.getPoint().PrintCoord();
	  std::cout << std::endl;
      } while(iterPoints.next());
      
      std::cout << std::endl;
      
    } while(iterSubgrids.previous());
    
    
    std::cout << " Liste der inneren Punkte: " <<std::endl; 
    std::cout << " ~~~~~~~~~~~~~~~~~~~~~~~~~~~ " <<std::endl; 

    
    iterSubgrids.gotoEnd();
    do {
       Depth T = iterSubgrids.getSubgrid()->getT();
       if(Tcenter<=T) {
          std::cout << " mit Tiefe: "; T.Print(); std::cout << std::endl; 
          std::cout << " ----------------- " <<std::endl; 
      
         SubgridFixedDepth::iterator iterPoints(*iterSubgrids.getSubgrid());
         do {
	     iterPoints.getPoint().PrintCoord();
	     std::cout << std::endl;
         } while(iterPoints.next());
      
         std::cout << std::endl;
       }
    } while(iterSubgrids.previous());    

    
    std::cout << " Test Expression: " <<std::endl; 
    std::cout << " ~~~~~~~~~~~~~~~~~ " <<std::endl;     
    iterSubgrids.gotoEnd();
    do {
       u = u * 0.0 + 1.0 | *iterSubgrids.getSubgrid();

       Depth T = iterSubgrids.getSubgrid()->getT();
       if(Tcenter<=T) {
          u = 2.0 | *iterSubgrids.getSubgrid();      
       }
    } while(iterSubgrids.previous());       
    
    
    u.PrintDouble(4);   

    
    std::cout << " Test Hierachischer Überschuss: " <<std::endl; 
    std::cout << " ~~~~~~~~~~~~~~~~~ " <<std::endl;      
    
    u = X*(1.0-X)*Y*(1.0-Y) * 16.0;

    u.PrintDouble(4);   
    
    for(int d=0;d<DimensionSparseGrid;++d) {
        ShiftOperator Links( d, Left);
        ShiftOperator Rechts(d, Right);
      
        iterSubgrids.gotoEnd();
        do {
	   Depth T = iterSubgrids.getSubgrid()->getT();
	   if(T.at(d)!=0) {
              u = u - 0.5 *(Links(u) + Rechts(u)) | *iterSubgrids.getSubgrid();
	   }
        } while(iterSubgrids.previous());   
    }
    
    u.PrintDouble(4);     
}
