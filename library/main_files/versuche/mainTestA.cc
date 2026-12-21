// ------------------------------------------------------------
// main.cc
//
// ------------------------------------------------------------

#include <iostream>
#include <fstream>

//test NOW
using namespace std;

#include "source/sparseEXPDE.h"

//test NOW
//using namespace std;



int main(int argc, char** argv) {
  cout.precision(10);
  cout.setf(std::ios::fixed,std::ios::floatfield);

  std::ifstream PARAMETER;
  int n;


  PARAMETER.open("para.dat",std::ios::in);
  PARAMETER >> n;
  PARAMETER.close();

  cout << "\n Test size array n \n";
  cout << "\n Size of data: " << n << endl;

/*  
  IndexOneD testLeft(startUnitInterval); 
  // IndexOneD testLeft(centerUnitInterval);   
  cout << " testLeft: "  << testLeft.coordinate() << endl;
  cout << " testRight: " << testLeft.nextRight(3).coordinate() << endl;
*/
  
  //IndexOneD testRight(endUnitInterval); 
  //cout << " testRight: " << testRight.coordinate() << endl;
    
  /*
  IndexOneD testMiddle(centerUnitInterval); 
  cout << " testMiddle: " << testMiddle.coordinate() << endl;
  
  IndexOneD testSonL(centerUnitInterval); 
  cout << " testSonL: " << testSonL.leftSon().coordinate() << endl;
  

  IndexOneD testPoint(centerUnitInterval); 
//  IndexOneD testPointB(testPoint.rightSon().rightSon());
  IndexOneD testPointB(testPoint.rightSon().leftSon());
//  IndexOneD testPointB(centerUnitInterval);
  
  int levelNext = 4;
  cout << " point: " << testPointB.coordinate() << endl;
  cout << " levelNext: " <<   levelNext << endl;
  cout << " test rechts next: " << testPointB.nextRight(levelNext).coordinate() << endl;
  cout << " test links  next: " << testPointB.nextLeft(levelNext).coordinate() << endl;
 
  cout << " Tiefe : " << testPointB.depth() << endl;
*/
  
  IndexDimension centerPoint;
  
  AdaptiveSparseGrid adaptiveSGrid;

  adaptiveSGrid.AddPoint(centerPoint);

  
  adaptiveSGrid.AddRecursiveSonsOfPoint(centerPoint,1);

  
  adaptiveSGrid.AddPoint(centerPoint.leftSon(0).rightSon(0).rightSon(1).leftSon(1));

  adaptiveSGrid.completeWithBoundary();
  
  
  
  VectorSparseG a(adaptiveSGrid);
  VectorSparseG b(adaptiveSGrid);
  VectorSparseG c(adaptiveSGrid);
  
  Coordinate X (adaptiveSGrid, 0);
  Coordinate Y (adaptiveSGrid, 1);
  
//  a = X * 2.0;
  a = 1.0;
  b = 2.0;
  
  c = a + b;
  
  //LevelObject
  //c = a + b | LevelObject;
    
  cout << " L_infty: " << L_infty(c) << endl;
  
  IterationDepth Tiefe(2);
  Tiefe.set(3,1);
//  Tiefe.setIterateOnlyDeep(false);
  //Tiefe.setIterateOnlyDeep(0,false);
  Tiefe.setIterateOnlyDeep(0,true);  
  Tiefe.setIterateOnlyDeep(1,false);
  //Tiefe.setIterateOnlyDeep(1,true);
  
  c = a | Tiefe;
  
  c.PrintIntTwoD(3);
  
  /*
  for(int d=0;d<DimensionSparseGrid;++d) {
      adaptiveSGrid.AddPoint(centerPoint.leftSon(d));
      adaptiveSGrid.AddPoint(centerPoint.rightSon(d));      
  }
  */
  
  
  //adaptiveSGrid.PrintTest();
  ofstream Datei;
  Datei.open("printGrid.gnu",std::ios :: out);
  adaptiveSGrid.Print_gnu(Datei);
  Datei.close();
  
  //adaptiveSGrid.PrintMax(3,1);

  
  cout << " Ende! " << endl;
}


