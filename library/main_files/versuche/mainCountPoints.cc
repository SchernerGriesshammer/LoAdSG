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

int countTotal;
int countInner;
int countPauli;

double countFunction(double* coordPointer) {
  ++countTotal;  
  for(int d=0;d<DimensionSparseGrid;++d) {
      double coord = coordPointer[d];
      if(coord < 1.0e-8 ||  coord > 1.0 - 1.0e-8) return 0.0;
  }
  ++countInner;
  
  if(ABS(coordPointer[0]-coordPointer[3]) < 1.0e-8 &&
     ABS(coordPointer[1]-coordPointer[4]) < 1.0e-8 &&
     ABS(coordPointer[2]-coordPointer[5]) < 1.0e-8)  return 0.0;
  
   for(int d=0;d<DimensionSparseGrid;++d) 
       coordPointer[d] = coordPointer[d] - 0.5;
  
   int countSign = ((coordPointer[0]-coordPointer[3]) < 0.0) +
                   ((coordPointer[1]-coordPointer[4]) < 0.0) +
                   ((coordPointer[2]-coordPointer[5]) < 0.0)  ;
        		   
   if((countSign&1) == 1) return 0.0;
   
  ++countPauli;
   
  return 1.0;
}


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

  
  IndexDimension centerPoint;
  
  AdaptiveSparseGrid adaptiveSGrid;

  adaptiveSGrid.AddPoint(centerPoint);

  
  adaptiveSGrid.AddRecursiveSonsOfPoint(centerPoint,1);

  adaptiveSGrid.completeGrid();
  
 
  VectorSparseG a(adaptiveSGrid);
  Function_Coord countPoints(countFunction);
  
//  a = X * 2.0;
  countTotal = 0;
  countInner = 0;
  countPauli = 0;
  
  a = countPoints;
  
  cout << " Tiefe: " << n 
       << " Anzahl total: " << countTotal 
       << " Anzahl inner: " << countInner 
       << " Anzahl Pauli: " << countPauli
       << " Anzahl ActiveNodes:" << adaptiveSGrid.getNumberOfActiveNodes() << endl;
  /*
  //adaptiveSGrid.PrintTest();
  ofstream Datei;
  Datei.open("printGrid.gnu",std::ios :: out);
  adaptiveSGrid.Print_gnu(Datei);
  Datei.close();
  */
  //adaptiveSGrid.PrintMax(3,1);

  
  cout << " Ende! " << endl;
}


