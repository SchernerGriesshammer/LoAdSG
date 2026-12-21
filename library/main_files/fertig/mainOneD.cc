// ------------------------------------------------------------
// one dimensional grid - tests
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
    assert(DimensionSparseGrid<2);
    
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
  cout << " testLeft: " << testLeft.coordinate() << endl;
  
  IndexOneD testRight(endUnitInterval); 
  cout << " testRight: " << testRight.coordinate() << endl;
    */
  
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

 
  
  cout << " Ende! " << endl;
}


