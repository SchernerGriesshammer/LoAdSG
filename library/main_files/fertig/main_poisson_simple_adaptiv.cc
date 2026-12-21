// ------------------------------------------------------------
// main.cc
//
// ------------------------------------------------------------

#include <iostream>
#include <fstream>
#include <math.h>
#include <stdio.h> 
//test NOW
using namespace std;

#include "source/sparseEXPDE.h"

//test NOW
//using namespace std;

///////////////////////////////////////////////////////////////////
// Content: solve poisson and adaptive refinement
// 1) transformation hierarchical basis <--> nodal basis
// 2) Matrix vector multiplication
// 3) cg
// 4) main
///////////////////////////////////////////////////////////////////


///////////////////////////////////////////////////////////////////
// 1) transformation hierarchical basis <--> nodal basis
///////////////////////////////////////////////////////////////////

 // SGalgorithms.h

////////////////////////////////////////////////////////////////////

bool adaptiveRefinement(AdaptiveSparseGrid& adaptiveSGrid, VectorSparseG& hier, double adaptiveEPS, int depth){
            unsigned long endindex = adaptiveSGrid.getMaximalOccupiedSecondTable();
            dataInteger* secondtable = adaptiveSGrid.getSecondTable();
            bool* checktable = adaptiveSGrid.getCheckedTable();
            IndexDimension I;
            bool changed = false;
            //double adaptiveEPS = 0.5;
            for (int i = 0; i <= endindex; i++){
                if (secondtable[i] != 0 && checktable[i]==false){
                    I = adaptiveSGrid.getIndexOfTable(i);
                    adaptiveSGrid.setChecked(i);
                    if( ABS(hier.getValue(i,I)) >= adaptiveEPS && I.isNotAtBoundary()){
                        unsigned long int k;
                        if(adaptiveSGrid.occupied(k,I.leftSon(0))==false){
                        adaptiveSGrid.AddPoint(I.leftSon(0));
                        changed = true;}     
                        if(adaptiveSGrid.occupied(k,I.leftSon(1))==false){
                        adaptiveSGrid.AddPoint(I.leftSon(1));
                        changed = true;}  
                        if(adaptiveSGrid.occupied(k,I.rightSon(0))==false){
                        adaptiveSGrid.AddPoint(I.rightSon(0));
                        changed = true;}  
                        if(adaptiveSGrid.occupied(k,I.rightSon(1))==false){
                        adaptiveSGrid.AddPoint(I.rightSon(1));
                        changed = true;}  
                            
                        }
                    }
                
          
            }
            
          
            return changed;
            
}

///////////////////////////////////////////////////////////////////
// 2) Matrix vector multiplication
///////////////////////////////////////////////////////////////////

     // sgoperation/MatrixVectorMultiplication_Hier.h
     
///////////////////////////////////////////////////////////////////
// 3) cg
///////////////////////////////////////////////////////////////////


void solve_cg(int maxIteration,
	      double eps,
	      MatrixVectorHierarchicalBasisTwoD& matrix,
	      VectorSparseG& x,
	      VectorSparseG& r,
	      VectorSparseG& f,
	      VectorSparseG& g,
	      VectorSparseG& d) {
  double tau;
  double delta;
  double delta_prime;
  double beta;
  


  // solves  Ax = f;
  // r = A*x - f;

  
  matrix.multiplication(x,r); // = A*x ( = A*hier)
  r = r - f  ;
 
  
  d = -r ;
  delta = product(r,r);

  //cout << "\n Solve cg" << endl;
  //cout << " First residuum:" << delta << endl;
  
  int zahl =0;
  for(int i=1;i<=maxIteration && delta > eps;++i) {
      zahl++;
      matrix.multiplication(d,g);  //g = A*d;
      tau = delta / product(d,g);
      
      
      r = r + tau*g ;
      x = x + tau*d ;
      
      
      delta_prime = product(r,r);
      beta = delta_prime / delta;
      delta = delta_prime;
      d = beta*d - r ;
  
        //cout << "number iteration: " << zahl << " eps: " << eps << "    residuum:  " << delta << endl;
      
  }

}

///////////////////////////////////////////////////////////////////
// 4) main
///////////////////////////////////////////////////////////////////

int main(int argc, char** argv) {
  cout.precision(10);
  cout.setf(std::ios::fixed,std::ios::floatfield);

  std::ifstream PARAMETER;
  int depth ;
  int maxIteration ;
  double eps ;
  
  PARAMETER.open("para.dat", std::ios::in);
  PARAMETER >> depth;
  PARAMETER >> maxIteration;
  PARAMETER >> eps;
 
  
  PARAMETER.close();
    
  depth = 1;
  maxIteration = 50;
  eps = 0.0001;
  int maxIterationRefinement = 10;
  
  cout << "\n Solving Poisson On Sparse Grid 2D: \n";
  cout << "\n Depth of grid: " << depth << endl;
  cout << "\n maxIteration: " << maxIteration << endl;
  cout << "\n eps: " << eps << endl;

  IndexDimension centerPoint;
  
  //AdaptiveSparseGrid_homegeneousBoundary adaptiveSGrid;
  //AdaptivePrewaveletSparseGrid adaptiveSGrid;
  AdaptiveSparseGrid adaptiveSGrid;
  adaptiveSGrid.AddPoint(centerPoint);
  adaptiveSGrid.AddRecursiveSonsOfPoint(centerPoint,2);
  adaptiveSGrid.completeGrid();  

  bool check = true;
  int count = 1;
  
  while(check && count < maxIterationRefinement){
      
      
      
      
      
   
  VectorSparseG uExact(adaptiveSGrid);  
  VectorSparseG uSG(adaptiveSGrid);
  VectorSparseG u(adaptiveSGrid);  
  VectorSparseG r(adaptiveSGrid);
  VectorSparseG f(adaptiveSGrid);
  VectorSparseG g(adaptiveSGrid);
  VectorSparseG d(adaptiveSGrid);
  VectorSparseG hier(adaptiveSGrid);
  
  VectorSparseG integralW(adaptiveSGrid);  
  VectorSparseG integralE(adaptiveSGrid);  
  VectorSparseG integralN(adaptiveSGrid);  
  VectorSparseG integralS(adaptiveSGrid);  
  
  Coordinate X (adaptiveSGrid, 0);
  Coordinate Y (adaptiveSGrid, 1);
  
  
  SinFunctor SinFunc;
  Functor<SinFunctor> Sin(SinFunc);
  
  SinHFunctor SinHFunc;
  Functor<SinHFunctor> SinH(SinHFunc);  
  
  MatrixVectorHierarchicalBasisTwoD matrix(u, integralW, integralE, integralN, integralS);
  
  d = 1.0;
  int numberGridPoints = product(d,d);
  cout << "number of grid points " <<numberGridPoints<< endl;

  d = 0.0;  
  g = 0.0;
  r = 0.0;
  f   = 0.0;
  u   = 0.0;
  uSG = 0.0;
  hier = 0.0;

  

  // set Boundary
  IteratorObject itBoundary;
  //itBoundary.setBoundary(1,Right);  // das sollte aber auch gehen, im Sueden und Ost und West Ranbedingung 0
  itBoundary.setBoundary();  
   
  uExact = Sin(X * M_PI) * SinH(Y * M_PI);
  f = 0.0;
  //uExact = X*X-Y*Y;
  uSG = uExact | itBoundary;
 


  
  SparseGridOperation::calcHier(hier,uSG);

  matrix.multiplication(hier, f);
  
  f = -1.0*f;
  hier = 0.0;
  
  solve_cg(maxIteration,eps, matrix, hier, r, f, g, d);
  

  
  SparseGridOperation::calcU(hier,u);
  



  uSG = uSG + u;
  
    
  d = uExact - uSG; 
  
  cout << " discretization error: L2-norm:      " << sqrt(product(d,d) / numberGridPoints) << endl;
  cout << " discretization error: maximum-norm: " << L_infty(d) << endl;
  
  
  
  
  // Beobachtung bei Verwendung von AdaptivePrewaveletSparseGrid adaptiveEPS=0.001 und maxdepth = 5 erhalte ich "ausreißer". Ist hier das CG Verfahren nicht mehr genau genug? Wo ist der Fehler? Bei AdaptiveSparseGrid passiert das nicht! Liegt es eventuell daran, dass die Umrechnung u<->hier nur für reguläre Sgrids funktioniert?
  SparseGridOperation::calcHier(hier,uSG);

  VectorSparseG test(adaptiveSGrid);
  count++;
  test = 1.0;

  cout << "\n adaptiveRefinement: max depth: " << count << "\n"<< endl;

  check = adaptiveRefinement(adaptiveSGrid,hier,0.0001,count-1);
  adaptiveSGrid.completeGrid();


  
 if(check){       
        string name = "print_uSG";
        string gnu = ".gnu";
  
        name = name + to_string(count) + gnu;
        ofstream Datei;
        Datei.open(name,std::ios :: out);
        uSG.Print_gnu(Datei);
        Datei.close();
        
        
        name = "print_error";
      
  
        name = name + to_string(count) + gnu;
        ofstream Datei2;
        Datei2.open(name,std::ios :: out);
        d.Print_gnu(Datei2);
        Datei2.close();

        
 }
  if(check == false || count >= maxIterationRefinement){
        if (check == false){
            cout << "refinement success" << endl;
        } else {
            cout << "maximal Number of Iterations" << endl;
        }
        
        
    
        
 


  }
  


  }
  
  cout << endl;
  cout << " Ende! " << endl;
}


