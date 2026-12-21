// ------------------------------------------------------------
// main.cc
// another poisson problem with hierarchical basis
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
// Content:
// 1) transformation hierarchical basis <--> nodal basis
// 2) Matrix vector multiplication
// 3) cg
// 4) main
///////////////////////////////////////////////////////////////////


///////////////////////////////////////////////////////////////////
// 1) transformation hierarchical basis <--> nodal basis
///////////////////////////////////////////////////////////////////

   // in SGalgorithms.h

///////////////////////////////////////////////////////////////////
// 2) Matrix vector multiplication
///////////////////////////////////////////////////////////////////
   
    // in MatrixVectorMultiplication.h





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
    
  // LÖSE: -lap(u)=f in Omega; u = g auf dem Rand  
    
    
    
  cout.precision(10);
  cout.setf(std::ios::fixed,std::ios::floatfield);

  std::ifstream PARAMETER;
  int depth ;
  int maxIteration ;
  double eps ;
  
//   PARAMETER.open("/para.dat", std::ios::in);
//   PARAMETER >> depth;
//   PARAMETER >> maxIteration;
//   PARAMETER >> eps;
//  
//   // para.dat wird nicht korrekt eingelesen?
//   PARAMETER.close();
    
  depth = 3;
  maxIteration = 5000;
  eps = 1e-5;
  
  
//   ofstream DatenDatei;
//   DatenDatei.open("konvergenzordnung_linfty.gnu", std::ios::out);
//   
//   ofstream DatenDatei2;
//   DatenDatei2.open("konvergenzordnung_l2.gnu", std::ios::out);
 
  
  cout << "\n Solving Poisson On Sparse Grid 2D with CG: \n";
  cout << "\n maxIteration: " << maxIteration << endl;
  cout << "\n eps: " << eps << endl;
//   double linfty_old = 1.0;
  
  



  IndexDimension centerPoint;
  
  //AdaptiveSparseGrid_homegeneousBoundary adaptiveSGrid;
 // AdaptivePrewaveletSparseGrid adaptiveSGrid;
  AdaptiveSparseGrid adaptiveSGrid;

  //adaptiveSGrid.AddPoint(centerPoint);

  adaptiveSGrid.AddRecursiveSonsOfPoint(centerPoint,depth);
  adaptiveSGrid.completeGrid();
  adaptiveSGrid.PrintActiveHanging(4);  

 
  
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

  
  ExpFunctor ExpFunc;
  Functor<ExpFunctor> Exp(ExpFunc);  
  
  CountFunctor CountFunc;
  CountFunc.resetCount();
  Functor<CountFunctor> Count(CountFunc);  
  
  
  // Matrix-Vektor Multipikation mit hierarchischer Basis
  MatrixVectorHierarchicalBasisTwoD matrix(u, integralW, integralE, integralN, integralS);

  
  
  d = 1.0;
  int numberGridPoints = product(d,d);
  
  d = 0.0;  
  g = 0.0;
  r = 0.0;
  
  f   = 0.0;
  u   = 0.0;
  uSG = 0.0;

  // set Boundary
  IteratorObject itBoundary;
  //itBoundary.setBoundary(0,Right);  // das sollte aber auch gehen, im Sueden und Ost und West Ranbedingung 0
  itBoundary.setBoundary();  
   
  uExact = Sin(X * M_PI) * SinH(Y * M_PI);
  f = 0.0; 
  
  uSG = uExact | itBoundary;


  // f = f - \int nabla(u) nabla(v)
  SparseGridOperation::calcHier(hier,uSG);
  
  matrix.multiplication(hier, f);



  
  f =-1.0*f ;

  hier = 0.0;

   
  solve_cg(maxIteration,eps,matrix,hier, r, f, g, d);
  
 
  

  SparseGridOperation::calcU(hier,u);
  

   
   
  uSG = u + uSG;

    
  d = uExact - uSG; 
  double l2 = sqrt(product(d,d) / numberGridPoints);
  double h = 1.0 / (double(1 << (depth)));
    

  
  
  cout << "\n h: " << h << endl;
  cout << " number of grid points" << numberGridPoints << endl;
  cout << " discretization error: L2-norm:      " << l2 << endl;
  cout << " discretization error: maximum-norm: " << (L_infty(d))  << endl;
  //cout << " max-norm_old / max-norm: " << linfty_old/L_infty(d)<< "\n"<< endl;
  //linfty_old = L_infty(d);
  
 
 /* 
  string name = "print_uSG";
  string gnu = ".gnu";
  
  name = name + to_string(depth) + gnu;
  ofstream Datei;
  Datei.open(name,std::ios :: out);
  uSG.Print_gnu(Datei);
  Datei.close();
  
  
  
  name = "print_error";
 
  
  name = name + to_string(depth) + gnu;
  ofstream Datei2;
  Datei2.open(name,std::ios :: out);
  d.Print_gnu(Datei2);
  Datei2.close();

  name = "print_uExact";
 
  
  name = name + to_string(depth) + gnu;
  ofstream Datei3;
  Datei3.open(name,std::ios :: out);
  uExact.Print_gnu(Datei3);
  Datei3.close();


  

  DatenDatei << numberGridPoints   << "  " << (L_infty(d))  << endl;
  DatenDatei2 << numberGridPoints << "  " << l2 << endl;
  
  
  DatenDatei.close();
  DatenDatei2.close();*/

  
 /* ofstream Datei2;
  Datei2.open("print_uExact.gnu",std::ios :: out);
  uExact.Print_gnu(Datei2);
  Datei2.close();*/
  
 
  cout << endl;
  cout << " Ende! " << endl;
}


