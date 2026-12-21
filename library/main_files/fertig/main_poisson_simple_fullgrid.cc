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
// Content:
// 
// 1) Matrix vector multiplication
// 2) cg
// 3) main
///////////////////////////////////////////////////////////////////




///////////////////////////////////////////////////////////////////
// 1) Matrix vector multiplication
///////////////////////////////////////////////////////////////////

void nodalmultiplication_helm(VectorSparseG& u, VectorSparseG& Ax,int depth)
{
    
  //SparseGridOperation::calcU(hier, u);
  

  
  IteratorObject iterPostOrder;
  iterPostOrder.setOrder(PostOrder);  

  

  ShiftOperatorDimension N(North,depth);
  ShiftOperatorDimension NE(NorthEast, depth);
  ShiftOperatorDimension E(East,depth);
  ShiftOperatorDimension SE(SouthEast, depth);
  ShiftOperatorDimension S(South, depth);
  ShiftOperatorDimension SW(SouthWest,depth);
  ShiftOperatorDimension W(West,depth);
  ShiftOperatorDimension NW(NorthWest,depth);

  
  double h = 1.0 / (double(1 << (depth)));
 
  
  


  
  Ax =((h*h)/36.0)*(4.0*(N(u)+S(u)+W(u)+E(u))+(SE(u)+SW(u)+NE(u)+NW(u))+16.0*u)|iterPostOrder;
   
  
 
}

  
void nodalmultiplication(VectorSparseG& nodal, VectorSparseG& Ax, int level)
{  

      
   IteratorObject iterPostOrder;
   iterPostOrder.setOrder(PostOrder);  

  
  ShiftOperatorDimension N(North, level);
  ShiftOperatorDimension NE(NorthEast, level);
  ShiftOperatorDimension E(East, level);
  ShiftOperatorDimension SE(SouthEast, level);
  ShiftOperatorDimension S(South,level);
  ShiftOperatorDimension SW(SouthWest, level);
  ShiftOperatorDimension W(West,  level);
  ShiftOperatorDimension NW(NorthWest, level);
  

  
  Ax = (1.0/3.0)*(-N(nodal)-NE(nodal)-E(nodal)-SE(nodal)-S(nodal)-SW(nodal)-W(nodal)-NW(nodal)+8.0*nodal) |iterPostOrder; 
      
};





///////////////////////////////////////////////////////////////////
// 2) cg
///////////////////////////////////////////////////////////////////


void solve_cg_fullgrid(int maxIteration,
	      double eps,
	      VectorSparseG& x,
	      VectorSparseG& r,
	      VectorSparseG& f,
	      VectorSparseG& g,
	      VectorSparseG& d,
          int depth
                      ) {
  double tau;
  double delta;
  double delta_prime;
  double beta;
  
  

  // solves  Ax = f;
  // r = A*x - f;
  
  nodalmultiplication(x, r, depth);

  r = r - f ;
  
  d = -1.0*r;
 
  delta = product(r,r);

  cout << "Solve cg" << endl;
  cout << "First residuum:" << delta << endl;
  
  for(int i=1;i<=maxIteration && delta > eps;++i) {
      nodalmultiplication(d, g, depth);
   
      
      tau = double(delta / product(d,g));
   
      
      r = r + (tau*g);
    
   
      x = x + (tau * d);
      
   
      delta_prime = product(r,r);
      if ( delta_prime < eps) break;
      beta = delta_prime / delta;
      delta = delta_prime;
      d = beta*d - r ;
      
      //cout << "number iteration: " << i << " eps: " << eps << "    residuum:  " << delta << endl;
  }
}



void fullgrid(IndexDimension pointC, int depth, AdaptiveSparseGrid& adaptiveSGrid, int d){
      IndexDimension pointNW= pointC.leftSon(0).rightSon(1);
      IndexDimension pointSW= pointC.leftSon(0).leftSon(1);
      IndexDimension pointSE= pointC.rightSon(0).leftSon(1);
      IndexDimension pointNE= pointC.rightSon(0).rightSon(1);
  
      
      
      if (d < depth){
      d++;
        
        fullgrid(pointNW, depth, adaptiveSGrid, d);
        fullgrid(pointSW, depth, adaptiveSGrid, d);
        fullgrid(pointSE, depth, adaptiveSGrid, d);
        fullgrid(pointNE, depth, adaptiveSGrid, d);
      
        adaptiveSGrid.AddPoint(pointNW);
        adaptiveSGrid.AddPoint(pointSW);
        adaptiveSGrid.AddPoint(pointNE);
        adaptiveSGrid.AddPoint(pointSE);
      }
      
      if (depth <= 1){
          IndexDimension centerPoint;
          adaptiveSGrid.AddPoint(centerPoint);
          
     
    }
}



///////////////////////////////////////////////////////////////////
// 3) main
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
 
  // para.dat wird nicht korrekt eingelesen?
  PARAMETER.close();
    
  depth = 1;
  maxIteration = 500;
  eps = 1e-10;
  
  
  ofstream DatenDatei;
  DatenDatei.open("konvergenzordnung_linfty.gnu", std::ios::out);
  
  ofstream DatenDatei2;
  DatenDatei2.open("konvergenzordnung_l2.gnu", std::ios::out);
  
for (depth = 1; depth <= 5; depth ++){

    
  cout << "\n Solving Poisson On Full Grid 2D: \n";
  cout << "\n Depth of grid: " << depth << endl;
  cout << "\n maxIteration: " << maxIteration << endl;
  cout << "\n eps: " << eps << endl;

  IndexDimension centerPoint;
  
  AdaptiveSparseGrid adaptiveSGrid;

  fullgrid(centerPoint,depth,adaptiveSGrid,1);
  adaptiveSGrid.completeGrid();

  

  VectorSparseG uExact(adaptiveSGrid);  
  

  
  VectorSparseG uSG(adaptiveSGrid);
  VectorSparseG u(adaptiveSGrid);  
  VectorSparseG r(adaptiveSGrid);
  VectorSparseG f(adaptiveSGrid);
  VectorSparseG g(adaptiveSGrid);
  VectorSparseG d(adaptiveSGrid);
  VectorSparseG nodal(adaptiveSGrid);
  
  
  Coordinate X (adaptiveSGrid, 0);
  Coordinate Y (adaptiveSGrid, 1);
  
  
  SinFunctor SinFunc;
  Functor<SinFunctor> Sin(SinFunc);
  
  SinHFunctor SinHFunc;
  Functor<SinHFunctor> SinH(SinHFunc);  

  
  ExpFunctor ExpFunc;
  Functor<ExpFunctor> Exp(ExpFunc);  
  


  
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

 // uExact = X*X*X*X+Exp(Y);
  //f = -12.0*X*X-Exp(Y);
  uSG = 0.0;
  uSG = uExact | itBoundary;



  nodalmultiplication(uSG,f, depth);
    f =-1.0*f ;
  
  //uExact = X*X*Y*Y*Y;
  //f = -2.0*Y*Y*Y-6.0*X*X*Y;
  
  
  

  

 // f = 0.0;
 /* f = -12.0*X*X-Exp(Y);
  nodalmultiplication_helm(f,nodal,depth);
  
  //f = 0.0;
  f = nodal;
  nodal = 0.0;  






  
  nodalmultiplication(uSG, nodal, depth);
 
  f =f -1.0*nodal;

  f.PrintDouble(3);*/

   nodal = 0.0;

   solve_cg_fullgrid(maxIteration,eps,nodal, r, f, g, d, depth);
 
 
   
   u = nodal + uSG;

   
   


    
  d = uExact - u;

  double l2 = sqrt(product(d,d) / numberGridPoints);
  double h = 1.0 / (double(1 << (depth)));
    

  
  
  cout << "h: " << h << endl;
  cout << " discretization error: L2-norm:      " << l2 << endl;
  cout << " discretization error: maximum-norm: " << (L_infty(d))  << endl;

  
  string name = "print_uFG";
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
  
  }
  DatenDatei.close();
  DatenDatei2.close();

  
 /* ofstream Datei2;
  Datei2.open("print_uExact.gnu",std::ios :: out);
  uExact.Print_gnu(Datei2);
  Datei2.close();*/
  
  cout << endl;
  cout << " Ende! " << endl;
}


