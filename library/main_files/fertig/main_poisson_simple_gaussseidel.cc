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
// 1) transformation hierarchical basis <--> nodal basis
// 2) Matrix vector multiplication
// 3) cg
// 4) main
///////////////////////////////////////////////////////////////////


///////////////////////////////////////////////////////////////////
// 1) transformation hierarchical basis <--> nodal basis
///////////////////////////////////////////////////////////////////



///////////////////////////////////////////////////////////////////
// 2) Matrix vector multiplication
///////////////////////////////////////////////////////////////////


/*void MatrixVectorHierarchicalBasisTwoD::multiplication_helm(VectorSparseG& f, VectorSparseG& fp)
{
  //  funktioniert so nicht: rekursive integrale?
  AdaptiveSparseGrid_Base* sparseGrid = f.getSparseGrid();
  VectorSparseG f_hier(*sparseGrid);  
  SparseGridOperation::calcHier(f_hier, f);
  

  
  IteratorObject iterPostOrder;
  //iterPostOrderX.setOrder(ALL);  
  iterPostOrder.setOrder(PostOrder); 
  
  IteratorObject iterPostOrderY;
  //iterPostOrderY.setOrder(ALL);  
  iterPostOrderY.setOrder(1,PostOrder); 

  ShiftOperatorDimension N(North);
  ShiftOperatorDimension NE(NorthEast);
  ShiftOperatorDimension E(East);
  ShiftOperatorDimension SE(SouthEast);
  ShiftOperatorDimension S(South);
  ShiftOperatorDimension SW(SouthWest);
  ShiftOperatorDimension W(West);
  ShiftOperatorDimension NW(NorthWest);


  MeshSizeOperator hx(0,*sparseGrid);
  MeshSizeOperator hy(1,*sparseGrid);

  ChildOperator childW(West);
  ChildOperator childE(East);
  ChildOperator childN(North);
  ChildOperator childS(South);

  fp =((hx*hy)/36.0)*(4.0*(N(f)+S(f)+W(f)+E(f))+(NW(f)+SW(f)+NE(f)+SE(f))+16.0*f)|iterPostOrder;
  
   for(int dd = 0; dd < DimensionSparseGrid; dd++ ){

   
        ShiftOperator ShiftLeft(dd, Left);
        ShiftOperator ShiftRight(dd, Right);
  
        IteratorObject iterPreOrder;
        iterPreOrder.setOrder(ALL);
        iterPreOrder.setOrder(dd,PostOrder);
        MeshSizeOperator h(dd,*sparseGrid);
        
        fp =( fp + 0.5*( ShiftRight(fp)+ShiftLeft(fp))) | iterPreOrder;
   }
	
               
}*/

///////////////////////////////////////////////////////////////////
// 3) GaussSeidel
///////////////////////////////////////////////////////////////////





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

  cout << "Solve cg" << endl;
  cout << "First residuum:" << delta << endl;
  
  for(int i=1;i<=maxIteration && delta > eps;++i) {
      matrix.multiplication(d,g);  //g = A*d;
      tau = delta / product(d,g);
      
      
      r = r + tau*g ;
      x = x + tau*d ;
      
      
      delta_prime = product(r,r);
      beta = delta_prime / delta;
      delta = delta_prime;
      d = beta*d - r ;
  
      
      //cout << "number iteration: " << i << " eps: " << eps << "    residuum:  " << delta << endl;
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
 
  // para.dat wird nicht korrekt eingelesen?
  PARAMETER.close();
    
  depth = 1;
  maxIteration = 500;
  eps = 1e-8;
  
  
  ofstream DatenDatei;
  DatenDatei.open("linfty_diskretisierung_sparsegrid.gnu", std::ios::out);
  
  ofstream DatenDatei2;
  DatenDatei2.open("konvergenzordnung_l2.gnu", std::ios::out);
  
  for (depth = 1; depth <= 8; depth ++){
  
    
  cout << "\n Solving Poisson On Sparse Grid 2D: \n";
  cout << "\n Depth of grid: " << depth << endl;
  cout << "\n maxIteration: " << maxIteration << endl;
  cout << "\n eps: " << eps << endl;

  IndexDimension centerPoint;
  
  //AdaptiveSparseGrid_homegeneousBoundary adaptiveSGrid;
 // AdaptivePrewaveletSparseGrid adaptiveSGrid;
  AdaptiveSparseGrid adaptiveSGrid;
  //adaptiveSGrid.AddPoint(centerPoint);

  adaptiveSGrid.AddRecursiveSonsOfPoint(centerPoint,depth);
  


  adaptiveSGrid.completeGrid();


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


  //uExact = X*X-Y*Y;
  //f = 0.0;  

 // uExact = X*X*X*X+Exp(Y);
 // f = -12.0*X*X-Exp(Y);
  
 // uExact = X*X*Y*Y*Y;
 // f = -2.0*Y*Y*Y-6.0*X*X*Y;
  
  //uExact = X*X-Y*Y;
  //f = 0.0;
  
  

  
  uSG = uExact | itBoundary;
  
 
  // f = f - \int nabla(u) nabla(v)

/*  cout << "TEST --------------------------------------------" << endl;
  cout << "number of GridPoints" << numberGridPoints << endl;
  VectorSparseG vec(adaptiveSGrid);
  vec = uExact - uSG;
  VectorSparseG lv(adaptiveSGrid);
  VectorSparseG f_test(adaptiveSGrid);
  VectorSparseG uSG_test(adaptiveSGrid);
  
  // lv = a(uExact-uSG,v)
  SparseGridOperation::calcHier(hier,vec);
  matrix.multiplication(hier,lv);
  hier = 0.0;
  
  // ftest = f(v)
 
  //matrix.multiplication_helm(f,f_test);

  
  //uSG_test = a(uSG,v)
  SparseGridOperation::calcHier(hier,uSG);
  matrix.multiplication(hier,uSG_test);
  hier = 0.0;
  
  
  // test = a(uExact-uSG,v)-(f(v)-a(uSG,v))
  VectorSparseG test(adaptiveSGrid);
  test = lv - (f_test -uSG_test);
 
  
  DatenDatei << numberGridPoints   << "  " << (L_infty(test))  << endl;
  
  
    
  string name = "print_error";
  string gnu = ".gnu";
  
  name = name + to_string(depth) + gnu;
  ofstream Datei2;
  Datei2.open(name,std::ios :: out);
  test.Print_gnu(Datei2);
  Datei2.close();
  
  
  
  
  
  cout << "L_infty(a(uExact,v)-f(v))" << L_infty(test) << endl;
  cout << "Test Ende! -------------------------------------"<< endl;*/
 

  SparseGridOperation::calcHier(hier,uSG);
  
  
  matrix.multiplication(hier, f);

  
  VectorSparseG test(adaptiveSGrid);
  hier = 0.0;
  SparseGridOperation::calcHier(hier,uExact);
  matrix.multiplication(hier,test);
  cout << "L_infty( L(uExact))" << L_infty(test) << endl;
  
  
  
  f = -1.0*f ;

  hier = 0.0;

   
  cout << "GaussSeidel---------------------------------------------------------------" << endl;
  for (int j=0; j < 10; j++){
  matrix.GaussSeidel(hier,f);

  }
  
  
 
  test = u + uSG;
  d = uExact - test; 
  
  
  cout << "GaussSeidel: discretization error: maximum-norm: " << (L_infty(d))  << endl;
  hier = 0.0;
  solve_cg(maxIteration,eps,matrix,hier, r, f, g, d);
  SparseGridOperation::calcU(hier,u);
  
  uSG = u + uSG;


   
    
    
  d = uExact - uSG; 
  double l2 = sqrt(product(d,d) / numberGridPoints);
  cout << " discretization error: L2-norm:      " << l2 << endl;
  cout << " discretization error: maximum-norm: " << (L_infty(d))  << endl;


  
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


