// ------------------------------------------------------------
//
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
// 3) prolongation
// 4) main
///////////////////////////////////////////////////////////////////




///////////////////////////////////////////////////////////////////
// 1) Matrix vector multiplication
///////////////////////////////////////////////////////////////////

void nodalmultiplication_helm(VectorSparseG& u, VectorSparseG& Ax,int depth)
{
    
 
  

  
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

  
void nodalmultiplication(VectorSparseG nodal, VectorSparseG& Ax, int level)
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


void GaussSeidel(VectorSparseG& nodal, VectorSparseG& f,  int level)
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
  

  nodal = (3.0*f+(N(nodal)+NE(nodal)+E(nodal)+SE(nodal)+S(nodal)+SW(nodal)+W(nodal)+NW(nodal)))*1.0/8.0 |iterPostOrder;
  //Ax = (1.0/3.0)*(-N(nodal)-NE(nodal)-E(nodal)-SE(nodal)-S(nodal)-SW(nodal)-W(nodal)-NW(nodal)+8.0*nodal) |iterPostOrder; 
      
};


void GaussSeidel_complementary(VectorSparseG& nodal, VectorSparseG& f,  int level)
{  

      
   IteratorObject iterPostOrder;
   iterPostOrder.setLevel(0,level);
   iterPostOrder.setLevel(1,level);
   iterPostOrder.setIterateOnlyDeep(true);

  
  ShiftOperatorDimension N(North, level);
  ShiftOperatorDimension NE(NorthEast, level);
  ShiftOperatorDimension E(East, level);
  ShiftOperatorDimension SE(SouthEast, level);
  ShiftOperatorDimension S(South,level);
  ShiftOperatorDimension SW(SouthWest, level);
  ShiftOperatorDimension W(West,  level);
  ShiftOperatorDimension NW(NorthWest, level);
  

  nodal = (3.0*f+(N(nodal)+NE(nodal)+E(nodal)+SE(nodal)+S(nodal)+SW(nodal)+W(nodal)+NW(nodal)))*1.0/8.0 |iterPostOrder;
  //Ax = (1.0/3.0)*(-N(nodal)-NE(nodal)-E(nodal)-SE(nodal)-S(nodal)-SW(nodal)-W(nodal)-NW(nodal)+8.0*nodal) |iterPostOrder; 
      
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

  //cout << "Solve cg" << endl;
  //cout << "First residuum:" << delta << endl;
  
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
//////////////////////////////////////////////////////////////
// 3.) prolongation and restriction
//////////////////////////////////////////////////////////////



void prolongation( VectorSparseG& vec, int depth){
  for (int d = 0; d < DimensionSparseGrid; d++){
    IteratorObject iterator;

    iterator.setLevel(d,depth);
    iterator.setIterateOnlyDeep(true);
    
    IteratorObject iterator_coarse;
    iterator_coarse.setOrder(ALL);
    iterator_coarse.setOrder(d,PreOrder);
    iterator_coarse.setLevel(d,depth-1);
  
    //LevelObject levelObjX(depth,0, true);
    //LevelObject levelObj1X(depth-1,0, false);
    ShiftOperator ShiftLeft(d, Left, depth);
    ShiftOperator ShiftRight(d, Right, depth);
  
 
    vec = 0.5*(ShiftLeft(vec)+ ShiftRight(vec)) | iterator;
    vec = vec| iterator_coarse;  
      
    
   /* LevelObject levelObjY(depth,1, true);
    LevelObject levelObj1Y(depth-1,1, false);
    ShiftOperator ShiftLeftY(1, Left, depth);
    ShiftOperator ShiftRightY(1, Right, depth);

    
    vec = 0.25*(ShiftLeftY(vec)+ ShiftRightY(vec)) | levelObjY;
    vec = 0.5*vec|levelObj1Y;*/
  }


}

void restriction_weighted( VectorSparseG& vec, int depth){
   
  for (int d = 0; d < DimensionSparseGrid; d++){

    IteratorObject iterator_coarse;
    iterator_coarse.setOrder(ALL);
    iterator_coarse.setOrder(d,PreOrder);
    iterator_coarse.setLevel(d,depth-1);
    
    IteratorObject iterator;
    iterator.setLevel(d,depth);
    iterator.setIterateOnlyDeep(true);
   
    ShiftOperator ShiftLeft(d, Left, depth);
    ShiftOperator ShiftRight(d, Right, depth);
  
 
    vec = 0.5*vec+ 0.25*(ShiftLeft(vec)+ ShiftRight(vec)) | iterator_coarse;
    vec = 0.0 *vec |iterator;
  }
  
}


void restriction_dual( VectorSparseG& vec, int depth){
   
  for (int d = 0; d < DimensionSparseGrid; d++){

    IteratorObject iterator_coarse;
    iterator_coarse.setOrder(ALL);
    iterator_coarse.setOrder(d,PreOrder);
    iterator_coarse.setLevel(d,depth-1);
  
   
    ShiftOperator ShiftLeft(d, Left, depth);
    ShiftOperator ShiftRight(d, Right, depth);
  
    IteratorObject iterator;
    iterator.setLevel(d,depth);
    iterator.setIterateOnlyDeep(true);
    
    
    vec = vec+ 0.5*(ShiftLeft(vec)+ ShiftRight(vec)) | iterator_coarse;
    vec = 0.0 *vec |iterator;
  
  }
  
}


///////////////////////////////////////////////////////////////////
// 4) Multigrid
///////////////////////////////////////////////////////////////////
void multigrid(VectorSparseG& xstart,VectorSparseG& f, int depth, int maxIteration, double eps, int& count, AdaptiveSparseGrid* grids, int mu){
   if (depth < 2){
       GaussSeidel(xstart,f,depth);
       count++; 
   } else{
    
    
   AdaptiveSparseGrid* adaptiveSGrid = &grids[depth-1];
   
   VectorSparseG res(*adaptiveSGrid);
   
   IndexDimension centerPoint;
   
   AdaptiveSparseGrid* adaptiveSGrid_coarse = &grids[depth-2];
   //fullgrid(centerPoint,depth-1,adaptiveSGrid_coarse,1);
   //adaptiveSGrid_coarse.completeGrid();
   
   VectorSparseG nodal(*adaptiveSGrid);
   VectorSparseG res_coarse(*adaptiveSGrid_coarse);
   VectorSparseG e(*adaptiveSGrid);
   VectorSparseG e_coarse(*adaptiveSGrid_coarse);
   VectorSparseG r_coarse(*adaptiveSGrid_coarse);
   VectorSparseG g_coarse(*adaptiveSGrid_coarse);
   VectorSparseG d_coarse(*adaptiveSGrid_coarse);
   VectorSparseG xstart_old(*adaptiveSGrid);   

   // PreSmoothing
   GaussSeidel(xstart,f,depth); 
   count++; 
   xstart_old = xstart; 
   // Coarse grid correction
   nodal = 0.0;
   nodalmultiplication(xstart,nodal,depth);
   res = f - nodal;
   
   restriction_dual(res,depth);
   res_coarse = res;
   

       for (int k = 0; k < mu; k++){
       multigrid(e_coarse,res_coarse,depth-1,maxIteration,eps, count, grids, mu);
       } 
   //solve_cg_fullgrid( maxIteration, eps,e_coarse,r_coarse,res_coarse, g_coarse, d_coarse,depth-1);  
   
   
  

   e = e_coarse;
   prolongation(e,depth);

   xstart = xstart + e;
   

   // PostSmoothing
   GaussSeidel(xstart,f,depth); 
   count++; 
   }
}



///////////////////////////////////////////////////////////////////
// 5) main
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
  eps = 1e-3;
  
  
  ofstream DatenDatei;
  DatenDatei.open("konvergenzordnung_linfty.gnu", std::ios::out);
  
  ofstream DatenDatei2;
  DatenDatei2.open("konvergenzordnung_linfty_multigrid.gnu", std::ios::out);
  

  

    
  cout << "\n Solving Poisson On Full Grid 2D: \n";
  cout << "\n Depth of grid: " << depth << endl;
  cout << "\n maxIteration: " << maxIteration << endl;
  cout << "\n eps: " << eps << endl;

  IndexDimension centerPoint;
  AdaptiveSparseGrid grids[depth];
  for (int i=0; i < depth; i++){
      AdaptiveSparseGrid grid;
      fullgrid(centerPoint,i+1,grid,1);
      grid.completeGrid();
      grids[i]=grid;
     
  }
  AdaptiveSparseGrid adaptiveSGrid;

 
  
  
  
  
  for (int k=1; k< 8; k++){
  depth =   k;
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
  

  CountFunctor CountFunc;
  Functor<CountFunctor> Count(CountFunc);
  
  cout << "test----------------------------" << endl;
  

  

  
  d = 1.0;
  int numberGridPoints = product(d,d);
  cout << "number of grid points" << numberGridPoints << endl;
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
  
  //uExact = 1.0;
  
  uExact = Sin(M_PI* X ) * SinH( M_PI*Y);
  
  f = 0.0;
 
  


  //uExact = Sin(X)*Sin(Y);
  //f = -2.0*Sin(X)*Sin(Y);
  
  
  //uExact = X*X*X*X+Exp(Y);
  //f = -12.0*X*X-Exp(Y);
  
  //uExact = X*X*X*Y*Y*Y*Y;
  //f = -6.0*X*Y*Y*Y*Y-12.0*X*X*X*Y*Y;
  
  uExact = X*X-Y*Y;
  f = 0.0;
  
  uSG = uExact | itBoundary;
  
  
 /* cout << "TEST --------------------------------------------" << endl;
  VectorSparseG vec(adaptiveSGrid);
  vec = uExact;
  VectorSparseG lv(adaptiveSGrid);
  VectorSparseG f_test(adaptiveSGrid);
  VectorSparseG uSG_test(adaptiveSGrid);
  
  // lv = a(uExact-uSG,v)
  nodalmultiplication(vec,lv,depth);
  
  // ftest = f(v)
  nodalmultiplication_helm(f,f_test,depth);
  
  //uSG_test = a(uSG,v)
  nodalmultiplication(uSG,uSG_test,depth);
  
  // test = a(uExact-uSG,v)-(f(v)-a(uSG,v))
  VectorSparseG test(adaptiveSGrid);

  test = lv - f_test;
    DatenDatei << numberGridPoints   << "  " << (L_infty(test))  << endl;
  
    string name = "print_lv";
  string gnu = ".gnu";
  
  name = name + to_string(depth) + gnu;
  ofstream Datei2;
  Datei2.open(name,std::ios :: out);
  lv.Print_gnu(Datei2);
  Datei2.close();
    
  name = "uExact";
  
  
  name = name + to_string(depth) + gnu;
  ofstream Datei3;
  Datei3.open(name,std::ios :: out);
  uExact.Print_gnu(Datei3);
  Datei3.close();
  
  name = "f";
  
  
  name = name + to_string(depth) + gnu;
  ofstream Datei4;
  Datei4.open(name,std::ios :: out);
  f_test.Print_gnu(Datei4);
  Datei4.close();
  
  cout << "L_infty(a(uExact,v)-f(v))" << L_infty(test) << endl;
  
  cout << "Test Ende! -------------------------------------"<< endl;*/
  nodalmultiplication_helm(f,nodal,depth);

  //f = 0.0;
  f = nodal;
  nodal = 0.0;  






  
  nodalmultiplication(uSG, nodal, depth);
   

   f =f -1.0*nodal;
   
   
double linfty = 1.0;
  VectorSparseG xstart(adaptiveSGrid);
  for( int jj = 0; jj< 10 ; jj++){
      GaussSeidel(xstart,f,depth);
                 u = xstart + uSG;
    d = uExact - u; 
      cout << " discretization error: maximum-norm: " << (L_infty(d))/linfty  << endl;
      linfty= (L_infty(d));
      DatenDatei << jj   << "  " << (L_infty(d))  << endl;
  }
  
  cout << " discretization error: maximum-norm: " << (L_infty(d)) << endl;
 xstart = 0.0;
  int count = 0;
  for(int jj=0; jj < 10; jj++){
    cout << "multigrid iteration" << jj << endl;
    
  multigrid(xstart,f,depth, maxIteration, eps,count, grids, 1);
                   u = xstart + uSG;
    d = uExact - u; 
    DatenDatei2 << count << "  " << L_infty(d) << endl;
  }

  
     u = xstart + uSG;
    d = uExact - u; 
    cout << " discretization error: maximum-norm: " << (L_infty(d))  << endl;
  



    

  double l2 = sqrt(product(d,d) / numberGridPoints);
  double h = 1.0 / (double(1 << (depth)));
    

  
  
  cout << "h: " << h << endl;
  cout << " discretization error: L2-norm:      " << l2 << endl;
  cout << " discretization error: maximum-norm: " << (L_infty(d))  << endl;

  
     uExact.Print(3);
   u.Print(3);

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


