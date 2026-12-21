// ------------------------------------------------------------
// main.cc
//
// ------------------------------------------------------------

#include <iostream>
#include <fstream>
#include <math.h>
#include <stdio.h> 
#include <mpi.h>
#include <stdlib.h>  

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

/** \addtogroup SparseGridAlgorithms **/
/* @{ */
/**
 * calculates matrix vector multiplication on a sparse grid
 **/
class MatrixVectorHierarchicalBasisTwoD_MPI {
  public:
    MatrixVectorHierarchicalBasisTwoD_MPI(VectorSparseG& u_,
                                      VectorSparseG& integralW_, VectorSparseG& integralE_, 
                                      VectorSparseG& integralN_, VectorSparseG& integralS_) : 
                                      u(u_), 
                                      integralW(integralW_), integralE(integralE_), 
                                      integralN(integralN_), integralS(integralS_) {};
    /**
     * calculates matrix vector multiplication for 
     * \f[
     * \int_{\Omega} \nabla u \nabla v ~ d(x,y)
     * \f]
     * for interior hierarchical basis functions \f$ v \f$ .
     * @param hier hierachical basis representation
     **/    
    void multiplication(VectorSparseG& hier, VectorSparseG& Ax);
  private:
    VectorSparseG u;
    VectorSparseG integralW;
    VectorSparseG integralE;
    VectorSparseG integralN;
    VectorSparseG integralS;    
};
/* @} */

void MatrixVectorHierarchicalBasisTwoD_MPI::multiplication(VectorSparseG& hier, VectorSparseG& Ax) {
  SparseGridOperation::calcU(hier, u);
  
  IteratorObject iterPostOrder;
  iterPostOrder.setOrder(PostOrder);  
  
  ShiftOperatorDimension N(North);
  ShiftOperatorDimension NE(NorthEast);
  ShiftOperatorDimension E(East);
  ShiftOperatorDimension SE(SouthEast);
  ShiftOperatorDimension S(South);
  ShiftOperatorDimension SW(SouthWest);
  ShiftOperatorDimension W(West);
  ShiftOperatorDimension NW(NorthWest);

  AdaptiveSparseGrid_Base* sparseGrid = hier.getSparseGrid();
  MeshSizeOperator hx(0,*sparseGrid);
  MeshSizeOperator hy(1,*sparseGrid);
  
  ChildOperator childW(West);
  ChildOperator childE(East);
  ChildOperator childN(North);
  ChildOperator childS(South);

  hier.Broadcast(0);
  Process* mpi = sparseGrid->mpi;
  
  
/*
  mpi->runProcess(1);
   
  
  
  
  integralW = (hx * 0.5 * hier
               + childW(integralW) + 0.5 * childW(integralE) +0.5* childE(integralW))
	&
  integralE == (hx * 0.5 * hier
               + childE(integralE) + 0.5 * childE(integralW) +0.5* childW(integralE)) |iterPostOrder;
	        
  integralW.sendTo(0);  
  integralE.sendTo(0);  

     

  
  
  //VectorSparseG:::runProcess(1);	       
  mpi->runProcess(2);
  integralS = (hy * 0.5 * hier
               +  childS(integralS) + 0.5 * childS(integralN) +0.5* childN(integralS))
	&
  integralN == (hy * 0.5 * hier
               + childN(integralN) + 0.5 * childN(integralS) + 0.5* childS(integralN)) |iterPostOrder;
               
  
  
  integralS.sendTo(0);  
  integralN.sendTo(0);  
  
  mpi->runProcess(0);  
  Ax = (NW(u)+SW(u)+NE(u)+SE(u)) * (-1.0/6.0) * (hx/hy + hy/hx) 
        + (E(u) + W(u)) * (1.0/3.0) * (-2.0*hy/hx + hx/hy)
        + (N(u) + S(u)) * (1.0/3.0) * (-2.0* hx/hy +hy/hx)
 	+ u * (4.0/3.0) * (hx/hy + hy/hx)
    
    
      
	+ (childW(integralE) + childE(integralW)) * (2.0/hy)
	+ (childN(integralS) + childS(integralN)) * (2.0/hx) |iterPostOrder;*/
                
//Alternative:
	

  hier.Broadcast(0);
  
  mpi->runProcess(2);  
  Ax =(childW(integralE) + childE(integralW)) * (2.0/hy)
                &
  integralW == (hx * 0.5 * hier
               + childW(integralW) + 0.5 * childW(integralE) +0.5* childE(integralW))
	&
  integralE == (hx * 0.5 * hier
               + childE(integralE) + 0.5 * childE(integralW) +0.5* childW(integralE)) |iterPostOrder;
	        
	       
mpi->runProcess(1);	
  Ax = (childN(integralS) + childS(integralN)) * (2.0/hx)
  
                &
  integralS == hy * 0.5 * hier
               + childS(integralS) + 0.5 * childS(integralN) + 0.5 * childN(integralS)
	        &
  integralN == hy * 0.5 * hier
               + childN(integralN) + 0.5 * childN(integralS) + 0.5 * childS(integralN)   |  iterPostOrder; 
  
    
 mpi->runProcess(0);  
  Ax = (NW(u)+SW(u)+NE(u)+SE(u)) * (-1.0/6.0) * (hx/hy + hy/hx) 
        + (E(u) + W(u)) * (1.0/3.0) * (-2.0*hy/hx + hx/hy)
        + (N(u) + S(u)) * (1.0/3.0) * (-2.0* hx/hy +hy/hx)
 	+ u * (4.0/3.0) * (hx/hy + hy/hx) | iterPostOrder;

  Ax.ReduceSum(0);
  
  
	               

}

///////////////////////////////////////////////////////////////////
// 3) cg
///////////////////////////////////////////////////////////////////


void solve_cg(int maxIteration,
	      double eps,
	      MatrixVectorHierarchicalBasisTwoD_MPI& matrix,
	      VectorSparseG& x,
	      VectorSparseG& r,
	      VectorSparseG& f,
	      VectorSparseG& g,
	      VectorSparseG& d) {
  double tau;
  double delta;
  double delta_prime;
  double beta;
  Process* mpi = x.getProcess();

  // r = A*x - f;
 
  matrix.multiplication(x,r); // = A*x


  
  
  mpi->runProcess(0);
  r = r - f;
  
  d = -r;
  delta = product(r,r);
  
  // we need to Broadcast delta, otherwise the other processes wouldn't calculate the for loop
  // the other processes need to go into the for loop, because the matrix.multiplication is calculated parallel
  MPI_Bcast(&delta,1,MPI_DOUBLE,0,MPI_COMM_WORLD);   
  //if(mpi->getMyRank()==0)
    //cout << "Solve cg" << endl;

  for(int i=1;i<=maxIteration && delta > eps;++i) {
     
     
      matrix.multiplication(d,g);  //g = A*d;
     
      mpi->runProcess(0);
      tau = delta / product(d,g);
      r = r + tau*g;
      x = x + tau * d;
      delta_prime = product(r,r);
      beta = delta_prime / delta;
       
      
      delta = delta_prime;
      MPI_Bcast(&delta,1,MPI_DOUBLE,0,MPI_COMM_WORLD);
          
      
      d = beta*d - r;
      
      //if(mpi->getMyRank()==0)
      //  cout << "number iteration: " << i << " eps: " << delta << endl;
  }
}

///////////////////////////////////////////////////////////////////
// 4) main
///////////////////////////////////////////////////////////////////

int main(int argc, char** argv) {
  cout.precision(10);
  cout.setf(std::ios::fixed,std::ios::floatfield);
  double t1, t2;
  
  int my_rank;                 // Rank of process
  int p;                       // Number of processes
  MPI_Init(&argc,&argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &p);  
  t1 = MPI_Wtime();
  
  
    if (p < 3 && my_rank==0 ) {
        cout << "Must specify number of processes = 3.\n";
        return MPI_Abort(MPI_COMM_WORLD,1); }
  
  std::ifstream PARAMETER;
  int depth ;
  int maxIteration ;
  double eps ;
  
  if(my_rank==0) {
     PARAMETER.open("../para.dat", std::ios::in);
     PARAMETER >> depth;
     PARAMETER >> maxIteration;
     PARAMETER >> eps;
     PARAMETER.close();
  }

   
  int linfty_old = 1.0;

   depth = 5;
  MPI_Bcast(&depth,1,MPI_INT,0,MPI_COMM_WORLD);
  MPI_Bcast(&maxIteration,1,MPI_INT,0,MPI_COMM_WORLD);
  MPI_Bcast(&eps,1,MPI_DOUBLE,0,MPI_COMM_WORLD);

  
  if(my_rank==0) {
     cout << "\n Solving Poisson On Sparse Grid 2D: \n";
     cout << "\n Depth of grid: " << depth << endl;
     cout << "\n maxIteration: " << maxIteration << endl;
     cout << "\n eps: " << eps << endl;
  }
  IndexDimension centerPoint;
  
  //AdaptiveSparseGrid_homegeneousBoundary adaptiveSGrid;
  //AdaptivePrewaveletSparseGrid adaptiveSGrid(mpi);
  AdaptiveSparseGrid adaptiveSGrid;
  Process* mpi = adaptiveSGrid.mpi;
  mpi->setMyRank(&my_rank);
  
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
  
  MatrixVectorHierarchicalBasisTwoD_MPI matrix(u, integralW, integralE, integralN, integralS);
  
  //VectorSparseG::runProcess(0);
  mpi->runProcess(0);
  d = 1.0;
  
  
  // this happens in every process, but only in process 1 we get the correct number of grid points
  
  int numberGridPoints;
  if (my_rank == 0){
      numberGridPoints = product(d,d);
  }
  
   

  d = 0.0;  
  g = 0.0;
  r = 0.0;
  
  f   = 0.0;
  u   = 0.0;
  uSG = 0.0;

  // set Boundary
  IteratorObject itBoundary;
  //itBoundary.setBoundary(1,Right);  // das sollte aber auch gehen, im Sueden und Ost und West Ranbedingung 0
  itBoundary.setBoundary();  
  
  uExact = Sin(X * M_PI) * SinH(Y * M_PI);
  uSG = uExact | itBoundary;
  
  

  SparseGridOperation::calcHier(hier,uSG);
  

  matrix.multiplication(hier, f);
  if(my_rank==0){f.PrintDouble(3);}

  mpi->runProcess(0);
  f = -1.0*f;
  hier = 0.0;
  

  solve_cg(maxIteration,eps, matrix, hier, r, f, g, d);
  
  
  
  if(my_rank ==0){  
  mpi->runProcess(0);    
  SparseGridOperation::calcU(hier,u);
  
  
  uSG = u + uSG;
  t2 = MPI_Wtime();
  cout << "Time " << t2 - t1 << endl;

  
  d = uExact - uSG; 
  double l2 = sqrt(product(d,d) / numberGridPoints);
  double h = 1.0 / (double(1 << (depth)));
  
  
   
  cout << "\n h: " << h << endl;
  cout << " number of grid points" << numberGridPoints << endl;
  cout << " discretization error: L2-norm:      " << l2 << endl;
  cout << " discretization error: maximum-norm: " << (L_infty(d))  << endl;
  cout << " max-norm_old / max-norm: " << linfty_old/L_infty(d)<< "\n"<< endl;
  linfty_old = L_infty(d);
    
  }
  
  
  MPI_Finalize();
}


