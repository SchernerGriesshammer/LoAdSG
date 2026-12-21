#include <iostream>
#include <fstream>
#include <math.h>
#include <stdio.h> 
//test NOW
using namespace std;

#include "source/sparseEXPDE.h" 

//////////////////////////////////////////////////////////////////
// Content
// 1) MatrixVectorPrewavelet 1D -> things that need to be done first
//  1.a) matrices that we need for TopDown and BottomUp 
//  1.b) BottomUp
//  1.c) TopDown
//  1.d) addGandH
// 2) MatrixVectorMultiplication with Prewavelets in 1D complete
// 3) main
//////////////////////////////////////////////////////////////////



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

/*void calcU(VectorSparseG* prew, VectorSparseG* u, IndexDimension Index, int dir){

  AdaptiveSparseGrid_Base* adaptiveSGrid = u->getSparseGrid();
    
  int depthx = adaptiveSGrid->getMaxDepth(dir);
  int j = prew->lengthArray(Index,dir,depthx);
  double values[j];
  prew->getArray(Index,values,depthx,dir);
  u->storeArray(Index,values,depthx,dir);
  
  for (int k=2; k<=depthx; k++){
    int I = prew->lengthArray(Index,dir,k);
    
    PrewaveletMatrix_adaptiv M(I);
    //M.print();
    //int I = prew->lengthArray(Index,dir,k);
    double lambda[I];
    double c[I];
    u->getArray(Index,c,k,dir);
    M.multiplication(c,lambda);
    u->storeArray(Index,lambda,k,dir);
    
  }
  
  

}*/

/*
void calcPrew(VectorSparseG& prew, VectorSparseG& u, IndexDimension Index, int dir)
{


  AdaptiveSparseGrid_Base* adaptiveSGrid = u.getSparseGrid();   
  int depthx = adaptiveSGrid->getMaxDepth(dir);
  

  // length of active node array 1D
  int j = prew.lengthArray(Index,dir,depthx);
  double values[j];
  u.getArray(Index,values,depthx,dir);
  prew.storeArray(Index,values,depthx,dir);
  

 

 
   for (int k=depthx; k>1; k--){
           int I = prew.lengthArray(Index,dir,k);
        PrewaveletMatrix_adaptiv M(I);
        // M.print();

        //int I = prew.lengthArray(Index,dir,k);


        double lambda[I];
        prew.getArray(Index,lambda,k,dir);



        double c[I];
        M.solve(c,lambda);
        prew.storeArray(Index,c,k,dir);

        // M.print();    
     
  
  }
}
  */

/*
class IteratorCross{
private:
    IndexDimension Index;
    int dir;
    AdaptiveSparseGrid_Base* grid;
    int level;
public:
    IteratorCross(AdaptiveSparseGrid_Base* adaptiveSGrid,int dir_){
        IndexDimension centerPoint;
        Index = centerPoint;
        dir = dir_;
        grid = adaptiveSGrid;
        level = grid->getMaxDepth(dir);
        
        Index.replace(dir,IndexOneD(startUnitInterval));}
    IndexDimension* getIndex(){return &Index;}
    bool hasNext(){
        bool *active = grid->getActiveTable();
        while(Index.nextRight(dir,level).isNotAtBoundary(dir)){
            Index = Index.nextRight(dir,level);
            long unsigned int k;
            if (grid->occupied(k,Index) && active[k]) return true;
        }
        return false;
    }
    void reset(){
        IndexDimension centerPoint;
        Index = centerPoint;
        Index.replace(dir,IndexOneD(startUnitInterval));}
        
    void PrintCoordinates(){
        IndexDimension* TestInd;
        while(hasNext()){
            for ( int d =0; d < DimensionSparseGrid; d++){
                cout << Index.coordinate(d) << "    " ;
            }
            cout << endl;
        }
        Index.replace(dir,IndexOneD(startUnitInterval));
    }
        

        
          
        
};
*/


/*

void calcU2D(VectorSparseG& prew, VectorSparseG& u){
    
  IteratorCross IterY(prew.getSparseGrid(),1);
  //IterY.PrintCoordinates();
  
  while(IterY.hasNext()){
        calcU(&prew,&u,*IterY.getIndex(),0);
  }
  
  IterY.reset();

  
  prew = u;
  IteratorCross IterX(prew.getSparseGrid(),0);
 
  while(IterX.hasNext()){
        calcU(&prew,&u,*IterX.getIndex(),1);
  }
  
  IterX.reset();
}


void calcPrew2D(VectorSparseG& prew, VectorSparseG &u){
  IteratorCross IterY(prew.getSparseGrid(),1);
  
  while(IterY.hasNext()){
        calcPrew(prew,u,*IterY.getIndex(),0);
  }
  
  
  
  IteratorCross IterX(prew.getSparseGrid(),0);
  
  u = prew;
 
  while(IterX.hasNext()){
        calcPrew(prew,u,*IterX.getIndex(),1);
  }
  
  
}
*/

///////////////////////////////////////////////////////////////////
// 3) main
///////////////////////////////////////////////////////////////////

int main(int argc, char** argv) {
    


  int depth = 1;

  //adaptiveSGrid.AddRecursiveSonsOfPoint(centerPoint,depth);
  AdaptiveSparseGrid adaptiveSGrid;
  IndexDimension centerPoint;

 
 

  adaptiveSGrid.AddRecursiveSonsOfPoint(centerPoint,depth);
  //adaptiveSGrid.AddPoint(centerPoint.leftSon(0).leftSon(1));
  //adaptiveSGrid.AddPoint(centerPoint.leftSon(0).rightSon(0));
    fullgrid(3,adaptiveSGrid);
  adaptiveSGrid.completeGrid();


  VectorSparseG f(adaptiveSGrid);
  VectorSparseG prew(adaptiveSGrid);
  VectorSparseG u(adaptiveSGrid);
  f.PrintDouble(4);
  Coordinate X(adaptiveSGrid,0);
  
 
  
  IteratorObject inner;

   prew = 1.0 | inner;
   
  fullgrid(centerPoint,1,adaptiveSGrid,0);
  adaptiveSGrid.completeGrid();
  prew.Print(4);
  
  // calc u

  
  //u.PrintDouble(4);
  
  
  calcU2D(prew,u);
  //u.PrintRecursiveSons(4,2);
 u.PrintDouble(4);
 /* double vec[3]= {0.9, -1.4, 0.9};
  u = 0.0;
  u.storeArray(centerPoint,vec,2,0);
 // u.PrintDouble(4);
  double val[1]= {0.9};
   u.storeArray(centerPoint.leftSon(1),val,1,0);
   u.storeArray(centerPoint.rightSon(1),val,1,0);
   u.PrintDouble(4);*/
   prew = 0.0;
  calcPrew2D(prew,u);
  prew.PrintDouble(4);
}
