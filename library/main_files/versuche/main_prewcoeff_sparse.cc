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

void calcU(VectorSparseG* prew, VectorSparseG* u, IndexDimension Index, int dir){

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
  
  

}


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
   
   IteratorCross(AdaptiveSparseGrid_Base* adaptiveSGrid,int dir_, int level_){
        IndexDimension centerPoint;
        Index = centerPoint;
        dir = dir_;
        grid = adaptiveSGrid;
        level = level_;
        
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


class IteratorAll{
protected:
    
    
    AdaptiveSparseGrid_Base* grid;
    IndexDimension Index;
    int levelx;
    int levely;
    unsigned long i;
    unsigned long end;
    
public:
    IteratorAll(AdaptiveSparseGrid_Base* adaptiveSGrid,int levelx_, int levely_){
        
        grid = adaptiveSGrid;   
        end = grid->getMaximalOccupiedSecondTable();
        i=0;
        Index = grid->getIndexOfTable(i);
        levelx = levelx_;
        levely = levely_;
        Index = grid->getIndexOfTable(i);
        
        }
  
        
        
    IndexDimension* getIndex(){return &Index;}
    bool hasNext(){
        while(i < end){
            
            Index = grid->getIndexOfTable(i);
            
            if(Index.getDepth(0)<= levelx && Index.getDepth(1)<= levely && Index.isNotAtBoundary()){i++; return true;}
            i++;
        }
        i++;
        if(i>end) return false;
    }
    void reset(){
        i =0;
        Index = grid->getIndexOfTable(i);
    }
    
    void PrintCoordinates(){
        cout << Index.coordinate(0) << "   " << Index.coordinate(1) << endl;
    }
        
   
        

        
          
        
};

class IteratorAllGreater: public IteratorAll{
   public:
       IteratorAllGreater(AdaptiveSparseGrid_Base* adaptiveSGrid,int levelx_, int levely_):IteratorAll{adaptiveSGrid,levelx_,levely_}{};
       //    Derived(double cost=0.0, int id=0): Base{ id }
       bool hasNext(){
        while(i < end){
            
            Index = grid->getIndexOfTable(i);
            
            if(Index.getDepth(0)>= levelx && Index.getDepth(1)>= levely && Index.isNotAtBoundary()){i++; return true;}
            i++;
        }
        i++;
        if(i>end) return false;
    }
};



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

void calcPrew_test(VectorSparseG& prew,VectorSparseG& u, IndexDimension Index, int depth, int dir){
    AdaptiveSparseGrid_Base * grid = u.getSparseGrid();

    int I = pow(2,depth)-1;
    double lambda[I]={0};
    double c[I]={0};
    u.getArray(Index,lambda,depth,dir);
        
    PrewaveletMatrix_adaptiv M(I);
    M.solve(c,lambda);
    prew.storeArrayExact(Index,c,depth,dir);
    u.storeArrayExact(Index,c,depth,dir);  
        
        

        

    
}


void calcU_test(VectorSparseG& u,VectorSparseG& prew, IndexDimension Index, int depth, int dir){
        AdaptiveSparseGrid_Base * grid = u.getSparseGrid();
    
        int I = pow(2,depth)-1;
        //cout << I << endl;
        double lambda[I]={0};
        double c[I]={0};
        prew.getArray(Index,c,depth,dir);
       // for(int i=0; i < I; i++) cout << c[i] << "  ";
       // cout << endl;
        
        
        PrewaveletMatrix_adaptiv M(I);
        M.multiplication(c,lambda);

        //M.solve(c,lambda);
        /* for(int i=0; i < I; i++) cout << c[i] << "  ";
        cout << endl;
        for(int i=0; i < I; i++) cout << lambda[i] << "  ";
        cout << endl;*/
        u.storeArrayExact(Index,lambda,depth,dir);
        //prew.storeArrayExact(Index,lambda,depth,dir);
        
        

        
    
    
}

bool isGrandChild(AdaptiveSparseGrid_Base* grid,IndexDimension Child, IndexDimension GrandParent, int dir){
    if ( GrandParent == Child) return true;
    unsigned long k;
    bool checkleft;
    bool checkright;
    if(grid->occupied(k,GrandParent.leftSon(dir))){ 
        if(GrandParent.leftSon(dir) == Child){
            return true;
        } else {
            checkleft= isGrandChild(grid,Child,GrandParent.leftSon(dir), dir);
            
        }
    }    
    
    if(grid->occupied(k,GrandParent.rightSon(dir))){ 
        if(GrandParent.rightSon(dir) == Child){
            return true;
        } else {
            checkright = isGrandChild(grid,Child,GrandParent.rightSon(dir), dir);
            
        }
    }
    
    if ( checkleft || checkright) return true;
    
    return false;
}

bool isLeftGrandChild(AdaptiveSparseGrid_Base* grid,IndexDimension Child, IndexDimension GrandParent, int dir){
    if ( GrandParent == Child) return true;
    unsigned long k;

    if(grid->occupied(k,GrandParent.leftSon(dir))){ 
        if(GrandParent.leftSon(dir) == Child){
            return true;
        } else {
            return isGrandChild(grid,Child,GrandParent.leftSon(dir), dir);
            
        }
    } 
    
    return false;
    

}


bool isRightGrandChild(AdaptiveSparseGrid_Base* grid,IndexDimension Child, IndexDimension GrandParent, int dir){
    if ( GrandParent == Child) return true;
    unsigned long k;

    if(grid->occupied(k,GrandParent.rightSon(dir))){ 
        if(GrandParent.rightSon(dir) == Child){
            return true;
        } else {
            return isGrandChild(grid,Child,GrandParent.rightSon(dir), dir);
            
        }
    } 
    
    return false;
    

}


double prolongation_value(IndexDimension coarse, IndexDimension fine, int dir){

    
    
    int k = fine.getDepth(dir)-coarse.getDepth(dir);
    double vec[k];
    int i=0;
    while (fine !=coarse){
      if(fine.wasLeftChild(dir)) vec[i]=0;
      if(fine.wasRightChild(dir)) vec[i]=1;
      fine = fine.father(dir);
      i++;
    }
   
    double prol =0.5;
   
    double val = prol;
    if(vec[k-1]==0){
    for(int i=k-2; i>=0; i--){
        prol = prol/2;
        if(vec[i]==0) val = val -  prol;
        if(vec[i]!=0) val = val  +  prol;
        }
    }
    
        if(vec[k-1]!=0){
    for(int i=k-2; i>=0; i--){
        prol = prol/2;
        if(vec[i]==0) val = val +  prol;
        if(vec[i]!=0) val = val  -  prol;
        }
    }
    
    
    
   
    return val;
}


void substractPrewSurplus(VectorSparseG& prew, VectorSparseG& u, IndexDimension Index, int dir, int level){
    AdaptiveSparseGrid_Base* grid = u.getSparseGrid();
    
    unsigned long k;
  

    int dir_x = ABS(1-dir);
    //int level = Index.getDepth(dir_x);
    IndexDimension J;
    for ( int i=0; i< 2; i++){
        
        if (i<1) J = Index.nextLeft(dir,level);
        if (i>0) J = Index.nextRight(dir,level);
        if(grid->occupied(k,J)){ 
            
            double val =u.getValue(Index)+(0.6*prew.getValue(J));
   
            u.setValue(Index,val);
            prew.setValue(Index,val);
        } else{
           
            IndexOneD center(centerUnitInterval);
            J.replace(dir_x,center);
           if(dir <1 && Index.getDepth(dir_x)==level){}else{        
            double h = 1/pow(2,Index.getDepth(dir_x));
            h = h*2;
            
            double val = prew.getValue(J);
            //cout << "val " << val << endl;
            
            if(i < 1) J = J.nextRight(dir,level);
            if(i > 0) J = J.nextLeft(dir,level);
            
            double prol = prolongation_value(J,Index,dir_x);
           
           /*while (J != Index){
               // cout << "index " << endl;
               // cout << Index.coordinate(0) << Index.coordinate(1) << endl;
               // cout << J.coordinate(0) << J.coordinate(1) << endl;
                if(isLeftGrandChild(u.getSparseGrid(),Index,oldJ,dir_x)){
                    //cout << "isleft" << endl;
                    J = J.nextLeft(dir_x,level);
                    
                    
                    prol = prol-h;
                
                } else if(isRightGrandChild(u.getSparseGrid(),Index,oldJ,dir_x)){
                   // cout << "isright" << endl;
                    J = J.nextRight(dir_x,level);
                    prol = prol-h;
                } 
            }
            */
           // cout << "val  before" << val<< endl;
            val = u.getValue(Index) -prol*(-0.6*val);
            //cout << "val   after " << val << endl;
            u.setValue(Index,val);
            prew.setValue(Index,val); 
            }
        }
            
    }
    
    
        
    
  
   

}


void AddPrewSurplus(VectorSparseG& u,VectorSparseG& prew, IndexDimension Index, int dir, int level){
     AdaptiveSparseGrid_Base* grid = u.getSparseGrid();
    
    unsigned long k;
  

    int dir_x = ABS(1-dir);
    //int level = Index.getDepth(dir_x);
    IndexDimension J;
    for ( int i=0; i< 2; i++){
        
        if (i<1) J = Index.nextLeft(dir,level);
        if (i>0) J = Index.nextRight(dir,level);
        if(grid->occupied(k,J)){ 
            
            double val =u.getValue(Index)+(-0.6*prew.getValue(J));
   
            u.setValue(Index,val);
            prew.setValue(Index,val);
        } else{
           
            IndexOneD center(centerUnitInterval);
            J.replace(dir_x,center);
           if(dir < 1  && Index.getDepth(dir_x)==level){}else{        
            double h = 1/pow(2,Index.getDepth(dir_x));
            h = h*2;
            
            double val = prew.getValue(J);
            //cout << "val " << val << endl;
            
            if(i < 1) J = J.nextRight(dir,level);
            if(i > 0) J = J.nextLeft(dir,level);
            
            double prol = prolongation_value(J,Index,dir_x);
           
           /*while (J != Index){
               // cout << "index " << endl;
               // cout << Index.coordinate(0) << Index.coordinate(1) << endl;
               // cout << J.coordinate(0) << J.coordinate(1) << endl;
                if(isLeftGrandChild(u.getSparseGrid(),Index,oldJ,dir_x)){
                    //cout << "isleft" << endl;
                    J = J.nextLeft(dir_x,level);
                    
                    
                    prol = prol-h;
                
                } else if(isRightGrandChild(u.getSparseGrid(),Index,oldJ,dir_x)){
                   // cout << "isright" << endl;
                    J = J.nextRight(dir_x,level);
                    prol = prol-h;
                } 
            }
            */
           // cout << "val  before" << val<< endl;
            val = u.getValue(Index) +prol*(-0.6*val);
            //cout << "val   after " << val << endl;
            u.setValue(Index,val);
            prew.setValue(Index,val); 
            }
        }
            
    }
    
    
        
    
    
        
    
  
   

}




void prew_level(VectorSparseG& prew, VectorSparseG& u, int dir, int level){
  int dir_x = abs(1-dir);
  IteratorCross Iter1(prew.getSparseGrid(),dir_x,level);
  while(Iter1.hasNext()){
            //Iter1.PrintCoordinates();
            calcPrew_test(prew,u,*Iter1.getIndex(),level,dir);
  }
  
    
    
}

void u_level(VectorSparseG& prew, VectorSparseG& u, int dir, int level){
  int dir_x = ABS(1-dir);
  IteratorCross Iter1(prew.getSparseGrid(),dir_x,level);
  while(Iter1.hasNext()){
            //Iter1.PrintCoordinates();
            calcU_test(prew,u,*Iter1.getIndex(),level,dir);
  }
  
    
    
}


void substract(VectorSparseG& prew, VectorSparseG& u, int levelx, int levely, int dir){
  IteratorAll Iter(prew.getSparseGrid(),levelx,levely);
  int level;
  if (dir > 0) level = levely+1;
  if (dir<1) level  = levelx+1;
  while (Iter.hasNext()){
      //Iter.PrintCoordinates();
      substractPrewSurplus(prew,u,*Iter.getIndex(),dir,level);
  }
    
}

void add(VectorSparseG& prew, VectorSparseG& u, int levelx, int levely, int dir){
  IteratorAll Iter(prew.getSparseGrid(),levelx,levely);
  int level;
  if (dir > 0) level = levely+1;
  if (dir<1) level  = levelx+1;
  while (Iter.hasNext()){
      //Iter.PrintCoordinates();
      AddPrewSurplus(prew,u,*Iter.getIndex(),dir,level);
  }
    
}
///////////////////////////////////////////////////////////////////
// 3) main
///////////////////////////////////////////////////////////////////

int main(int argc, char** argv) {
    


  int depth = 2;

  //adaptiveSGrid.AddRecursiveSonsOfPoint(centerPoint,depth);

  AdaptiveSparseGrid adaptiveSGrid;
  IndexDimension centerPoint;
  

  IndexDimension J = centerPoint;
  

  adaptiveSGrid.AddRecursiveSonsOfPoint(centerPoint,depth);
  //adaptiveSGrid.AddPoint(centerPoint.leftSon(0).leftSon(0));
  //adaptiveSGrid.AddPoint(centerPoint.leftSon(0).leftSon(1));
  //adaptiveSGrid.AddPoint(centerPoint.leftSon(0).rightSon(0));
  adaptiveSGrid.completeGrid();
 
  VectorSparseG u(adaptiveSGrid);
  VectorSparseG prew(adaptiveSGrid);
  u.Print(4);
  double vec[7]={0.55,-2.1,0.17,-2.36,0.17,-2.1,0.55};
  prew.storeArray(centerPoint,vec,3,0);
  prew.storeArray(centerPoint,vec,3,1);

  IndexDimension I = centerPoint.leftSon(0).rightSon(1);
  prew.setValue(I,1.05);
  I = centerPoint.leftSon(0).leftSon(1);
  prew.setValue(I,1.05);
   
  I = centerPoint.rightSon(0).rightSon(1);
  prew.setValue(I,1.05);
  I = centerPoint.rightSon(0).leftSon(1);
  prew.setValue(I,1.05);
  
  u = prew;
  u.PrintDouble(4);
  prew = 0.0;
  
  int levely = 3;
  int levelx = levely;
  int dir = 1;
  
 // F(prew,u,0,levely,levelx,levely-1);
 // F(prew,u,0,levely-1,levelx-1,levely-2);
 // u.PrintDouble(3);
 // prew.PrintDouble(3);
  //IteratorCross(AdaptiveSparseGrid_Base* adaptiveSGrid,int dir_, int level_)
 /* IteratorCross Iter1(prew.getSparseGrid(),0,levely);
  while(Iter1.hasNext()){
            //Iter1.PrintCoordinates();
            calcPrew_test(prew,u,*Iter1.getIndex(),levely,dir);
  }*/
  
    for(int i=levelx; i>1;  i--){  
    prew_level(prew,u,1,levely);
    substract(prew,u, levelx, levely-1, 1);

    u.PrintDouble(3);
    prew.PrintDouble(3);
    prew_level(prew,u,0,levelx);
    substract(prew,u,levelx-1,levely,0);


    u.PrintDouble(3);
    prew.PrintDouble(3);
    levelx--;
    levely--;
    }
 cout << "HIER -------------"<< endl;   
 levelx = levely = 2;    
 for(int i=2; i <= 3;  i++){ 
     
   
    u_level(prew,u,0,levelx); 
    add(prew,u,levelx-1,levely,0); 

    u = prew;
 
   
    u_level(prew,u,1,levely);
    add(prew,u, levelx, levely-1, 1); 


    levelx++;
    levely++;
  }
    
  /*  prew_level(prew,u,1,levely);
    prew_level(prew,u,0,levelx);

    substract(prew,u, levelx, levely-1, 1);
    substract(prew,u,levelx-1,levely,0);
  
      u.PrintDouble(3);
    prew.PrintDouble(3);
  dir = 0;*/
//   prew_level(prew,u,dir,levelx);
// 
//   substract(prew,u,levelx-1,levely-1,dir);
//   dir = 1;
//   levely = levely-1;
//   levelx = levelx-1;
//   
//   prew_level(prew,u,dir,levely);
//   substract(prew,u,levelx,levely-1,dir);
//   dir = 0;
//   prew_level(prew,u,dir,levelx);
//   substract(prew,u,levelx-1,levely,dir);
 // prew.PrintDouble(3);
 // u.PrintDouble(3);
  
 /*IteratorAll Iter(prew.getSparseGrid(),levelx,levely-1);
  while (Iter.hasNext()){
      Iter.PrintCoordinates();
      substractPrewSurplus(prew,u,*Iter.getIndex(),dir,levely);
  }
  prew.PrintDouble(3);
  u.PrintDouble(3);
 
  dir = 0;
  IteratorCross Iter7(prew.getSparseGrid(),1,levelx);
  while(Iter7.hasNext()){
        calcPrew_test(prew,u,*Iter7.getIndex(),levelx,dir);
  }

  
  
  IteratorAll Iter2(prew.getSparseGrid(),levelx-1,levely-1);
  while (Iter2.hasNext()){
       //cout << Iter.getIndex()->coordinate(0)<< "   " <<Iter.getIndex()->coordinate(1)<< endl;
      substractPrewSurplus(prew,u,*Iter2.getIndex(),dir,levely);
  }
      
  prew.PrintDouble(3);
  u.PrintDouble(3);
  
 
   dir = 1;
  
  
 
  IteratorCross Iter3(prew.getSparseGrid(),0,levely-1);
  while(Iter3.hasNext()){
            //Iter3.PrintCoordinates();
            calcPrew_test(prew,u,*Iter3.getIndex(),levely-1,dir);
  }
  prew.PrintDouble(3);
  u.PrintDouble(3);

  IteratorAll Iter4(prew.getSparseGrid(),levelx-1,levely-2);
  while (Iter4.hasNext()){
       //cout << Iter.getIndex()->coordinate(0)<< "   " <<Iter.getIndex()->coordinate(1)<< endl;
      substractPrewSurplus(prew,u,*Iter4.getIndex(),dir,levely-1);
  }
  u.PrintDouble(3);
  prew.PrintDouble(3);
  
 IteratorCross Iter5(prew.getSparseGrid(),1,levelx-1);
  // IteratorCross(AdaptiveSparseGrid_Base* adaptiveSGrid,int dir_, int level_)
  while(Iter5.hasNext()){
            //Iter3.PrintCoordinates();
            calcPrew_test(prew,u,*Iter5.getIndex(),levely-1,0);
  }
  

  u.PrintDouble(3);
  prew.PrintDouble(3);


 IteratorAll iter6(prew.getSparseGrid(),levelx-2,levely-1);
 
  while (iter6.hasNext()){
       //cout << Iter.getIndex()->coordinate(0)<< "   " <<Iter.getIndex()->coordinate(1)<< endl;
      substractPrewSurplus(prew,u,*iter6.getIndex(),0,levely-1);
  }
  u.PrintDouble(3);
  prew.PrintDouble(3);*/

  
  
  /*IteratorObject inner;
  prew = 1.0 |inner;
  IteratorCross IterX(u.getSparseGrid(),0,2);
  u = prew;
  while(IterX.hasNext()){
        //cout << IterX.getIndex()->coordinate(0)<< "   " <<IterX.getIndex()->coordinate(1)<< endl;
        calcU_test(u,prew,*IterX.getIndex(),2,1);
  }
  u.PrintDouble(4);
  IteratorAll iterdepth(prew.getSparseGrid(), 2,1);
  while(iterdepth.hasNext()){
        //cout << iterdepth.getIndex()->coordinate(0) << "   " << iterdepth.getIndex()->coordinate(1) << endl;
        AddPrewSurplus(u,prew,*iterdepth.getIndex(),1,2);     
  }
  u.PrintDouble(4);
  
  prew = u;
  IteratorCross IterY(u.getSparseGrid(),0,2);

  while(IterY.hasNext()){
        cout << IterY.getIndex()->coordinate(0)<< "   " <<IterY.getIndex()->coordinate(1)<< endl;
        calcU_test(u,prew,*IterY.getIndex(),2,1);
  }
  
  u.PrintDouble(4);*/

 
  //IteratorAll iterdepth(prew.getSparseGrid(), 2,1);
 
 /* substractPrewSurplus(u,centerPoint.leftSon(0),1,2);
  substractPrewSurplus(u,centerPoint,1,2);
  substractPrewSurplus(u,centerPoint.rightSon(0),1,2);
  
  u.PrintDouble(4);
  AddPrewSurplus(u,centerPoint.leftSon(0),1,2);
  AddPrewSurplus(u,centerPoint,1,2);
  AddPrewSurplus(u,centerPoint.rightSon(0),1,2);

  u.PrintDouble(4);*/
 
 cout << " END --------------------" << endl;
 return 1;
}
