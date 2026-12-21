#include <iostream>
#include <fstream>
#include <math.h>
#include <stdio.h> 
//test NOW
using namespace std;

#include "source/sparseEXPDE.h" 
bool activenodes(AdaptiveSparseGrid_Base* grid, IndexDimension Index, int depth, int dir);
bool inactivenodes(AdaptiveSparseGrid_Base* grid, IndexDimension Index, int depth, int dir);
bool nodesonlevel(AdaptiveSparseGrid_Base* grid, IndexDimension Index, int depth, int dir);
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


/////////////////////////////////////////////////////////////////////
// Operations on fullgrid -> only for test
/////////////////////////////////////////////////////////////////////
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











//////////////////////////////////////////////////////////////////////////////////



///////////////////////////////////////////////////////////////////////////////////
// Iterator etc.
///////////////////////////////////////////////////////////////////////////////////
class IteratorInActive{
    protected:
    
    
    AdaptiveSparseGrid_Base* grid;
    IndexDimension Index;
    int levelx;
    int levely;
    unsigned long i;
    unsigned long end;
    bool exactx;
    bool exacty;
    
public:

        
        IteratorInActive(AdaptiveSparseGrid_Base* adaptiveSGrid){
        
        grid = adaptiveSGrid;   
        end = grid->getMaximalOccupiedSecondTable();
        i=0;
        Index = grid->getIndexOfTable(i);
   
        
        }
  
  
        
        
    IndexDimension* getIndex(){return &Index;}
    bool hasNext(){
        bool* ActiveTable = grid->getActiveTable();
        while(i < end){
            
            Index = grid->getIndexOfTable(i);
            if(Index.isNotAtBoundary()&& ActiveTable[i]==false ){i++; return true;}
            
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
class IteratorActive{
    protected:
    
    
    AdaptiveSparseGrid_Base* grid;
    IndexDimension Index;
    int levelx;
    int levely;
    unsigned long i;
    unsigned long end;
    bool exactx;
    bool exacty;
    
public:

        
        IteratorActive(AdaptiveSparseGrid_Base* adaptiveSGrid){
        
        grid = adaptiveSGrid;   
        end = grid->getMaximalOccupiedSecondTable();
        i=0;
        Index = grid->getIndexOfTable(i);
   
        
        }
  
  
        
        
    IndexDimension* getIndex(){return &Index;}
    bool hasNext(){
        bool* ActiveTable = grid->getActiveTable();
        while(i < end){
            
            Index = grid->getIndexOfTable(i);
            if(Index.isNotAtBoundary()&& ActiveTable[i]==true ){i++; return true;}
            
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

class IteratorAllExact{
protected:
    
    
    AdaptiveSparseGrid_Base* grid;
    IndexDimension Index;
    int levelx;
    int levely;
    unsigned long i;
    unsigned long end;
    bool exactx;
    bool exacty;
    
public:
    IteratorAllExact(AdaptiveSparseGrid_Base* adaptiveSGrid,int levelx_, int levely_){
        
        grid = adaptiveSGrid;   
        end = grid->getMaximalOccupiedSecondTable();
        i=0;
        Index = grid->getIndexOfTable(i);
        levelx = levelx_;
        levely = levely_;
        Index = grid->getIndexOfTable(i);
        exactx = false;
        exacty = false;
        
        }
        
        IteratorAllExact(AdaptiveSparseGrid_Base* adaptiveSGrid,int levelx_, int levely_, bool boolx, bool booly){
        
        grid = adaptiveSGrid;   
        end = grid->getMaximalOccupiedSecondTable();
        i=0;
        Index = grid->getIndexOfTable(i);
        levelx = levelx_;
        levely = levely_;
      
        exactx = boolx;
        exacty = booly;
        
        }
  
  
        
        
    IndexDimension* getIndex(){return &Index;}
    bool hasNext(){
        while(i < end){
            
            Index = grid->getIndexOfTable(i);
            if(Index.isNotAtBoundary()){
                bool checkx= false;
                if(exactx){
                    if(Index.getDepth(0)== levelx) checkx=true;
                } else {
                    if(Index.getDepth(0)<= levelx) checkx=true;
                }
                bool checky=false;
                if(exacty){
                    if(Index.getDepth(1)== levely) checky=true;
                } else {
                    if(Index.getDepth(1)<= levely) checky=true;
                }
                
                if(checkx && checky){i++; return true;}
            }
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



void calcPrew_test(VectorSparseG& prew,VectorSparseG& u, IndexDimension Index, int depth, int dir){
 
    AdaptiveSparseGrid_Base * grid = u.getSparseGrid();
        
    PrewaveletMatrix_adaptiv M(grid,Index,depth,dir); 
        
    //if(dir == 0) M.print();
    int I = M.getSize();
    double * lambda;
    lambda = new double[I];
    double * c = new double[I];
    for(int i=0; i < I; i++){
        lambda[i]=0.0;
        c[i]=0.0;
    }

    u.getArrayActive(Index,lambda,depth,dir);
    M.solve(c,lambda);
    u.storeArrayExactActive(Index,c,depth,dir);
    prew.storeArrayExactActive(Index,c,depth,dir);
    delete [] c;
    delete [] lambda;

}


void calcU_test(VectorSparseG& u,VectorSparseG& prew, IndexDimension Index, int depth, int dir){
        AdaptiveSparseGrid_Base * grid = u.getSparseGrid();
        int d = grid->getMaxDepth(dir,Index);
        if(depth <= d){
        int I = pow(2,depth)-1;
        //cout << I << endl;
        double lambda[I]={0};
        double c[I]={0};
        prew.getArray(Index,c,depth,dir);
       // for(int i=0; i < I; i++) cout << c[i] << "  ";
       // cout << endl;
        
        int d = grid->getMaxDepth(dir,Index);
        PrewaveletMatrix_adaptiv M(I);
        M.multiplication(c,lambda);

        //M.solve(c,lambda);
        /* for(int i=0; i < I; i++) cout << c[i] << "  ";
        cout << endl;
        for(int i=0; i < I; i++) cout << lambda[i] << "  ";
        cout << endl;*/
        u.storeArrayExact(Index,c,depth,dir);
        prew.storeArrayExact(Index,lambda,depth,dir);
        }
        

        
    
    
}









void auswertung(VectorSparseG &w,int depth, int m){
    int tau = depth;
      IteratorAllExact iter3(w.getSparseGrid(),1,tau+1,true,true);
        while(iter3.hasNext()){
            IndexDimension Index = *iter3.getIndex();
            int mlow = m -tau;
            for(int i=mlow; i >=1; i--){
                //   PrewaveletMatrix_adaptiv(AdaptiveSparseGrid_Base* grid, IndexDimension Index, int depth_, int dir, bool active);
                PrewaveletMatrix_adaptiv MActive(w.getSparseGrid(),Index,i+1,0);
                //MActive.print();
                int I= MActive.getSize();
                double lambda[I];
                double c[I]={0};
                w.getArrayActive(Index,lambda,i+1,0);
                /*for(int i=0; i < I; i++){
                    cout << lambda[i] << endl;
                }*/
                MActive.solve(c,lambda);
                /*for(int i=0; i < I; i++){
                    cout << c[i] << endl;
                }*/
                w.storeArrayActive(Index,c,i+1,0);
            }
            for(int i=1; i<= mlow; i++){
                PrewaveletMatrix_adaptiv M(w.getSparseGrid(),Index,i+1,0,false);
                int I=M.getSize();
                double lambda[I]={0};
                double c[I];
                w.getArray(Index,c,i+1,0);
                M.multiplication(c,lambda);
                //for(int i=0; i< I;i++) cout << lambda[i] << endl;
                w.storeArray(Index,lambda,i+1,0);
            }
        }
}


void auswertung2(IndexDimension Index, VectorSparseG& w,VectorSparseG& u, int depth, int m){
    int tau = depth;
    int mlow = m -tau;
   
     for(int i=mlow; i >=1; i--){
                //   PrewaveletMatrix_adaptiv(AdaptiveSparseGrid_Base* grid, IndexDimension Index, int depth_, int dir, bool active);
                PrewaveletMatrix_adaptiv MActive(w.getSparseGrid(),Index,i+1,0);
                //MActive.print();
                int I= MActive.getSize();
                double lambda[I];
                double c[I]={0};
                w.getArrayActive(Index,lambda,i+1,0);
                /*for(int i=0; i < I; i++){
                    cout << lambda[i] << endl;
                }*/
                //MActive.print();
                MActive.solve(c,lambda);
                /*for(int i=0; i < I; i++){
                    cout << c[i] << endl;
                }*/
                
                w.storeArrayActive(Index,c,i+1,0);
               // w.PrintDouble(4);
            }
            for(int i=1; i<= m; i++){
                PrewaveletMatrix_adaptiv M(w.getSparseGrid(),Index,i+1,0,false);
                int I=M.getSize();
                double lambda[I]={0};
                double c[I];
                w.getArray(Index,c,i+1,0);
                M.multiplication(c,lambda);
                //for(int i=0; i< I;i++) cout << lambda[i] << endl;
                w.storeArray(Index,lambda,i+1,0);
            }
}


void auswertungspezialfall(IndexDimension Index, VectorSparseG& w, int depth, int m){
   int mlow = m -depth;
 
//     int tau = depth;
//    
//    bool nodes = nodesonlevel(w.getSparseGrid(), Index,mlow+1,0);
//   // cout << "nodesonlevel " << nodes << endl;
//   // 
//  //  Index.PrintCoord();
//     cout << "mlow " << mlow << endl;  
//          bool inactive = inactivenodes(w.getSparseGrid(),Index,mlow+1,0);
//    //      cout << "active " << inactive << endl;
//    if(inactive){
//    for(int i=mlow; i >=1; i--){
//           
//                 
//                 //   PrewaveletMatrix_adaptiv(AdaptiveSparseGrid_Base* grid, IndexDimension Index, int depth_, int dir, bool active);
//                 PrewaveletMatrix_adaptiv MActive(w.getSparseGrid(),Index,i+1,0);
//                 //MActive.print();
//                 int I= MActive.getSize();
//                 double lambda[I];
//                 double c[I]={0};
//                 w.getArrayActive(Index,lambda,i+1,0);
//                 /*for(int i=0; i < I; i++){
//                     cout << lambda[i] << endl;
//                 }*/
//                 //MActive.print();
//                 MActive.solve(c,lambda);
//                 /*for(int i=0; i < I; i++){
//                     cout << c[i] << endl;
//                 }*/
//                 
//                 w.storeArrayActive(Index,c,i+1,0);
//                // w.PrintDouble(4);
//                 
//             }
//    
//    
//             for(int i=1; i<= m; i++){
//   
//                 PrewaveletMatrix_adaptiv M(w.getSparseGrid(),Index,i+1,0,false);
//                 int I=M.getSize();
//                 double lambda[I]={0};
//                 double c[I];
//                 w.getArray(Index,c,i+1,0);
//                 //M.print();
//                 M.multiplication(c,lambda);
//                 //for(int i=0; i< I;i++) cout << lambda[i] << endl;
//                 w.storeArray(Index,lambda,i+1,0);
//                 
//             }
//     }else {
    IndexDimension center = Index;
     Index.replace(0,startUnitInterval);
    
                                        
         Index = Index.nextRight(0,mlow+1);
         while(Index.isNotAtBoundary()){
        
 //        //Index.PrintCoord();
         unsigned long k;
         if(Index.getDepth(0)==mlow+1 && w.getSparseGrid()->occupied(k,Index)&& w.getSparseGrid()->getActiveTable()[k]==false){
             double val=0.0;
             IndexDimension Left = Index.nextLeft(0);
             IndexDimension Right = Index.nextRight(0);
             val = 0.5*w.getValue(Left)+0.5*w.getValue(Right);
             w.setValue(Index,val);
         }
          Index = Index.nextRight(0,mlow+1);
         }
         
                 
  
   
}


bool activenodes(AdaptiveSparseGrid_Base* grid, IndexDimension Index, int depth, int dir){
            
            bool* active = grid->getActiveTable();
            
            
            IndexDimension next = Index.nextLeft(dir,depth);
            unsigned long k;
            
            if(grid->occupied(k,Index) && active[k]==false) return false;
            
            while(next.isNotAtBoundary()){
                if(grid->occupied(k,next)&& next.getDepth(dir)<=depth){
                 
                    if(active[k]==false){
                       
                        return false;}
                    
                    
                }
                next = next.nextLeft(dir,depth);
            }
            
            next = Index.nextRight(dir,depth);
             while(next.isNotAtBoundary()){
                if(grid->occupied(k,next)&& next.getDepth(dir)<=depth){
                   
                    if(active[k]==false) return false;
                   
                }
                next = next.nextRight(dir,depth);
            }
             
            return true;
}



bool activenodes3(AdaptiveSparseGrid_Base* grid, IndexDimension Index, int depth,int mlow, int dir){
  
          
          
            bool* active = grid->getActiveTable();
            
          
            IndexDimension next = Index.nextLeft(dir,depth);
            
            unsigned long k;
            
            if(grid->occupied(k,Index) && active[k]==false) return false;
            
            while(next.isNotAtBoundary()){
                
                if(grid->occupied(k,next)&& next.getDepth(dir)==depth){
               
                    if(active[k]==false){
                       // next.PrintCoord();    
                        IndexDimension Left = next.nextLeft(0);
                      
                        if(Left.isNotAtBoundary() && grid->occupied(k,Left)&&active[k])return false;
                        
                        IndexDimension Right = next.nextRight(0);
                        if(Right.isNotAtBoundary() && grid->occupied(k,Right)&& active[k])return false;

                    }
                    
                    
                }
                next = next.nextLeft(dir,depth);
                 
            }
              
            next = Index.nextRight(dir,depth);
             while(next.isNotAtBoundary()){
                if(grid->occupied(k,next)&& next.getDepth(dir)==depth){
                   
                    if(active[k]==false){
                            
                         IndexDimension Left = next.nextLeft(0);
                      
                        if(Left.isNotAtBoundary() && grid->occupied(k,Left)&&active[k])return false;
                        
                        IndexDimension Right = next.nextRight(0);
                        if(Right.isNotAtBoundary() && grid->occupied(k,Right)&& active[k])return false;
                        
                    }
                   
                }
                next = next.nextRight(dir,depth);
            }
               
            return true;
}




bool activenodes2(AdaptiveSparseGrid_Base* grid, IndexDimension Index, int m, int tau, int dir){
            int depth = tau+1;        
            bool* active = grid->getActiveTable();
            
            
            IndexDimension next = Index.nextLeft(dir,depth);
            unsigned long k;
            
            if(grid->occupied(k,Index) && active[k]==false) return false;
            
            while(next.isNotAtBoundary()){
                if(grid->occupied(k,next)&& next.getDepth(dir)==depth){
                 
                    if(active[k]==false){
                        int mlow = m -tau;
                        bool* active = grid->getActiveTable();
                        
                        
                        IndexDimension L = next.nextLeft(0,mlow);
                        unsigned long l;
                        bool checkl = grid->occupied(l,L);
                        bool activel = false;
                        if(checkl)activel = active[l]; 
                        
                        IndexDimension LL = L.nextLeft(0,mlow);
                        unsigned long ll;
                        bool checkll = grid->occupied(ll,LL);
                        bool activell = false;
                        if(checkll)activell = active[ll];
                        
                        
                        
                        IndexDimension R = next.nextRight(0,mlow);
                        unsigned long r;
                        bool checkr = grid->occupied(r,R);
                        bool activer = false;
                        if(checkr) activer = active[r];
                        
                        
                        IndexDimension RR = R.nextRight(0,mlow);
                        unsigned long rr;
                        bool checkrr = grid->occupied(rr,RR);
                        bool activerr = false;
                        if(checkrr) activerr = active[rr];
                        
                        if(Index.getDepth(0)== mlow+1)
                        
                     
                            
                        
                        
                        if(L.isNotAtBoundary() && checkl == false) return false;
                        if(L.isNotAtBoundary() && activel == false) return false;
                        if(L.isNotAtBoundary() && checkll == false) return false;
                        
                        
                        
                        
                    }return true;
                    
                    
                }
                next = next.nextLeft(dir,depth);
            }
            
            next = Index.nextRight(dir,depth);
             while(next.isNotAtBoundary()){
                if(grid->occupied(k,next)&& next.getDepth(dir)==depth){
                   
                    if(active[k]) return true;
                   
                }
                next = next.nextRight(dir,depth);
            }
             
            return false;
}


bool inactivenodes(AdaptiveSparseGrid_Base* grid, IndexDimension Index, int depth, int dir){
            
            bool* active = grid->getActiveTable();
            
            
            IndexDimension next = Index.nextLeft(dir,depth);
            unsigned long k;
            
            if(grid->occupied(k,Index) && active[k]==false) return true;
            
            while(next.isNotAtBoundary()){
                if(grid->occupied(k,next)&& next.getDepth(dir)==depth){
                    if(active[k]) return false;
                   
                    
                }
                next = next.nextLeft(dir,depth);
            }
            
            next = Index.nextRight(dir,depth);
             while(next.isNotAtBoundary()){
                if(grid->occupied(k,next)&& next.getDepth(dir)==depth){
                     if(active[k]) return false;
                   
                   
                }
                next = next.nextRight(dir,depth);
            }
             
            return true;
}



bool nodesonlevel(AdaptiveSparseGrid_Base* grid, IndexDimension Index, int depth, int dir){
            
           
            
            
            IndexDimension next = Index.nextLeft(dir,depth);
            unsigned long k;
            
            if(grid->occupied(k,Index)==false) return false;
            
            while(next.isNotAtBoundary()){
                if(grid->occupied(k,next)&& next.getDepth(dir)==depth){
                    return true;
                }
                next = next.nextLeft(dir,depth);
            }
            
            next = Index.nextRight(dir,depth);
             while(next.isNotAtBoundary()){
                if(grid->occupied(k,next)&& next.getDepth(dir)==depth){
                    return true;
                }
                next = next.nextRight(dir,depth);
            }
             
            return false;
}


bool activenodes4(VectorSparseG& w, IndexDimension Index, int depth, int dir, double* coord, int i){
// if((checkl && active[l])||(checkr && active[r])||true)
    AdaptiveSparseGrid_Base* grid = w.getSparseGrid();
     bool * active = grid->getActiveTable();
    IndexDimension next = Index;
    next.replace(dir,startUnitInterval);
    bool returnvalue = false;
    next = next.nextRight(dir,depth);
  

    unsigned long k;
    while(next.isNotAtBoundary()){
  
        if(grid->occupied(k,next)&& next.getDepth(dir)<depth){
            IndexDimension Left = next.nextLeft(dir,depth);
            
            IndexDimension Right = next.nextRight(dir,depth);
            unsigned long l,r;
            bool checkl =grid->occupied(l,Left);
            bool checkr=grid->occupied(r,Right);
           
//             if((checkl && active[l]==false) &&(checkr && active[r]==false)){
//               if((grid->occupied(k,Right.nextLeft(0))&&active[k])|| (grid->occupied(k,Right.nextRight(0))&&active[k])){
//                 coord[i]=Right.coordinate(dir);
//                 returnvalue = true;
//                 i++;
//       
//               }
//                 if((grid->occupied(k,Left.nextLeft(0))&&active[k])|| (grid->occupied(k,Left.nextRight(0))&&active[k])){
//                coord[i]=Left.coordinate(dir);
//                returnvalue = true;
//                i++;
//                 }
//             }
//               
//         
            
           if((checkl && active[l]) &&(checkr && active[r]==false)){
              if((grid->occupied(k,Right.nextLeft(0))&&active[k])|| (grid->occupied(k,Right.nextRight(0))&&active[k])){
               coord[i]=Right.coordinate(dir);
               returnvalue = true;
               i++;
      
              }
              
        
              
               }
        
           if((checkr && active[r]) &&(checkl && active[l]==false)){
                if((grid->occupied(k,Left.nextLeft(0))&&active[k])|| (grid->occupied(k,Left.nextRight(0))&&active[k])){
               coord[i]=Left.coordinate(dir);
               returnvalue = true;
               i++;
                }
     
           }
           
           
//            if((checkl==false) &&(checkr && active[r]==false)) returnvalue = true;
//            if((checkl&&active[l]==false) &&(checkr==false)) returnvalue = true;

        }
        

       next = next.nextRight(dir,depth);
    }
    
   return returnvalue;
    
    
}
bool activenodes5(AdaptiveSparseGrid_Base* grid, IndexDimension Index, int depth, int dir){
// if((checkl && active[l])||(checkr && active[r])||true)
    //AdaptiveSparseGrid_Base* grid = w.getSparseGrid();
     bool * active = grid->getActiveTable();
    IndexDimension next = Index;
    next.replace(dir,startUnitInterval);
    bool returnvalue = false;
    next = next.nextRight(dir,depth);
  

    unsigned long k;
    while(next.isNotAtBoundary()){
  
        if(grid->occupied(k,next)&& next.getDepth(dir)<depth&&active[k]){
            IndexDimension Left = next.nextLeft(dir,depth);
            
            IndexDimension Right = next.nextRight(dir,depth);
            unsigned long l,r;
            bool checkl =grid->occupied(l,Left);
            bool checkr=grid->occupied(r,Right);
           
           if((checkl && active[l]) &&(checkr && active[r]==false)){
              if((grid->occupied(k,Right.nextLeft(0))&&active[k])|| (grid->occupied(k,Right.nextRight(0))&&active[k])){
            
               returnvalue = true;
            
      
              }
              
        
              
               }
        
           if((checkr && active[r]) &&(checkl && active[l]==false)){
                if((grid->occupied(k,Left.nextLeft(0))&&active[k])|| (grid->occupied(k,Left.nextRight(0))&&active[k])){
            
               returnvalue = true;
        
                }
     
           }
           
           if( next == Index) returnvalue = false;
           
           
//            if((checkl==false) &&(checkr && active[r]==false)) returnvalue = true;
//            if((checkl&&active[l]==false) &&(checkr==false)) returnvalue = true;

        }
        

       next = next.nextRight(dir,depth);
    }
    
   return returnvalue;
    
    
}



void PA(VectorSparseG& u, VectorSparseG& w,int m, int dir, int T[DimensionSparseGrid], bool E[DimensionSparseGrid]){

int PrintDir =5;
int PrintTau =1;
int PrintM=4;
int print = 0;

//int level = 0;
for(int tau = m; tau>=0; tau--){
   // level ++;
               if(dir == PrintDir&& tau ==PrintTau){
         cout << "print " << print << endl;
           u.PrintDouble(4);
           w.PrintDouble(4);
           print++;
       }
    
    w = 0.0;
    bool exact[DimensionSparseGrid];
    int depths[DimensionSparseGrid];
    for(int i=0; i< DimensionSparseGrid; i++){
        depths[i]=T[i]+1;
        exact[i]=E[i];
    }
    depths[dir]=1;
    exact[dir]=true;

    // todo: Koordinaten anders abfragen
    double coord[200]={0.0};
    if(tau>0){ 
        
        for(int i=0; i < 200; i++) coord[i]=-10.0;
        IteratorAllExact iter1(w.getSparseGrid(),depths[0],depths[1],exact[0],exact[1]);
        while( iter1.hasNext()){

            bool* active = u.getSparseGrid()->getActiveTable();
            IndexDimension Index = *iter1.getIndex();
            unsigned long k;
            u.getSparseGrid()->occupied(k,Index);
     

            
            if(dir>0){
                
                int J = 0;
                if(active[k]){
                    
                    // check wether there are nodes that need to be computed
                    bool test1 = nodesonlevel(w.getSparseGrid(),Index,tau+1,1);
               

                    //check wether there are any "coupled nodes"
                    bool test = activenodes4(w,Index,tau+1,1,coord,J);                 
                
                    // if there are nodes on level tau in direction dir and if they are not coupled
                    if((test1==true && test==false)){
                        calcPrew_test(w,u,*iter1.getIndex(),tau+1,dir);
                    }
              
                }/* else {
                    u.setValue(Index,0.0);
                }*/
            } else {
                if(active[k])calcPrew_test(w,u,*iter1.getIndex(),tau+1,dir);
            }



        }

               if(dir == PrintDir&& tau ==PrintTau){
         cout << "print " << print << endl;
           u.PrintDouble(4);
           w.PrintDouble(4);
           print++;
       }
    


    
        if(dir>0){
        // Berechne PrewCoeff in X Richtung und deren Auswertung
            IteratorAllExact iter2(w.getSparseGrid(),1,tau+1,true,true);
            while(iter2.hasNext()){
                IndexDimension Index = *iter2.getIndex();
                int mlow = m -tau;
                bool test = false;
            
                for(int i=0; i < 200; i++)
                    if(Index.coordinate(1)==coord[i])test = true;
                
                if(test && mlow >= 0)auswertung2(Index,w,u,tau,m);
  
            }
        }
 
           if(dir == PrintDir&& tau ==PrintTau){
         cout << "print " << print << endl;
           u.PrintDouble(4);
           w.PrintDouble(4);
           print++;
       }
    
    if(dir>0){
        IteratorAllExact iter3(w.getSparseGrid(),depths[0],depths[1],exact[0],exact[1]);
        while( iter3.hasNext()){
            bool* active = u.getSparseGrid()->getActiveTable();
            IndexDimension Index = *iter3.getIndex();          
                        
            double coord2[200];
            int K = 0;
            bool testneu = activenodes4(w, Index, tau+1,1,coord2,K);
            bool test = nodesonlevel(w.getSparseGrid(), Index, tau+1,dir);
          
            
            unsigned long k;
            
            if(test){

                if(tau> 0){

                    PrewaveletMatrix_adaptiv M(w.getSparseGrid(),Index,tau+1,dir,false);
               
                    int I = M.getSize();
                    double lambda[I]={0};
                    double c[I]={0};
                    w.getArray(Index,c,tau+1,dir);
   
                    double lam[I];
                    M.multiplication(c,lambda);
                    u.getArray(Index,lam,tau+1, dir);
                    for(int i=0; i<I;i++){
                
                       lam[i]=lam[i]-lambda[i];
                    
                       c[i]=0.0;
                   }

                  if(testneu) u.storeArrayActive2(Index,lam,tau+1,dir);
                
                  w.storeArrayInActive(Index,c,tau+1,dir);                   
                }

                if(testneu)  calcPrew_test(w,u,Index,tau+1,dir);

            }
        }
  }

           if(dir == PrintDir&& tau ==PrintTau){
         cout << "print " << print << endl;
           u.PrintDouble(4);
           w.PrintDouble(4);
           print++;
       }
    
    if(dir>0){
        
        // Berechne PrewCoeff in X Richtung und deren Auswertung
       IteratorAllExact iter4(w.getSparseGrid(),1,tau+1,true,true);
        while(iter4.hasNext()){
           
            IndexDimension Index = *iter4.getIndex();
            AdaptiveSparseGrid_Base* grid = w.getSparseGrid();
            int mlow = m -tau;
            bool test = activenodes(grid,Index,mlow+1,0);
            test = true;
            if(test && mlow > 0){
                  auswertung2(Index,w,u,tau,m); 
            }
        }
    }
    //Substract Prewavelet-Über
    for(int tprime=tau; tprime > 0; tprime--){
                IndexDimension centerPoint;    
                IndexDimension indices[400];
                for(int i=0; i < 400; i++)  indices[i]=centerPoint;
                int K = 0;              
                T[dir]=tprime-1;
                E[dir]=true;

                IteratorAllExact iter5(w.getSparseGrid(),T[0]+1,T[1]+1,E[0],E[1]);
                while(iter5.hasNext()){
                    unsigned long k;
                    w.getSparseGrid()->occupied(k,*iter5.getIndex());
                    
                    IndexDimension I = *iter5.getIndex();
                    IndexDimension L = I.nextLeft(dir,tau+1);
                    IndexDimension R = I.nextRight(dir,tau+1);
                
        
                    AdaptiveSparseGrid_Base* grid = w.getSparseGrid();
                    bool* active = grid->getActiveTable();
                
                    double val= 0.0;
                    bool c = false;
                    unsigned long r;
                

                    if(dir>0){
                    
                        double coord2[200];
                        bool test = activenodes4(w,I,tau+1, 1, coord2,0);
                            
                            
                        if(grid->occupied(k,L)&&active[k] && grid->occupied(k,R)&& active[k]){
                            val = val -0.6*w.getValue(L)-0.6*w.getValue(R);
                            c = true;
                        }


                        if(grid->occupied(k,L)&& active[k]==false && grid->occupied(r,R)&&active[r]){
                            val = val -0.6*w.getValue(R);
                            c = true;
                        }
                        
                        if(grid->occupied(k,L)&& active[k] && grid->occupied(r,R)&&active[r]==false){
                            val = val -0.6*w.getValue(L);
                            c = true;
                        }
                    
                        if(test==false){
                            if(grid->occupied(k,L)==false && grid->occupied(r,R)&&active[r]==false){
                                val = val -0.6*w.getValue(R);
                                c = true;
                            }
                            
                            if(grid->occupied(k,L)&& active[k]==false && grid->occupied(r,R)==false){
                                val = val -0.6*w.getValue(L);
                                c = true;
                            }
                            if(grid->occupied(k,L)&&active[k]==false && grid->occupied(k,R)&& active[k]==false){
                                val = val -0.6*w.getValue(L)-0.6*w.getValue(R);
                                c = true;
                            }
                        }
                    
                    } else {
                        if((grid->occupied(k,L)&& active[k])){
                        val = val -0.6*w.getValue(L);
                        c = true;
                        }

                        if((grid->occupied(k,R)&& active[k])){
                        val = val -0.6*w.getValue(R);
                        c = true;
                        }
                    }



                    if(c){
                    indices[K]=I;
                    K++;    
                        
                    grid->occupied(k,I);
                    w.setValue(I,val);
                    val = u.getValue(I)-val;
                    if(active[k]) u.setValue(I,val);

                    }
                }

            if(dir > 0&&tau>0){
                int t2=tprime-1;
                for(int t1=1; t1 <=m ; t1++){
                
                 IteratorAllExact iter6(w.getSparseGrid(),t1+1,t2+1,true,true);
            
                 while(iter6.hasNext()){
                    //     LL
                    //     |
                    // L - I - R 
                    //     |
                    //     RR 
                     
                    IndexDimension I = *iter6.getIndex();

                    IndexDimension L = I.nextLeft(0);
                    IndexDimension R = I.nextRight(0);

                    IndexDimension LL = I.nextLeft(dir,tau+1);
                    IndexDimension RR = I.nextRight(dir,tau+1);

                    double val= 0.0;
                    unsigned long k;
                    bool c = false;
                    AdaptiveSparseGrid_Base* grid = u.getSparseGrid();
                    bool* active = grid->getActiveTable();
                    unsigned long l;
                    unsigned long r;
 
                    if(grid->occupied(k,LL)==false && grid->occupied(k,RR)==false && c == false){

                         if(grid->occupied(k,L)){
                             if(grid->occupied(k,L.nextRight(1,tau+1))&&active[k]==false){
                                 IndexDimension son = L.nextRight(1,tau+1);
                                 val = val -0.5*0.6*w.getValue(son);
                                 son = L.nextLeft(1,tau+1);
                                 if(grid->occupied(k,son))
                                     val = val -0.5*0.6*w.getValue(son);
                             }else if(grid->occupied(k,L.nextLeft(1,tau+1))&&active[k]==false){
                                 IndexDimension son = L.nextLeft(1,tau+1);
                                 val = val -0.5*0.6*w.getValue(son);
                                 son = L.nextRight(1,tau+1);
                                 if(grid->occupied(k,son))
                                     val = val -0.5*0.6*w.getValue(son);}
                             else{
                             val = val + 0.5*w.getValue(L);
                             }
                             c = true;
                         }
                         if(grid->occupied(k,R)){
                             if(grid->occupied(k,R.nextRight(1,tau+1))&&active[k]==false){IndexDimension son = R.nextRight(1,tau+1);
                                 val = val -0.5*0.6*w.getValue(son);
                                 son = R.nextLeft(1,tau+1);
                                 if(grid->occupied(k,son))
                                     val = val -0.5*0.6*w.getValue(son);
                                 
                             }else if(grid->occupied(k,R.nextLeft(1,tau+1))&&active[k]==false){
                                 IndexDimension son = R.nextLeft(1,tau+1);
                                 val = val -0.5*0.6*w.getValue(son);
                                 son = R.nextRight(1,tau+1);
                                 if(grid->occupied(k,son))
                                     val = val -0.5*0.6*w.getValue(son);
                                 
                            }else{
                             val = val + 0.5*w.getValue(R);                             }
                         c = true;
                         }
                        

                     
                    

           
                    }

                                       
                    for(int i=0; i < 400; i++){
                        if(indices[i]==I) c=false;
                    }
                    
                    if(c) w.setValue(I,val);

              
              
                    

                      
                      // if(grid->occupied(k,I)&& active[k])
                   
                     if(c)   val = u.getValue(I)-val;
                        if(grid->occupied(k,I)&& active[k] && c) u.setValue(I,val);
                        if(active[k]==false)u.setValue(I,0.0);
                    }
                 }
                
            }
        }
        

       }



        T[0] = 100;
        E[0] = false;
        if(dir > 0){
        int mlow = m - tau;
        

        if ( mlow > 0){

        T[0]=100;
        E[0]=false;
        T[1] = tau;

        E[1] = true;

        
        PA(u,w,mlow,dir-1,T,E);

        }
        T[0]=100;
        E[0]=false;
        } 
    
}
}

int RemoveCoupling(AdaptiveSparseGrid_Base* grid){
    int count = 0;
    IndexDimension Index;
    int endint = grid->getMaximalOccupiedSecondTable();
    bool* active = grid->getActiveTable();
    
    for(int i=0; i < endint; i++){
        Index = grid->getIndexOfTable(i);
        // activenodes4(VectorSparseG& w, IndexDimension Index, int depth, int dir, double* coord, int i){
        int depth = Index.getDepth(1);
        
        if(active[i]==false){

        unsigned long k;
        int depthx = Index.getDepth(0);
        IndexDimension Index2 = Index.nextRight(0,depthx).nextRight(0,depthx);
        while(Index2.isOutOfBoundary(0)==false){
            
        if(grid->occupied(k,Index2)==true &&active[k]){
            IndexDimension IndexRR = Index2;
            
            bool test2 = activenodes5(grid,IndexRR,depth,1);
         
            if(test2){
      
                 grid->occupied(k,Index);
                 active[k]=true;
                 count++;
                  if(grid->occupied(k,Index.leftSon(0)))active[k]=true;
                  if(grid->occupied(k,Index.rightSon(0))){active[k]=true;
        
                  }
                  if(grid->occupied(k,Index.leftSon(1)))active[k]=true;
                  if(grid->occupied(k,Index.rightSon(1)))active[k]=true;
                  
                
            }
        }
        Index2 = Index2.nextRight(0,depthx).nextRight(0,depthx);
        }
        
        Index2 = Index.nextLeft(0,depthx).nextLeft(0,depthx);
        while(Index2.isOutOfBoundary(0)==false){
        if(grid->occupied(k,Index2)==true &&active[k]){
             IndexDimension IndexLL = Index2;
            bool test2 = activenodes5(grid,IndexLL,depth,1);
             if(test2){

                 grid->occupied(k,Index);
                 active[k]=true;
                  if(grid->occupied(k,Index.leftSon(0)))active[k]=true;
                  if(grid->occupied(k,Index.rightSon(0)))active[k]=true;
                  if(grid->occupied(k,Index.leftSon(1)))active[k]=true;
                  if(grid->occupied(k,Index.rightSon(1)))active[k]=true;
                 count++;
             }
        }
        Index2 = Index2.nextLeft(0,depthx).nextLeft(0,depthx);
        }
         
        }
        
        
    }
    return count;
}

bool checkoverlap(AdaptivePrewaveletSparseGrid* grid, IndexDimension Search){
    unsigned long k;
    bool* active = grid->getActiveTable();
    
    int depthx = Search.getDepth(0);
    bool returnvalue = false;
    
    if(grid->occupied(k,Search)&&active[k]==false&&Search.isOutOfBoundary(1)==false){
                IndexDimension Search2 = Search.nextLeft(0,depthx).nextLeft(0,depthx);
                if(grid->occupied(k,Search2)&&active[k]&&Search2.isOutOfBoundary(0)==false){
                    //Träger zweier Prewavelets überlappen sich
                    grid->occupied(k,Search);
                    active[k]=true;
                    returnvalue = true;
                    
                }
                Search2 = Search.nextRight(0,depthx).nextRight(0,depthx);
                if(grid->occupied(k,Search2)&&active[k]&&Search2.isOutOfBoundary(0)==false){
                    //Träger zweier Prewavelets überlappen sich
                    grid->occupied(k,Search);
                    active[k]=true;
                    returnvalue = true;
                }
    }
    
    return returnvalue;
}

int RemoveCoupling2(AdaptivePrewaveletSparseGrid* grid){
    int count = 0;
    IndexDimension Index;
    int endint = grid->getMaximalOccupiedSecondTable();
    bool* active = grid->getActiveTable();
    unsigned long k;
    bool changed = true;
    while(changed==true){
        changed=false;
        for(int i=0; i < endint; i++){
            Index = grid->getIndexOfTable(i);
            
            int depthy = Index.getDepth(1);
            int depthx = Index.getDepth(0);
            
            if(active[i]){
                IndexDimension Search = Index.nextLeft(1,depthy).nextLeft(1,depthy);
                if(changed == false){
                changed = checkoverlap(grid,Search);
                }else{
                    checkoverlap(grid,Search);
                }
                
                Search = Index.nextRight(1,depthy).nextRight(1,depthy);
                if(changed==false){
                changed = checkoverlap(grid,Search);
                }else{
                    checkoverlap(grid,Search);
                }
            }
            grid->completeGrid();
            
        }
   
    }

       
    return count;
}


void adddiagonal(AdaptivePrewaveletSparseGrid* grid){
    int endint = grid->getMaximalOccupiedSecondTable();
    bool* active = grid->getActiveTable();
    IndexDimension Index;
    bool changed = true;
    while(changed == true){
        changed = false;
        for(int i=0; i < endint; i++){
            Index = grid->getIndexOfTable(i);
            IndexDimension NW = Index.leftSon(0).leftSon(1);
            IndexDimension NE=Index.rightSon(0).leftSon(1);
            IndexDimension SW = Index.leftSon(0).rightSon(1);
            IndexDimension SE=Index.rightSon(0).rightSon(1);
            unsigned long k;
            if(active[i]){
            if((grid->occupied(k,NW)&&active[k])&&(grid->occupied(k,SE)&&active[k])){
               
                if(grid->occupied(k,SW)&& active[k]==false){
                    active[k]=true;
                    changed = true;
                }
                if(grid->occupied(k,NE)&&active[k]==false){
                    changed = true;
                    active[k]=true;
                }
                
                

            }
            if(grid->occupied(k,NE)&&active[k]&&grid->occupied(k,SW)&&active[k]){
               
                if(grid->occupied(k,SE)&& active[k]==false){
                    active[k]=true;
                    changed= true;
                }
                if(grid->occupied(k,NW)&&active[k]==false){
                    active[k]=true;
                    changed = true;
                }
            }
            
            
            if(grid->occupied(k,NE)&&active[k]&&grid->occupied(k,NW)&&active[k]){
               
                if(grid->occupied(k,SE)&& active[k]==false){
                    active[k]=true;
                    changed= true;
                }
                if(grid->occupied(k,SW)&&active[k]==false){
                    active[k]=true;
                    changed = true;
                }
            }
            if(grid->occupied(k,SE)&&active[k]&&grid->occupied(k,SW)&&active[k]){
               
                if(grid->occupied(k,NE)&& active[k]==false){
                    active[k]=true;
                    changed= true;
                }
                if(grid->occupied(k,NW)&&active[k]==false){
                    active[k]=true;
                    changed = true;
                }
            }
             if(grid->occupied(k,NE)&&active[k]&&grid->occupied(k,SE)&&active[k]){
               
                if(grid->occupied(k,NW)&& active[k]==false){
                    active[k]=true;
                    changed= true;
                }
                if(grid->occupied(k,SW)&&active[k]==false){
                    active[k]=true;
                    changed = true;
                }
            }
              if(grid->occupied(k,NW)&&active[k]&&grid->occupied(k,SW)&&active[k]){
               
                if(grid->occupied(k,NE)&& active[k]==false){
                    active[k]=true;
                    changed= true;
                }
                if(grid->occupied(k,SE)&&active[k]==false){
                    active[k]=true;
                    changed = true;
                }
            }
            grid->completeGrid();                
        }
    
        }
        }
}


///////////////////////////////////////////////////////////////////
// 3) main
///////////////////////////////////////////////////////////////////

int main(int argc, char** argv) {
    

AdaptivePrewaveletSparseGrid ugrid;
AdaptiveSparseGrid prewgrid;
AdaptiveSparseGrid FullGrid;

IndexDimension centerPoint;
int count = 0;
int gridVersion = *argv[1]- '0';
cout << "grid version" << gridVersion << endl;
IndexDimension Index = centerPoint;
bool linksrechts[5]={0,0,0,0,1};
//for(int i=0; i<5;i++)linksrechts[i]=1;
int dirs[5]={1,1,1,1,0};
//for(int i=0; i<5;i++)dirs[i]=0;
IndexDimension Index2 = centerPoint;
if(gridVersion==3){
    ugrid.AddRecursiveSonsOfPoint(Index,1);
    prewgrid.AddRecursiveSonsOfPoint(Index,1);
    ugrid.completeGrid();
    
    count++;
    for(int i=0; i <1; i++){
            
        if(linksrechts[i]==0){ Index = Index.leftSon(dirs[i]);
             ugrid.AddRecursiveSonsOfPoint(Index,1);
             ugrid.completeGrid();
             prewgrid.AddRecursiveSonsOfPoint(Index,1);
             prewgrid.completeGrid();
        }
        if(linksrechts[i]==1){ Index2 = Index2.rightSon(dirs[i]);
             ugrid.AddRecursiveSonsOfPoint(Index2,1);
             prewgrid.AddRecursiveSonsOfPoint(Index2,1);
             ugrid.completeGrid();
             prewgrid.completeGrid();
        }
        count++;
        

       
    
    }
   // prewgrid.AddRecursiveSonsOfPoint(centerPoint,1);
   // prewgrid.AddRecursiveSonsOfPoint(Index,1);
   
   
    
}


if(gridVersion==1){

ugrid.AddRecursiveSonsOfPoint(centerPoint,1);

ugrid.completeGrid();
count++;
ugrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0),1);
ugrid.completeGrid();
count++;
// ugrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).rightSon(1),1);
// ugrid.completeGrid();
// count++;



//ugrid.PrintActiveHanging(5);
/*unsigned long k;
ugrid.occupied(k,centerPoint.leftSon(0).rightSon(0));
ugrid.setInActive(k);
ugrid.occupied(k,centerPoint.leftSon(1).rightSon(1));
ugrid.setInActive(k);
ugrid.PrintActiveHanging(5);*/



prewgrid.AddRecursiveSonsOfPoint(centerPoint,1);
prewgrid.completeGrid();
prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0),1);
prewgrid.completeGrid();
//prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).leftSon(0),1);
// prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).rightSon(1),1);
// prewgrid.completeGrid();
 
}

if(gridVersion==2){
    
    ugrid.AddRecursiveSonsOfPoint(centerPoint,1);
    ugrid.completeGrid();
    count++;
    ugrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0),1);
    ugrid.completeGrid();
    count++;
    ugrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).leftSon(1),1);
    ugrid.completeGrid();
    count++;
        ugrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).leftSon(1).leftSon(0),1);
    ugrid.completeGrid();
    count++;
    count++;
    prewgrid.AddRecursiveSonsOfPoint(centerPoint,1);
    prewgrid.completeGrid();
        prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0),1);
    prewgrid.completeGrid();
    prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).leftSon(1),1);
    prewgrid.completeGrid();

    prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).leftSon(1).leftSon(0),1);
    prewgrid.completeGrid();
    
}

if(gridVersion==4){
    ugrid.AddRecursiveSonsOfPoint(centerPoint,1);
        ugrid.completeGrid();
    ugrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0),1);
    ugrid.completeGrid();
    ugrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0),1);
    ugrid.completeGrid();
    ugrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0).rightSon(1),1);
    ugrid.completeGrid();
    ugrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).leftSon(1),1);
    ugrid.completeGrid();
     ugrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0).rightSon(1).rightSon(1),1);
     ugrid.completeGrid();
//           ugrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0).rightSon(1).rightSon(1).rightSon(1),1);
//      ugrid.completeGrid();
//     ugrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).leftSon(1).leftSon(1),1);
//     ugrid.completeGrid();
    prewgrid.AddRecursiveSonsOfPoint(centerPoint,1);prewgrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0),1);
    prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0),1);
    prewgrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0).rightSon(1),1);
 
    prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).leftSon(1),1);
    prewgrid.completeGrid();
     prewgrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0).rightSon(1).rightSon(1),1);
//       prewgrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0).rightSon(1).rightSon(1).rightSon(1),1);
//  
//     prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).leftSon(1).leftSon(1),1);
    prewgrid.completeGrid();
    count = 5;

}

if(gridVersion==5){
    //LShape Grid
    ugrid.AddRecursiveSonsOfPointLShape(centerPoint,1);
 ugrid.completeGridLShape();
 ugrid.AddRecursiveSonsOfPointLShape(centerPoint.leftSon(1),1);
 ugrid.completeGridLShape();
  ugrid.AddRecursiveSonsOfPointLShape(centerPoint.leftSon(0),1);
 ugrid.completeGridLShape();
   ugrid.AddRecursiveSonsOfPointLShape(centerPoint.leftSon(0).rightSon(0),1);
 ugrid.completeGridLShape();
    ugrid.AddRecursiveSonsOfPointLShape(centerPoint.leftSon(0).rightSon(0).leftSon(1),1);
 ugrid.completeGridLShape();
 prewgrid.AddRecursiveSonsOfPointLShape(centerPoint,1);
 prewgrid.AddRecursiveSonsOfPointLShape(centerPoint.leftSon(1),1);
  prewgrid.AddRecursiveSonsOfPointLShape(centerPoint.leftSon(0),1);
    prewgrid.AddRecursiveSonsOfPointLShape(centerPoint.leftSon(0).rightSon(0),1);
       prewgrid.AddRecursiveSonsOfPointLShape(centerPoint.leftSon(0).rightSon(0).leftSon(1),1);
 prewgrid.completeGridLShape();
 count = 5;
}
ugrid.PrintActiveHanging(4);
RemoveCoupling2(&ugrid);
ugrid.PrintActiveHanging(4);
//  int changednodes = RemoveCoupling(&ugrid);
//   ugrid.completeGrid();
// //  cout << "changed nodes" << changednodes<<  endl;
// 
// 
// //ugrid.PrintActiveHanging(4);
 VectorSparseG u(ugrid);
// ugrid.PrintActiveHanging(4);
// 
// 
  VectorSparseG prew(prewgrid);
  VectorSparseG prewvergleich(ugrid);
  VectorSparseG test(ugrid);
//  
//  Coordinate X(prewgrid,0);
//  Coordinate Y(prewgrid,0);
//  
// 
//  
//  
  fullgrid(centerPoint,count++,FullGrid,0);
  FullGrid.completeGrid();
//  
//  
// //  cout << ugrid.getMaxDepth(1,centerPoint) << endl;
// //  cout << ugrid.getMaxDepth(0,centerPoint) << endl;
// //  cout << FullGrid.getMaxDepth(1,centerPoint) << endl;
// // cout << FullGrid.getMaxDepth(0,centerPoint) << endl;
// // cout << count << endl;
// // cout << gridVersion << endl;
// // 
// // 
// // 
 VectorSparseG prewtest(FullGrid);
 VectorSparseG utest(FullGrid);
 
 IteratorObject inner;
 prew = 1.0 | inner;
  
 prew.PrintDouble(5);
 
 
 
 prewtest = prew;

 prewvergleich = prew;
 prewvergleich.PrintDouble(5);
 prew = 0.0;
 
 calcU2D(prewtest,utest);
//  u = utest;
//  u.PrintDouble(5);
 u = utest;
 u.PrintDouble(5);
 

 IteratorActive active(u.getSparseGrid());
 u = 0.0;
 while(active.hasNext()){
     u.setValue(*active.getIndex(),utest.getValue(*active.getIndex()));
 }
 u.PrintDouble(5);

//  
//  //prewvergleich = prewtest;
//  //u = utest;
//  //u.PrintDouble(5);
 prew = 0.0;
   int T[2];
   T[0] = 100;
   T[1] = 100;
   bool E[2];
   E[0] = false;
   E[1] = false;
   
 VectorSparseG w(ugrid);  
 //u = utest;
      


 
     PA(u,w,count,1,T,E);
 
 u.PrintDouble(4);
//  ugrid.PrintActiveHanging(4);
// // 
//  VectorSparseG d(ugrid);
// // 
//  d = prewvergleich-u;
// // 
//  cout << L_infty(d) << endl;
// // 
// // 
// // 
  cout << " END --------------------" << endl;
  return 1;
}
