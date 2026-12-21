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


///////////////////////////////////////////////////////////////////////////////////
// Iterator etc.
///////////////////////////////////////////////////////////////////////////////////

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


void calcPrew_test(VectorSparseG& prew,VectorSparseG& u, IndexDimension Index, int depth, int dir, bool exact){
 
    AdaptiveSparseGrid_Base*  grid = u.getSparseGrid();
     
    PrewaveletMatrix_adaptiv_BlockStructure M(grid,Index,depth,dir,false); 
        
 
    int I = M.getSize();
    double * lambda = new double[I];
    double* c = new double[I];
    
    for(int i=0; i< I; i++){
        lambda[i] = 0.0;
        c[i] = 0.0;
    }
//     if(dir == 1 && depth == 3) u.PrintDouble(4);
    u.getArrayComplete(Index,lambda,depth,dir,false,true,false);
//      if(dir==1)for(int i=0; i < I; i++) cout << lambda[i] <<"  "<< endl;
//      if(dir==1)M.print();
    M.solve(c,lambda);
//     if(dir==1)for(int i=0; i < I; i++) cout << c[i] <<"  "<< endl;
    u.storeArrayComplete(Index,c,depth,dir,false,true,true);
    prew.storeArrayComplete(Index,c,depth,dir,false,true,true);
    
    delete [] lambda;
    delete [] c;
  
}

void calcU_test(VectorSparseG& u,VectorSparseG& prew, IndexDimension Index, int depth, int dir){
        AdaptiveSparseGrid_Base * grid = u.getSparseGrid();
        
        // include hanging nodes
        PrewaveletMatrix_adaptiv_BlockStructure M(grid,Index,depth,dir,false); 
        
        int I = M.getSize();
        
        double lambda[I]={0};
        double c[I]={0};
        prew.getArrayComplete(Index,c,depth,dir, false, true, false);

       
        M.multiplication(c,lambda);


        
        u.storeArrayComplete(Index,c,depth,dir, true,true,true);
        prew.storeArrayComplete(Index,lambda,depth,dir, true,true,true);
        
        

    
}



void PA(VectorSparseG& u, VectorSparseG& w,int m, int dir, int T[DimensionSparseGrid], bool E[DimensionSparseGrid]){
AdaptiveSparseGrid_Base* grid = w.getSparseGrid();
bool* active = grid->getActiveTable();
int PrintDir =1;
int PrintTau = 8;
int PrintM=5;
    
for(int tau = m; tau>=0; tau--){
    w = 0.0;    

    
    bool exact[DimensionSparseGrid];
    int depths[DimensionSparseGrid];
    for(int i=0; i< DimensionSparseGrid; i++){
        depths[i]=T[i]+1;
        exact[i]=E[i];
    }
    depths[dir]=1;
    exact[dir]=true;

    

    // for all t(dir)=tau calculate Prewavelet-Decomposition in direction dir
    if(tau>0){    
        IteratorAllExact iter(w.getSparseGrid(),depths[0],depths[1],exact[0],exact[1]);
        while( iter.hasNext()){
            
            IndexDimension Index = *iter.getIndex();
            unsigned long k;
            u.getSparseGrid()->occupied(k,Index);
            if(active[k]){
                calcPrew_test(w,u,*iter.getIndex(),tau+1,dir,false);
            } else {
                u.setValue(Index,0.0);    
            }  
        }
    }

//     if(dir ==PrintDir && tau <=PrintTau){
//         u.PrintDouble(4);
//     }
    // 2. Substract interpolated prewavelets on coarse grid
    if(tau>0){
        for(int tprime=tau; tprime > 0; tprime--){
            // for all t(dir)=tprime-1
            for(int i=0; i < DimensionSparseGrid; i++){
                depths[i]=T[i];
            }
            depths[dir]=tprime-1;
            E[dir]=true;

            IteratorAllExact iter(w.getSparseGrid(),depths[0]+1,depths[1]+1,E[0],E[1]);
            while(iter.hasNext()){
                    IndexDimension I = *iter.getIndex();
        
                    IndexDimension L = I.nextLeft(dir,tau+1);
                    IndexDimension R = I.nextRight(dir,tau+1);

                    
                    bool* active = grid->getActiveTable();
                    unsigned long k;
                    double val= 0.0;
                    bool c = false;
                
                    if(grid->occupied(k,L)){
                        val = val - 0.6*w.getValue(L);
                        c = true;
                        //if(active[k]==false)u.setValue(L,0.0);

                    } 
                                                                  
                    if(grid->occupied(k,R)){
                        c = true;
                        val = val- 0.6*w.getValue(R);
                        //if(active[k]==false)u.setValue(R,0.0);
                    }

                    if(c){
                        grid->occupied(k,I);
                        if(active[k]||true){
                        w.setValue(I,val);
                        val = u.getValue(I)-val;
                        u.setValue(I,val);
                        }
                        
                    }
            }
        
        


            if(dir > 0){
                int t2=tprime-1;
                for(int t1=1; t1 <= m - (tprime-1); t1++){
                
                 IteratorAllExact iter(w.getSparseGrid(),t1+1,t2+1,true,true);
                
                 while(iter.hasNext()){
              
                    IndexDimension I = *iter.getIndex();
                    IndexDimension L = I.nextLeft(0);
                    IndexDimension R = I.nextRight(0);
                    IndexDimension LL = I.nextLeft(dir,tau+1);
                    IndexDimension RR = I.nextRight(dir,tau+1);
                    double val= 0.0;
                    unsigned long k;
               

                    AdaptiveSparseGrid_Base* grid = u.getSparseGrid();
                    if(grid->occupied(k,LL)==false && grid->occupied(k,RR)==false){
                      
                        val = val + 0.5*w.getValue(L);
                        val = val+ 0.5*w.getValue(R);
                        
                        grid->occupied(k,I);
                        if(active[k]||true){
                        w.setValue(I,val);
                        val = u.getValue(I)-val;
                        u.setValue(I,val);
                        }
                    } 
                } 
            }     
        }
        }
    }
/*
    if( m == PrintM && dir == PrintDir && tau <=PrintTau){
        cout << "print tau " <<tau << endl;
        u.PrintDouble(4);
        w.PrintDouble(4);
    }*/
    // Rekursion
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
            T[1]=100;
            E[1]=false;
        }
    }
            
}
    
    
}


void BPA(VectorSparseG& u,int m, int dir, int T[DimensionSparseGrid], bool E[DimensionSparseGrid]){
VectorSparseG w(*u.getSparseGrid());
int PrintDir = 3;
int PrintTau = 3;
int PrintM=2;


   
int depths[DimensionSparseGrid];
bool exact[DimensionSparseGrid];


 for(int tau = 0; tau<=m; tau++){
     int tiefe = 0;
 w =0.0;            
 if(dir==PrintDir&& m ==PrintM && tau == PrintTau ){
         u.PrintDouble(4);
         w.PrintDouble(4);
        } 
        
        if(dir > 0){
   
            int mlow = m - tau;
            
            if ( mlow > 0){
                T[0]=mlow;
                E[0]=false;
                
                T[1] = tau;
                E[1] = true;
                
                BPA(u,mlow,dir-1,T,E);
            }
            T[0]=100;
            E[0]=false;
        }

        
        
            
        
        
        
        // 2. Transform back in Direction dir
  
        for(int i=0; i< DimensionSparseGrid; i++){
            depths[i]=T[i]+1;
            exact[i]=E[i];
          
        }
        
        depths[dir]=1;
        exact[dir]=true;
               
                 if(dir==PrintDir&& m ==PrintM && tau == PrintTau ){
         u.PrintDouble(4);
         w.PrintDouble(4);
        }   

        if(tau>0){    
            IteratorAllExact iter(w.getSparseGrid(),depths[0],depths[1],exact[0],exact[1]);
            while( iter.hasNext()){
      
            calcU_test(w,u,*iter.getIndex(),tau+1,dir);
                
            }
        }
        
                 if(dir==PrintDir&& m ==PrintM && tau == PrintTau ){
         u.PrintDouble(4);
         w.PrintDouble(4);
        }   
    // 2. Substract interpolated prewavelets on coarse grid
    if(tau>0){
        for(int tprime=tau; tprime > 0; tprime--){
        T[dir]=tprime-1;
        E[dir]=true;
   
      
       
        IteratorAllExact iter(w.getSparseGrid(),T[0]+1,T[1]+1,E[0],E[1]);
        while(iter.hasNext()){
                IndexDimension I = *iter.getIndex();
                //cout << I.getDepth(0) << I.getDepth(1) << endl;
                //I.PrintCoord();
                
                IndexDimension L = I.nextLeft(dir,tau+1);
                IndexDimension R = I.nextRight(dir,tau+1);

                AdaptiveSparseGrid_Base* grid = w.getSparseGrid();
                unsigned long k;
                double val= 0.0;
                bool c = false;
              
                if(grid->occupied(k,L)){
                    val = val - 0.6*w.getValue(L);
                    
                    c = true;

                } 
                    

               if(grid->occupied(k,R)){
                    c = true;
                    val = val- 0.6*w.getValue(R);
               }


        
                if(c){
                if(tiefe < I.getDepth(0)) tiefe = I.getDepth(0);    
                w.setValue(I,val);
                val = u.getValue(I)+val;
                u.setValue(I,val);}
        }
        if(dir > 0&&tau>0){
            int t2=tprime-1;
            for(int t1=1; t1 <= m; t1++){
                
                 IteratorAllExact iter(w.getSparseGrid(),t1+1,t2+1,true,true);
                
                 while(iter.hasNext()){
                    //if(tau<2)iter.PrintCoordinates();
                    IndexDimension I = *iter.getIndex();
              
                    IndexDimension L = I.nextLeft(0);
                    
                    IndexDimension R = I.nextRight(0);


                    IndexDimension LL = I.nextLeft(dir,tau+1);
                    IndexDimension RR = I.nextRight(dir,tau+1);

                    double val= 0.0;
                    unsigned long k;
                    

                    AdaptiveSparseGrid_Base* grid = u.getSparseGrid();
                    if(I.getDepth(0)>tiefe && grid->occupied(k,LL)==false && grid->occupied(k,RR)==false){
                      
                        val = val + 0.5*w.getValue(L);
                        val = val+ 0.5*w.getValue(R);
                        w.setValue(I,val);
                        val = u.getValue(I)+val;
                        u.setValue(I,val);
                    } 
                 }
                
            }
        }
       }
 
    }
        
        
         if(dir==PrintDir && tau <= PrintTau ){
         u.PrintDouble(4);
         w.PrintDouble(4);
        }    
        
    

}
}


void semiadaptivegrid(AdaptiveSparseGrid* oldgrid){
    int maxdepthx = oldgrid->getMaxDepth(0);
    int maxdepthy = oldgrid->getMaxDepth(1);
    
    IteratorAllExact all(oldgrid,100,100);
    int summe = 0;
    while(all.hasNext()){
        IndexDimension Index = *all.getIndex();
        if(Index.getDepth(0)-1+Index.getDepth(1)-1 > summe) summe = Index.getDepth(0)-1+Index.getDepth(1)-1;
    }
    
    IteratorAllExact iterator(oldgrid,1,maxdepthy);
        while(iterator.hasNext()){
            IndexDimension Index = *iterator.getIndex();
            Index.replace(0,startUnitInterval);
            unsigned long k;
            IndexDimension point;
            point.replace(0,startUnitInterval);
            point = point.nextRight(0,maxdepthx);
            while(point.isNotAtBoundary()){
                Index = Index.nextRight(0,maxdepthx);
                if(oldgrid->occupied(k,point)&&Index.getDepth(0)-1+Index.getDepth(1)-1<=summe) oldgrid->AddPoint(Index);
                point = point.nextRight(0,maxdepthx);
            }
        }
}
    
void adddiagonal(AdaptivePrewaveletSparseGrid* grid){
   
    bool* active = grid->getActiveTable();
    IndexDimension Index;
    bool changed = true;
    unsigned long k;
    while(changed == true){
        int endint = grid->getMaximalOccupiedSecondTable();
        changed = false;
        for(int i=0; i < endint; i++){
            Index = grid->getIndexOfTable(i);
            if(active[i]){
                int depthx = Index.getDepth(0);
                int depthy = Index.getDepth(1);
                IndexDimension LL = Index.nextLeft(0,depthx).nextLeft(0,depthx);
                IndexDimension RR = Index.nextRight(0,depthx).nextRight(0,depthx);
                if(grid->occupied(k,LL)&& LL.isNotAtBoundary(0)&&active[k]==false){
                    IndexDimension Search = LL.nextLeft(1,depthy).nextLeft(1,depthy);
                    if(Search.isOutOfBoundary(1)==false){
                        if(grid->occupied(k,Search)&&active[k]){
                            grid->occupied(k,LL);
                            active[k]=true;
                            changed = true;
                        }
                    }
                    Search = LL.nextRight(1,depthy).nextRight(1,depthy);
                    if(Search.isOutOfBoundary(1)==false){
                        if(grid->occupied(k,Search)&&active[k]){
                            grid->occupied(k,LL);
                            active[k]=true;
                            changed = true;
                        }
                    }
                    
                        
                }
                LL = RR;
                if(grid->occupied(k,LL)&& LL.isNotAtBoundary(0)&&active[k]==false){
                    IndexDimension Search = LL.nextLeft(1,depthy).nextLeft(1,depthy);
                    if(Search.isOutOfBoundary(1)==false){
                        if(grid->occupied(k,Search)&&active[k]){
                            grid->occupied(k,LL);
                            active[k]=true;
                            changed = true;
                        }
                    }
                    Search = LL.nextRight(1,depthy).nextRight(1,depthy);
                    if(Search.isOutOfBoundary(1)==false){
                        if(grid->occupied(k,Search)&&active[k]){
                            grid->occupied(k,LL);
                            active[k]=true;
                            changed = true;
                        }
                    }
                    
                        
                }
            
           
            grid->completeGrid();                
        }
    }
    }
}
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
                    return true;
                    
                }
                
                
                Search2 = Search.nextLeft(0,depthx);
                if(grid->occupied(k,Search2)&&active[k]&&Search2.isOutOfBoundary(0)==false){
                    //Träger zweier Prewavelets überlappen sich
                    grid->occupied(k,Search);
                    active[k]=true;
                    return true;
                    
                }
                
                
                Search2 = Search.nextRight(0,depthx).nextRight(0,depthx);
                if(grid->occupied(k,Search2)&&active[k]&&Search2.isOutOfBoundary(0)==false){
                    //Träger zweier Prewavelets überlappen sich
                    grid->occupied(k,Search);
                    active[k]=true;
                    return true;
                }
                
                Search2 = Search.nextRight(0,depthx);
                if(grid->occupied(k,Search2)&&active[k]&&Search2.isOutOfBoundary(0)==false){
                    //Träger zweier Prewavelets überlappen sich
                    grid->occupied(k,Search);
                    active[k]=true;
                    return true;
                }
    }
    
    return returnvalue;
}

int RemoveCoupling2(AdaptivePrewaveletSparseGrid* grid){
    int count = 0;
    IndexDimension Index;
  
    bool* active = grid->getActiveTable();
    unsigned long k;
    bool changed = true;
    while(changed==true){
        changed=false;
        int endint = grid->getMaximalOccupiedSecondTable();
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
           
            
        }
         grid->completeGrid();
            
   
    }

       
    return count;
}

///////////////////////////////////////////////////////////////////
// 3) main
///////////////////////////////////////////////////////////////////

int main(int argc, char** argv) {
    
//Variante 1: alle Punkte im semiadaptivegrid sind aktive Knoten
//Variante 2: die genauen Werte auf den hanging nodes sind bekannt

AdaptivePrewaveletSparseGrid ugrid;  
AdaptiveSparseGrid testgrid;
AdaptiveSparseGrid prewgrid;
AdaptiveSparseGrid FullGrid;
IndexDimension centerPoint;
int gridversion = 0;
if(argc > 1){
    gridversion = *argv[1]- '0';
}


if(gridversion == 0){
ugrid.AddRecursiveSonsOfPoint(centerPoint,1);
ugrid.AddPoint(centerPoint.leftSon(0).leftSon(1),1);

// ugrid.completeGrid();
// ugrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0),1);
// ugrid.completeGrid();
// ugrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).rightSon(1),1);
// ugrid.completeGrid();
// // // 
// ugrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).rightSon(1).rightSon(1),1);
// ugrid.completeGrid();
// ugrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0),1);
ugrid.completeGrid();



prewgrid.AddRecursiveSonsOfPoint(centerPoint,1);
prewgrid.AddPoint(centerPoint.leftSon(0).leftSon(1),1);
// prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0),1);
// prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).rightSon(1),1);
// prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).rightSon(1).rightSon(1),1);
// prewgrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0),1);
prewgrid.completeGrid();
}
if(gridversion==3) {
    IndexDimension Index = centerPoint;
    bool linksrechts[5]={0,0,0,0,0};
//     for(int i=0; i<5;i++)linksrechts[i]=1;
    int dirs[5]={1,1,1,1,1};
//     for(int i=0; i<5;i++)dirs[i]=0;
    IndexDimension Index2 = centerPoint;
    ugrid.AddRecursiveSonsOfPoint(Index,1);
    prewgrid.AddRecursiveSonsOfPoint(Index,1);
    ugrid.completeGrid();
    
   
    for(int i=0; i <2; i++){
            
        if(linksrechts[i]==0){ Index = Index.rightSon(1);
             ugrid.AddRecursiveSonsOfPoint(Index,1);
             ugrid.completeGrid();
             prewgrid.AddRecursiveSonsOfPoint(Index,1);
             prewgrid.completeGrid();
        }
        if(linksrechts[i]==0){ Index2 = Index2.leftSon(0);
             ugrid.AddRecursiveSonsOfPoint(Index2,1);
             prewgrid.AddRecursiveSonsOfPoint(Index2,1);
             ugrid.completeGrid();
             prewgrid.completeGrid();
        }
      
        

       
    
    }
   // prewgrid.AddRecursiveSonsOfPoint(centerPoint,1);
   // prewgrid.AddRecursiveSonsOfPoint(Index,1);
   
   
    
}
if(gridversion==1){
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
//     ugrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).leftSon(1).leftSon(1),1);
//     ugrid.completeGrid();
    prewgrid.AddRecursiveSonsOfPoint(centerPoint,1);prewgrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0),1);
    prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0),1);
    prewgrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0).rightSon(1),1);
 
    prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).leftSon(1),1);
    prewgrid.completeGrid();
     prewgrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0).rightSon(1).rightSon(1),1);
//  
//     prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).leftSon(1).leftSon(1),1);
    prewgrid.completeGrid();


}
if(gridversion==2){
    ugrid.AddRecursiveSonsOfPoint(centerPoint,1);
    ugrid.completeGrid();
    prewgrid.AddRecursiveSonsOfPoint(centerPoint,1);
    prewgrid.completeGrid();
}
if(gridversion==4){
    ugrid.AddRecursiveSonsOfPoint(centerPoint,1);
        ugrid.completeGrid();
    ugrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0),1);
    ugrid.completeGrid();
    ugrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0),1);
    ugrid.completeGrid();
    ugrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0).rightSon(1),1);
    ugrid.completeGrid();
//     ugrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).leftSon(1),1);
//     ugrid.completeGrid();
//      ugrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0).rightSon(1).rightSon(1),1);
//      ugrid.completeGrid();
      ugrid.completeGrid();
//   
    prewgrid.AddRecursiveSonsOfPoint(centerPoint,1);
    prewgrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0),1);
    prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0),1);
    prewgrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0).rightSon(1),1);
 
//     prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).leftSon(1),1);
//         prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).leftSon(1).leftSon(1),1);
//     prewgrid.completeGrid();
//      prewgrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0).rightSon(1).rightSon(1),1);
//       prewgrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0).rightSon(1).rightSon(1).rightSon(1),1);
//  
//     prewgrid.AddRecursiveSonsOfPoint(centerPoint.rightSon(0).leftSon(1).leftSon(1),1);
    prewgrid.completeGrid();


}

if(gridversion == 5){
    ugrid.AddPoint(centerPoint.leftSon(0).leftSon(1).leftSon(0).leftSon(1));
     ugrid.AddPoint(centerPoint.rightSon(0).rightSon(1).rightSon(0).rightSon(1));
    prewgrid.CopyPoints(&ugrid);
    prewgrid.completeGrid();
    ugrid.completeGrid();
}
IteratorAllExact all(&ugrid,100,100,false,false);
while(all.hasNext()){
    IndexDimension Index = *all.getIndex();
    testgrid.AddPoint(Index);
}
testgrid.completeGrid();


/*
ugrid.PrintActiveHanging(4);
cout << "Anzahl alle Knoten" << ugrid.getNumberOfAllNodes() << endl;
cout << "davon aktiv " << ugrid.getNumberOfActiveNodes() << endl;
//semiadaptivegrid(&ugrid);
testgrid.PrintActiveHanging(4);
ugrid.PrintActiveHanging(4);
cout << "Anzahl alle Knoten" << ugrid.getNumberOfAllNodes() << endl;
cout << "davon aktiv " << ugrid.getNumberOfActiveNodes() << endl;*/


 VectorSparseG u(ugrid);
 VectorSparseG prew(prewgrid);
 VectorSparseG prewvergleich(ugrid);
 VectorSparseG uvergleich(ugrid);
 
 
 
 Coordinate X(prewgrid,0);
 Coordinate Y(prewgrid,1);
 
 FullGrid.AddRecursiveSonsOfPoint(centerPoint,1);
 IndexDimension startPoint;
 startPoint.replace(0,startUnitInterval);
 startPoint.replace(1,startUnitInterval);
 fullgrid2(6,FullGrid,startPoint,1);
 FullGrid.completeGrid();

 
 VectorSparseG prewtest(FullGrid);
 VectorSparseG utest(FullGrid);
 

 
 IteratorObject inner;
//  prew = 1.0 | inner;

 prew.setValue(centerPoint.leftSon(0).leftSon(1),1.0);
 prewtest = prew;
 prewvergleich = prew;
 prew.PrintDouble(3);
 
 calcU2D(prewtest,utest);
 IteratorActive active(u.getSparseGrid());
 utest.PrintDouble(3);
 u = utest;
//  while(active.hasNext()){
//      u.setValue(*active.getIndex(),utest.getValue(*active.getIndex()));
//  }

 
 uvergleich = u;

 

 prew = 0.0;
 int T[2];
 T[0] = 100;
 T[1] = 100;
 bool E[2];
 E[0] = false;
 E[1] = false;
   
 VectorSparseG w(ugrid);  
 u.PrintDouble(4);
 PA(u,w,9,1,T,E);
 prew = u;
//  u.PrintDouble(4);
 //prewvergleich.PrintDouble(4);
 //prew.PrintDouble(4);
 
 
 VectorSparseG d(ugrid);
 
 d = prewvergleich-u;
 cout << L_infty(d) << endl;
//  u = 0.0;
//  u = prew;
//  BPA(u,6,1,T,E);
//  u.PrintDouble(4);
// 
//  d = u- uvergleich;
// 
//  cout << L_infty(d) << endl;
 ugrid.PrintActiveHanging(4);

 cout << " END --------------------" << endl;
 return 1;
}
