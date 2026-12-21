#include <iostream>
#include <fstream>
#include <math.h>
#include <stdio.h> 
//test NOW
using namespace std;

#include "source/sparseEXPDE.h" 

//////////////////////////////////////////////////////////////////
// 1) Fullgrid Operations
// 2) new Iterators and Calculation of Coefficients on Sparsegrids in one Dimension
// 3) Algorithms
// 4) Main
//////////////////////////////////////////////////////////////////


/////////////////////////////////////////////////////////////////////
// 1) Operations on fullgrid -> only for test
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
}*/
  
//2) new Iterators for Algorithm and Calculation of coefficients
/*class IteratorCross{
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
        

        
          
        
};*/

/*void calcU2D(VectorSparseG& prew, VectorSparseG& u){


  IteratorCross IterY(prew.getSparseGrid(),1);
  //IterY.PrintCoordinates();

  while(IterY.hasNext()){
        calcU(&prew,&u,*IterY.getIndex(),0);
  }

  IterY.reset();


  prew = u;

  IteratorCross IterX(prew.getSparseGrid(),0);

 int count =0;
   while(IterX.hasNext()){

        calcU(&prew,&u,*IterX.getIndex(),1);
  }

  IterX.reset();
}*/

/*void calcPrew2D(VectorSparseG& prew, VectorSparseG &u){
  IteratorCross IterY(prew.getSparseGrid(),1);
  
  while(IterY.hasNext()){
        calcPrew(prew,u,*IterY.getIndex(),0);
  }
  
  
  
  IteratorCross IterX(prew.getSparseGrid(),0);
  
  u = prew;
 
  while(IterX.hasNext()){
        calcPrew(prew,u,*IterX.getIndex(),1);
  }
  
  
}*/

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
            if(Index.isNotAtBoundary()&& ActiveTable[i] ){i++; return true;}
            
            i++;
        }
        i++;
        if(i>end) return false;
        return false;
    }
    void reset(){
        i =0;
        Index = grid->getIndexOfTable(i);
    }
    
    void PrintCoordinates(){
        cout << Index.coordinate(0) << "   " << Index.coordinate(1) << endl;
    }
        
   
        

};

/*class IteratorAllExact{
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
        
   
        

        
          
        
};*/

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

///////////////////////////////////////////////////////////////////
// 3) Algorithms of Numerical Algorithm Paper (Pflaum and Hartmann)
///////////////////////////////////////////////////////////////////



void PA(VectorSparseG& u, int m, int dir, int T[DimensionSparseGrid], bool E[DimensionSparseGrid]){
VectorSparseG w(*u.getSparseGrid());
int PrintDir =3;
int PrintTau = 4;
int PrintM=4;
    
for(int tau = m; tau>=0; tau--){
    w = 0.0;
    
    if(dir==PrintDir&& tau ==PrintTau && m ==PrintM){
        //u.PrintDouble(4);
        w.PrintDouble(4);
        
    }
    
    bool exact[DimensionSparseGrid];
    int depths[DimensionSparseGrid];
    for(int i=0; i< DimensionSparseGrid; i++){
        depths[i]=T[i]+1;
        exact[i]=E[i];
    }
    depths[dir]=1;
    exact[dir]=true;


    if(tau>0){    
    IteratorAllExact iter(w.getSparseGrid(),depths[0],depths[1],exact[0],exact[1]);
    while( iter.hasNext()){
     
        calcPrew_test(w,u,*iter.getIndex(),tau+1,dir);
    

    
    }
    }
     if(dir==PrintDir&& tau ==PrintTau && m ==PrintM){
         //u.PrintDouble(5);
         w.PrintDouble(5);
         
    }

    // 2. Substract interpolated prewavelets on coarse grid
    if(tau>0){
        for(int tprime=tau; tprime > 0; tprime--){
        T[dir]=tprime-1;
        E[dir]=true;
        
       // if(dir==1){E[0]=false;}
       // if(dir ==0){E[1]=true;}
        
       
      
       
        IteratorAllExact iter(w.getSparseGrid(),T[0]+1,T[1]+1,E[0],E[1]);
        while(iter.hasNext()){
                IndexDimension I = *iter.getIndex();
                //cout << I.getDepth(0) << I.getDepth(1) << endl;
                //I.PrintCoord();
                
                IndexDimension L = I.nextLeft(dir,tau+1);
                IndexDimension R = I.nextRight(dir,tau+1);
               /*  if(dir==PrintDir&& tau ==PrintTau&& m ==PrintM ){iter.PrintCoordinates();
                    L.PrintCoord();
                    cout << w.getValue(L) << endl;
                    cout << I.getDepth(dir_x) << endl;
                    R.PrintCoord();
                    dir_x = 0;
                }*/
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

          

              
        
                if(c){ w.setValue(I,val);
                val = u.getValue(I)-val;
                u.setValue(I,val);}
        }
      
      
    if(dir==PrintDir&& tau ==PrintTau && m ==PrintM){//u.PrintDouble(4);
        w.PrintDouble(4);
        
    }

        if(dir > 0&&tau>0){
            int t2=tprime-1;
            for(int t1=1; t1 <= m - (tprime-1); t1++){
                
                 IteratorAllExact iter(w.getSparseGrid(),t1+1,t2+1,true,true);
                
                 while(iter.hasNext()){
                    //if(tau<2)iter.PrintCoordinates();
                    IndexDimension I = *iter.getIndex();
                   // if(dir==PrintDir && tau==PrintTau && m == PrintM) iter.PrintCoordinates();
                    //I.PrintCoord();

                    IndexDimension L = I.nextLeft(0);
                    
                    IndexDimension R = I.nextRight(0);


                    IndexDimension LL = I.nextLeft(dir,tau+1);
                    IndexDimension RR = I.nextRight(dir,tau+1);

                    double val= 0.0;
                    unsigned long k;
                    bool c = false;

                    AdaptiveSparseGrid_Base* grid = u.getSparseGrid();
                    if(grid->occupied(k,LL)==false){
                        val = val + 0.5*w.getValue(L);
                        c = true;

                    } 


                    if(grid->occupied(k,RR)==false){
                        c = true;
                        val = val+ 0.5*w.getValue(R);

                    } 


                    //val = 0.5*w.getValue(L)+ 0.5*w.getValue(R);
                    if(c){
                        w.setValue(I,val);
                        val = u.getValue(I)-val;
                        u.setValue(I,val);
                    }
                 }
                
            }
        }
            
    }
  
    }
     if(dir==PrintDir&& tau ==PrintTau&& m ==PrintM ){//u.PrintDouble(4);
         w.PrintDouble(4);
         
    }

    // Rekursion
    T[0] = 100;
    E[0] = false;
    if(dir > 0){
        int mlow = m - tau;
        
        if ( mlow > 0){
            T[0]=mlow;
            E[0]=false;
            T[1] = tau;
          
            E[1] = true;
            
            PA(u,mlow,dir-1,T,E);
        }
    }
            
        
}
    
    
}



void BPA(VectorSparseG& u,int m, int dir, int T[DimensionSparseGrid], bool E[DimensionSparseGrid],int depth){
VectorSparseG w(*u.getSparseGrid());
int PrintDir = 3;
int PrintTau = 1;
int PrintM=2;
   
int depths[DimensionSparseGrid];
bool exact[DimensionSparseGrid];


 for(int tau = 0; tau<=m; tau++){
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
                
                BPA(u,mlow,dir-1,T,E,depth);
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
            if(dir==PrintDir&& m ==PrintM && tau == PrintTau )iter.PrintCoordinates();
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
        
         if(dir==PrintDir&& m ==PrintM && tau == PrintTau ){
             cout << "T[dir]  " << T[dir] << endl;
             cout << "E[dir]  "<< E[dir] << endl;
         }
       //if(dir ==0){E[1]=true;}
        
       
      
       
        IteratorAllExact iter(w.getSparseGrid(),T[0]+1,T[1]+1,E[0],E[1]);
        while(iter.hasNext()){
                IndexDimension I = *iter.getIndex();
                //cout << I.getDepth(0) << I.getDepth(1) << endl;
                //I.PrintCoord();
                
                IndexDimension L = I.nextLeft(dir,tau+1);
                IndexDimension R = I.nextRight(dir,tau+1);
               /*  if(dir==PrintDir&& tau ==PrintTau&& m ==PrintM ){iter.PrintCoordinates();
                    L.PrintCoord();
                    cout << w.getValue(L) << endl;
                    cout << I.getDepth(dir_x) << endl;
                    R.PrintCoord();
                    dir_x = 0;
                }*/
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

          

              
        
                if(c){ w.setValue(I,val);
                val = u.getValue(I)+val;
                u.setValue(I,val);}
        }
        if(dir > 0&&tau>0){
            int t2=tprime-1;
            for(int t1=1; t1 <= m - (tprime-1); t1++){
                
                 IteratorAllExact iter(w.getSparseGrid(),t1+1,t2+1,true,true);
                
                 while(iter.hasNext()){
                    //if(tau<2)iter.PrintCoordinates();
                    IndexDimension I = *iter.getIndex();
                   // if(dir==PrintDir && tau==PrintTau && m == PrintM) iter.PrintCoordinates();
                    //I.PrintCoord();

                    IndexDimension L = I.nextLeft(0);
                    
                    IndexDimension R = I.nextRight(0);


                    IndexDimension LL = I.nextLeft(dir,tau+1);
                    IndexDimension RR = I.nextRight(dir,tau+1);

                    double val= 0.0;
                    unsigned long k;
                    bool c = false;

                    AdaptiveSparseGrid_Base* grid = u.getSparseGrid();
                    if(grid->occupied(k,LL)==false){
                        val = val + 0.5*w.getValue(L);
                        c = true;

                    } 


                    if(grid->occupied(k,RR)==false){
                        c = true;
                        val = val+ 0.5*w.getValue(R);

                    } 


                    //val = 0.5*w.getValue(L)+ 0.5*w.getValue(R);
                    if(c){
                        w.setValue(I,val);
                        val = u.getValue(I)+val;
                        u.setValue(I,val);
                    }
                 }
                
            }
        }
       }
 
    }
        
        
         if(dir==PrintDir&& m ==PrintM && tau == PrintTau ){
         u.PrintDouble(4);
         w.PrintDouble(4);
        }    
        
    

}
}

            


///////////////////////////////////////////////////////////////////
// 4) main
///////////////////////////////////////////////////////////////////

int main(int argc, char** argv) {
    


  int depth = 1;

  //adaptiveSGrid.AddRecursiveSonsOfPoint(centerPoint,depth);

  AdaptiveSparseGrid adaptiveSGrid;
  AdaptiveSparseGrid fullGrid;
  IndexDimension centerPoint;
  


  
  fullGrid.AddRecursiveSonsOfPoint(centerPoint,depth);
 
  
  adaptiveSGrid.AddRecursiveSonsOfPoint(centerPoint,depth);
  adaptiveSGrid.AddRecursiveSonsOfPoint(centerPoint,1);
 //  adaptiveSGrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0).leftSon(1),1);
  
   fullgrid(centerPoint,4,fullGrid,0);
   fullGrid.completeGrid();

    adaptiveSGrid.completeGrid();
 // adaptiveSGrid.AddRecursiveSonsOfPoint(centerPoint.leftSon(0).leftSon(0),1);
   
  
  
  
  VectorSparseG u(adaptiveSGrid);
  VectorSparseG prew(adaptiveSGrid);
  VectorSparseG prew_vergleich(adaptiveSGrid);
 
  


  
  
  VectorSparseG prewtest(fullGrid);
  VectorSparseG utest(fullGrid);
  Coordinate X(fullGrid,0);
  Coordinate Y(fullGrid,1);
  
  IteratorObject inner;
  prew = 1.0 | inner;
  IteratorActive activeiter(&adaptiveSGrid);
   while(activeiter.hasNext()){
       prewtest.setValue(*activeiter.getIndex(), prew.getValue(*activeiter.getIndex()));
   }

  
  calcU2D(prewtest,utest);
  u= utest;
  u.PrintDouble(4);
 

  prew_vergleich = prewtest;
  prew_vergleich.PrintDouble(4);
  u = prew_vergleich;
    
  int T[2];
  T[0] = 100;
  T[1] = 100;
  bool E[2];
  E[0] = false;
  E[1] = false;
  
  
 BPA(u,2,1,T,E,2);
 u.PrintDouble(4);


 VectorSparseG d(adaptiveSGrid);
 d = u - prew_vergleich;
 cout << L_infty(d) << endl;
 
 
 BPA(u,2,1,T,E,depth);
 d = u - utest;
 cout << L_infty(d) << endl;
 

 
 cout << " END --------------------" << endl;
 return 1;
}
