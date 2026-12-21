#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdio>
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



///////////////////////////////////////////////////////////////////////////////////
// Iterator etc.
///////////////////////////////////////////////////////////////////////////////////

void adddiagonal(AdaptivePrewaveletSparseGrid* grid){
   
    bool* active = grid->getActiveTable();
    IndexDimension Index;
    bool changed = true;
    unsigned long k;
    while (changed) {
        int endint = grid->getMaximalOccupiedSecondTable();
        changed = false;
        for (int i = 0; i < endint; i++) {
            Index = grid->getIndexOfTable(i);
            if (active[i]) {
                int depthx = Index.getDepth(0);
                int depthy = Index.getDepth(1);
                IndexDimension LL = Index.nextLeft(0, depthx).nextLeft(0, depthx);
                IndexDimension RR = Index.nextRight(0, depthx).nextRight(0, depthx);
                if (grid->occupied(k, LL) && LL.isNotAtBoundary(0) && !active[k]) {
                    IndexDimension Search = LL.nextLeft(1, depthy).nextLeft(1, depthy);
                    if (!Search.isOutOfBoundary(1)) {
                        if (grid->occupied(k, Search) && active[k]) {
                            grid->occupied(k, LL);
                            active[k] = true;
                            changed = true;
                        }
                    }
                    Search = LL.nextRight(1, depthy).nextRight(1, depthy);
                    if (!Search.isOutOfBoundary(1)) {
                        if (grid->occupied(k, Search) && active[k]) {
                            grid->occupied(k, LL);
                            active[k] = true;
                            changed = true;
                        }
                    }


                }
                LL = RR;
                if (grid->occupied(k, LL) && LL.isNotAtBoundary(0) && !active[k]) {
                    IndexDimension Search = LL.nextLeft(1, depthy).nextLeft(1, depthy);
                    if (!Search.isOutOfBoundary(1)) {
                        if (grid->occupied(k, Search) && active[k]) {
                            grid->occupied(k, LL);
                            active[k] = true;
                            changed = true;
                        }
                    }
                    Search = LL.nextRight(1, depthy).nextRight(1, depthy);
                    if (!Search.isOutOfBoundary(1)) {
                        if (grid->occupied(k, Search) && active[k]) {
                            grid->occupied(k, LL);
                            active[k] = true;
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


    AdaptiveSparseGrid_Base *grid;
    IndexDimension Index;

    unsigned long i;
    unsigned long end;


public:


    explicit IteratorActive(AdaptiveSparseGrid_Base *adaptiveSGrid) : grid(adaptiveSGrid) {


        end = grid->getMaximalOccupiedSecondTable();
        i = 0;
        Index = grid->getIndexOfTable(i);


    }
  
  
        
        
    IndexDimension* getIndex(){return &Index;}
    bool hasNext(){
        bool* ActiveTable = grid->getActiveTable();
        while(i < end) {

            Index = grid->getIndexOfTable(i);
            if (Index.isNotAtBoundary() && ActiveTable[i]) {
                i++;
                return true;
            }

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

bool checkoverlap(AdaptivePrewaveletSparseGrid* grid, IndexDimension Search) {
    unsigned long k;
    bool *active = grid->getActiveTable();

    int depthx = Search.getDepth(0);
    bool returnvalue = false;

    if (grid->occupied(k, Search) && !active[k] && !Search.isOutOfBoundary(1)) {
        IndexDimension Search2 = Search.nextLeft(0, depthx).nextLeft(0, depthx);
        if (grid->occupied(k, Search2) && active[k] && !Search2.isOutOfBoundary(0)) {
            //Träger zweier Prewavelets überlappen sich
            grid->occupied(k, Search);
            active[k] = true;
            return true;

        }


        Search2 = Search.nextLeft(0, depthx);
        if (grid->occupied(k, Search2) && active[k] && !Search2.isOutOfBoundary(0)) {
            //Träger zweier Prewavelets überlappen sich
            grid->occupied(k, Search);
            active[k] = true;
            return true;

        }


        Search2 = Search.nextRight(0, depthx).nextRight(0, depthx);
        if (grid->occupied(k, Search2) && active[k] && !Search2.isOutOfBoundary(0)) {
            //Träger zweier Prewavelets überlappen sich
            grid->occupied(k, Search);
            active[k] = true;
            return true;
        }

        Search2 = Search.nextRight(0, depthx);
        if (grid->occupied(k, Search2) && active[k] && !Search2.isOutOfBoundary(0)) {
            //Träger zweier Prewavelets überlappen sich
            grid->occupied(k, Search);
            active[k] = true;
            return true;
        }
    }
    
    return returnvalue;
}

int RemoveCoupling2(AdaptivePrewaveletSparseGrid* grid) {
    int count = 0;
    IndexDimension Index;
    bool *active = grid->getActiveTable();

    bool changed = true;
    while (changed) {
        changed = false;
        int endint = grid->getMaximalOccupiedSecondTable();
        for (int i = 0; i < endint; i++) {
            Index = grid->getIndexOfTable(i);
            int depthy = Index.getDepth(1);

            if (active[i]) {
                IndexDimension Search = Index.nextLeft(1, depthy).nextLeft(1, depthy);
                if (!changed) {
                    changed = checkoverlap(grid, Search);
                } else {
                    checkoverlap(grid, Search);
                }

                Search = Index.nextRight(1, depthy).nextRight(1, depthy);
                if (!changed) {
                    changed = checkoverlap(grid, Search);
                } else {
                    checkoverlap(grid, Search);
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
 IndexDimension centerPoint;
AdaptiveSparseGrid ugrid;
ugrid.AddRecursiveSonsOfPoint(centerPoint,2);
ugrid.completeGrid();


AdaptiveSparseGrid prewgrid;
prewgrid.AddRecursiveSonsOfPoint(centerPoint,2);
prewgrid.completeGrid();
AdaptiveSparseGrid FullGrid;

int gridversion = 1;
if(argc > 1){
    gridversion = *argv[1]- '0';
}


/*GridVersion version(&ugrid);
version.complete(gridversion);

GridVersion version_prew(&prewgrid);
version_prew.complete(gridversion);*/





ugrid.PrintActiveHanging(4);
cout << "Anzahl alle Knoten" << ugrid.getNumberOfAllNodes() << endl;
cout << "davon aktiv " << ugrid.getNumberOfActiveNodes() << endl;
//complete_semiadaptivegrid(&ugrid);

ugrid.PrintActiveHanging(4);
cout << "Anzahl alle Knoten" << ugrid.getNumberOfAllNodes() << endl;
cout << "davon aktiv " << ugrid.getNumberOfActiveNodes() << endl;


 VectorSparseG u(ugrid);
 VectorSparseG prew(ugrid);
 VectorSparseG prewvergleich(ugrid);
 VectorSparseG uvergleich(ugrid);


/* Coordinate X(prewgrid,0);
 Coordinate Y(prewgrid,1);*/


 fullgrid(6,FullGrid);

 FullGrid.completeGrid();
 FullGrid.PrintActiveHanging(4);
 VectorSparseG prewtest(FullGrid);
 VectorSparseG utest(FullGrid);


 IteratorObject inner;
 prew = 1.0 | inner;
 prewtest = prew;
 prewvergleich = prew;
 
 
 calcU2D(prewtest,utest);
 IteratorActive active(u.getSparseGrid());
 u = 0.0;
 while(active.hasNext()){
     u.setValue(*active.getIndex(),utest.getValue(*active.getIndex()));
 }
 u.PrintDouble(5);
 
 uvergleich = u;
//  VectorSparseG w(ugrid);  
//  SparseGridOperation_Prewavelet::calcPrew(prew,u);


 u.PrintDouble(4);
 prewvergleich.PrintDouble(4);
 prew.PrintDouble(4);
 //prew.PrintDouble(4);
 
 prew = prewvergleich;
 VectorSparseG d(ugrid);
 
 d = prewvergleich-prew;
 //  cout << L_infty(d) << endl;
 u = 0.0;
 prew = 0.0;
 prew = 1.0 | inner;
SparseGridOperation_Prewavelet::calcU(prew,u);
u.PrintDouble(4);
uvergleich.PrintDouble(4);
 d = u- uvergleich;
 
  cout << L_infty(d) << endl;
 //ugrid.PrintActiveHanging(4);

 cout << " END --------------------" << endl;
 return 1;
}
