// ------------------------------------------------------------
// sollte eigentlich funktionieren, aber irgendwo ist noch ein bug
//ist aber auch nicht gut umgesetzt
// ------------------------------------------------------------

#include <iostream>
#include <fstream>
#include <math.h>
#include <stdio.h> 
//test NOW
using namespace std;

#include "../../source/sparseEXPDE.h"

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
  double h = 1.0 / (double(1 << (depth)));
  AdaptiveSparseGrid_Base *grid = u.getSparseGrid();
  for(unsigned long k = 0; k < grid->getMaximalOccupiedSecondTable();  k++){

      IndexDimension Index = grid->getIndexOfTable(k);
      if(Index.getDepth(0)>0 && Index.getDepth(1)>0) {
          double N = u.getValue(Index.nextLeft(1, depth));
          double S = u.getValue(Index.nextRight(1, depth));
          double E = u.getValue(Index.nextLeft(0, depth));
          double W = u.getValue(Index.nextRight(0, depth));

          double SE = u.getValue(Index.nextRight(1, depth).nextLeft(0, depth));
          double SW = u.getValue(Index.nextRight(1, depth).nextRight(0, depth));
          double NE = u.getValue(Index.nextLeft(1, depth).nextLeft(0, depth));
          double NW = u.getValue(Index.nextLeft(1, depth).nextRight(0, depth));

          double C = u.getValue(k);
          double val = ((h * h) / 36.0) * (4.0 * (N + S + E + W) + (SE + SW + NE + NW) + 16.0 * C);
          Ax.setValue(k, val);
      }
  }

}

  
void nodalmultiplication(VectorSparseG& u, VectorSparseG& Ax, int depth)
{
    double h = 1.0 / (double(1 << (depth)));
    AdaptiveSparseGrid_Base *grid = u.getSparseGrid();
    for(unsigned long k = 0; k < grid->getMaximalOccupiedSecondTable();  k++){

        IndexDimension Index = grid->getIndexOfTable(k);
        if(Index.getDepth(0)>0 && Index.getDepth(1)>0) {
            double N = u.getValue(Index.nextLeft(1, depth));
            double S = u.getValue(Index.nextRight(1, depth));
            double E = u.getValue(Index.nextLeft(0, depth));
            double W = u.getValue(Index.nextRight(0, depth));

            double SE = u.getValue(Index.nextRight(1, depth).nextLeft(0, depth));
            double SW = u.getValue(Index.nextRight(1, depth).nextRight(0, depth));
            double NE = u.getValue(Index.nextLeft(1, depth).nextLeft(0, depth));
            double NW = u.getValue(Index.nextLeft(1, depth).nextRight(0, depth));

            double C = u.getValue(k);
            double val = (1.0 / 3.0) * (-N - NE - E - SE - S - SW - W - NW + 8.0 * C);
            Ax.setValue(k, val);
        }
    }

      
 
};


void GaussSeidel(VectorSparseG& u, VectorSparseG& f,  int depth)
{

    AdaptiveSparseGrid_Base *grid = u.getSparseGrid();
    for(unsigned long k = 0; k < grid->getMaximalOccupiedSecondTable();  k++){

        IndexDimension Index = grid->getIndexOfTable(k);
        if(Index.getDepth(0)>0 && Index.getDepth(1)>0) {
            double N = u.getValue(Index.nextLeft(1, depth));
            double S = u.getValue(Index.nextRight(1, depth));
            double E = u.getValue(Index.nextLeft(0, depth));
            double W = u.getValue(Index.nextRight(0, depth));

            double SE = u.getValue(Index.nextRight(1, depth).nextLeft(0, depth));
            double SW = u.getValue(Index.nextRight(1, depth).nextRight(0, depth));
            double NE = u.getValue(Index.nextLeft(1, depth).nextLeft(0, depth));
            double NW = u.getValue(Index.nextLeft(1, depth).nextRight(0, depth));

            double F = f.getValue(k);

            double val = 3.0/8.0*(F-(-N-NE-E-SE-S-SW-W-NW)*1.0/3.0);


            u.setValue(k, val);
        }
    }

};


void fullgrid(int depth, AdaptiveSparseGrid& adaptiveSGrid){
      IndexDimension pointL;
      pointL.replace(0,0);
      pointL.replace(1,0);

      IndexDimension pointR;
      pointR.replace(0,1);
      pointR.replace(1,1);

      Depth T(depth);

    for (RectangularIterator iter(pointL,pointR,T); iter.goon(); ++iter) {
        IndexDimension iterIndex = iter.getIndex();
        adaptiveSGrid.AddPoint(iterIndex);
    }

}




///////////////////////////////////////////////////////////////////
// 5) main
///////////////////////////////////////////////////////////////////

int main(int argc, char** argv) {
   // assert(DimensionSparseGrid == 2);


    int depth;

    double linfty_old = 1.0;
    for (int k = 0; k < 9; k++) {


        depth = k;
        IndexDimension centerPoint;
        AdaptiveSparseGrid adaptiveSGrid;
        fullgrid(depth, adaptiveSGrid);

        //adaptiveSGrid.completeGrid();







        VectorSparseG uExact(adaptiveSGrid);


        VectorSparseG uSG(adaptiveSGrid);
        VectorSparseG u(adaptiveSGrid);
        VectorSparseG r(adaptiveSGrid);
        VectorSparseG f(adaptiveSGrid);
        VectorSparseG g(adaptiveSGrid);
        VectorSparseG d(adaptiveSGrid);
        VectorSparseG nodal(adaptiveSGrid);

        Coordinate X(adaptiveSGrid, 0);
        Coordinate Y(adaptiveSGrid, 1);


        SinFunctor SinFunc;
        Functor<SinFunctor> Sin(SinFunc);

        SinHFunctor SinHFunc;
        Functor<SinHFunctor> SinH(SinHFunc);


        ExpFunctor ExpFunc;
        Functor<ExpFunctor> Exp(ExpFunc);




        d = 1.0;
        int numberGridPoints = product(d, d);
        cout << "\n level " << depth << endl;
        cout << " number of grid points " << numberGridPoints << endl;
        d = 0.0;
        g = 0.0;
        r = 0.0;
        f = 0.0;
        u = 0.0;
        uSG = 0.0;


        //uExact = 1.0;
        //f = 0.0;

        // löse -laplace(u)=f
        uExact = Sin(M_PI* X ) * Sin( M_PI*Y);
        f =  2.0*M_PI*M_PI*uExact;

        nodalmultiplication_helm(f, nodal, depth);


        f = 0.0;
        f = nodal;
        nodal = 0.0;








        double linfty = 1.0;
        VectorSparseG xstart(adaptiveSGrid);


        xstart = 0.0;
        for (int jj = 0; jj < 100; jj++) {
            GaussSeidel(xstart, f, depth);

        }



        u = xstart;
        d = uExact - u;




        double h = 1.0 / (double(1 << (depth)));

        cout << "depth :" << depth << endl;
        cout << " h: " << h << endl;

        cout << " discretization error: maximum-norm: " << (L_infty(d)) << endl;
        cout << " max-norm_old / max-norm: " << linfty_old / L_infty(d) << "\n" << endl;
        linfty_old = L_infty(d);


        cout << endl;
        cout << " Ende! " << endl;
    }
}

