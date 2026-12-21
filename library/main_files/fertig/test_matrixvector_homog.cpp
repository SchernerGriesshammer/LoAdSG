//
// Created by scherner on 19.04.21.
//
#include "../../source/sparseEXPDE.h"

// Teste matrixvector-multiplication auf dünnem Gitter
// für Nullrand

int main(int argc, char **argv) {

    for (int level = 1; level < 3; level++) {


        cout << "---------------------------------------------------------" << endl;
        cout << "level " << level << endl;


        AdaptiveSparseGrid grid;
        fullgrid(level + 1, grid);
        grid.completeGrid();


        IndexDimension centerPoint;

        AdaptiveSparseGrid sgrid;
        sgrid.AddRecursiveSonsOfPoint(centerPoint, level);

        VectorSparseG values(sgrid);


        VectorSparseG sprew(sgrid);
        VectorSparseG sf(sgrid);
        VectorSparseG diff(sgrid);

        VectorSparseG su(sgrid);
        VectorSparseG sUexact(sgrid);

        Coordinate SX(sgrid, 0);
        Coordinate SY(sgrid, 1);


        SinFunctor SinFunc;
        Functor<SinFunctor> Sin(SinFunc);

        SinHFunctor SinHFunc;
        Functor<SinHFunctor> SinH(SinHFunc);


        cout << "Teste Matrix-Vektor-Multiplikation auf vollem Gitter:" << endl;
        cout << "Ax = A*x = a(prew,phi) mit phi prewavelet-Basisfunktionen" << endl;


        VectorSparseG prew(grid);
        VectorSparseG Ax(grid);
        VectorSparseG sAx(sgrid);


        VectorSparseG sAx_test(sgrid);


        ListOfDepthOrderedSubgrids list(sgrid);
        ListOfDepthOrderedSubgrids::iterator iter(list);
        iter.gotoBegin();
        Depth Tzero(0);
        do {
            Depth T = iter.getSubgrid()->getT();
            if (T > Tzero)
                sprew = 1.0 | *iter.getSubgrid();

        } while (iter.next());
        prew = sprew;


        matrixmult_prew_fullgrid(prew, Ax);
        sAx = Ax;


        MatrixVectorPrewavelet(sprew, sAx_test, Stiffness);

        diff = sAx_test - sAx;
        cout << L_infty(diff) << endl;


    }

