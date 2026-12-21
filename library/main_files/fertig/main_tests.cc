#include <iostream>
#include <fstream>
#include <math.h>
#include <stdio.h> 
//test NOW
using namespace std;

#include "source/sparseEXPDE.h"

// Content : Testing

int main(int argc, char** argv) {
        cout.precision(10);



        int depth ;




        depth =0;
        IndexDimension centerPoint;

        //AdaptiveSparseGrid_homegeneousBoundary adaptiveSGrid;
        AdaptivePrewaveletSparseGrid adaptiveSGrid;
        //AdaptiveSparseGrid adaptiveSGrid;

        adaptiveSGrid.AddRecursiveSonsOfPoint(centerPoint,depth);

        //adaptiveSGrid.AddPoint(centerPoint);

        // check if System of equations also works for Adaptive PrewaveletSparseGrid
        // adaptiveSGrid.AddPoint(centerPoint.rightSon(0).rightSon(1).leftSon(0));


        adaptiveSGrid.completeGrid();


        /* VectorSparseG testvec(adaptiveSGrid);  

        MeshSizeOperator hx(0,adaptiveSGrid);
        testvec = hx;
        testvec = testvec*100.0;

        //testvec.Print(4);

        VectorSparseG a(adaptiveSGrid);
        VectorSparseG atest(adaptiveSGrid);
        VectorSparseG c(adaptiveSGrid); 
        VectorSparseG ctest(adaptiveSGrid);
        VectorSparseG u(adaptiveSGrid); 
        VectorSparseG utest(adaptiveSGrid);

        Coordinate X(adaptiveSGrid,0);
        Coordinate Y(adaptiveSGrid,1);

        IteratorObject itertest;
        itertest.setOrder(PostOrder);


        a = X*Y | itertest;
        c = X+Y |itertest;
        a = 7.0*Y+c+a|itertest;
        u = a+ 3.0 + X|itertest;

        //u.Print(4);

        atest = X*Y|itertest;
        utest = atest+3.0+X & atest == 7.0*Y+ctest+atest & ctest == X+Y|itertest;

        //utest.Print(4);


        // check if a = atest
        bool test = false;
        if(atest==a)test=true;
        cout << "a == atest:  " <<  test << endl;*/



        ///////////////////
        // check if calculation hier <-->  is correct

        SinFunctor SinFunc;
        Functor<SinFunctor> Sin(SinFunc);

        SinHFunctor SinHFunc;
        Functor<SinHFunctor> SinH(SinHFunc);  


        Coordinate X(adaptiveSGrid,0);
        Coordinate Y(adaptiveSGrid,1);
        VectorSparseG hier(adaptiveSGrid);
        VectorSparseG u(adaptiveSGrid);
        //u =100*X*X*X*X*X*Y+50;
        // u = Sin(X * M_PI) * SinH(Y * M_PI)*100;
        u =100.0* (X* Y);

        IteratorObject inner;
        u = 0.0| inner;
        ShiftOperatorDimension N(North);
        ShiftOperatorDimension NE(NorthEast);
        ShiftOperatorDimension E(East);
        ShiftOperatorDimension SE(SouthEast);
        ShiftOperatorDimension S(South);
        ShiftOperatorDimension SW(SouthWest);
        ShiftOperatorDimension W(West);
        ShiftOperatorDimension NW(NorthWest);

        hier = u;
        IteratorObject iteratorPostOrder;
        iteratorPostOrder.setOrder(PostOrder);

        IteratorObject iteratorPreOrder;
        iteratorPreOrder.setOrder(PreOrder);
        MeshSizeOperator hx(0, adaptiveSGrid);
        MeshSizeOperator hy(1,adaptiveSGrid);

        cout << "Print Nodal: " << endl;
        hier.Print(3);
        hier =(hier -0.5*(N(hier)+S(hier)+W(hier)+E(hier))+0.25*(NW(hier)+NE(hier)+SE(hier)+SW(hier))) | iteratorPostOrder;
        cout << "Print Hier Correct: " << endl;
        hier.Print(3);
        u = hier;
        u = (u +0.5*(N(u)+S(u)+W(u)+E(u))-0.25*(NW(u)+NE(u)+SE(u)+SW(u))) | iteratorPreOrder;
        ;

        CountFunctor CountFunc;
        Functor<CountFunctor> Count(CountFunc);


        hier = u;


        ;
        for(int dd = 0; dd < DimensionSparseGrid; dd++ ){
        //for(int dd = DimensionSparseGrid-1; dd >= 0; dd-- ){


        IteratorObject iterPostOrder;
        iterPostOrder.setOrder(ALL);

        iterPostOrder.setOrder(dd,PostOrder);


        ShiftOperator ShiftRight(dd, Right);
        ShiftOperator ShiftLeft(dd, Left);

        hier = hier - 0.5*(ShiftLeft(hier)+ShiftRight(hier))|iterPostOrder;

        }
        cout << "Print Hier: " << endl;

        hier.Print(3);
        u = hier;


        for(int dd = 0; dd < DimensionSparseGrid; dd++ ){
        //for(int dd = DimensionSparseGrid-1; dd >= 0; dd-- ){

        ShiftOperator ShiftLeft(dd, Left);
        ShiftOperator ShiftRight(dd, Right);

        IteratorObject iterPreOrder;
        iterPreOrder.setOrder(ALL);

        iterPreOrder.setOrder(dd,PreOrder);


        u = u + 0.5*( ShiftRight(u)+ShiftLeft(u)) | iterPreOrder;
        }

        u.Print(3);

        cout << endl;
        cout << " Ende! " << endl;
        }


