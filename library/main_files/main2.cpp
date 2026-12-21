//
// Created by scherner on 28.09.21.
//

#include "source/sparseEXPDE.h"



int main() {

    AdaptiveSparseGrid grid;

    IndexDimension centerPoint;

    grid.AddRecursiveSonsOfPoint(centerPoint,8);
    grid.completeDirichletGrid();
    centerPoint.nextLeft(0);


    MultiLevelAdaptiveSparseGrid mgrid;
    mgrid.createbysparsegrid(&grid);





    MultiLevelVector gM(mgrid);
    MultiLevelVector nodal(mgrid);
    MultiLevelVector P(mgrid);

    VectorSparseG A(grid),B(grid),C(grid),D(grid),E(grid),F(grid);
    ListOfDepthOrderedSubgrids list(grid);

    MatrixVectorHomogen matrix(gM, A,B, C,D,nodal,E, F,list,P);
    //MatrixVector_homogen  matrixH(gM, imatrixAxneu, imatrixg, imatrixz,imatrixu,nodal, imatrixuneu, imatrixualt,list);
    //StiffnessStencilH stiffnessStencilH;
    PoissonStencil poissonStencil;

    TestCount::createList(grid);


    VectorSparseG p(grid), Ax(grid);
    p = 1.0;


    TestCount::AllZero();
    VectorSparseG Ax_neu(grid);

    TestCount::count =1;
    TestCount::test = 0;

    double time = 0.0;
    double tstart = clock();

    matrix.multiplication2<PoissonStencil>(p,Ax_neu,poissonStencil);
    time = clock() - tstart;
    time = time / CLOCKS_PER_SEC;

    cout <<"neu " << time << endl;
    TestCount::count =0;
    TestCount::test =1;
    time = 0.0;
    tstart = clock();



    matrix.multiplication2(p,Ax_neu,poissonStencil);
    time = clock() - tstart;
    time = time / CLOCKS_PER_SEC;

    cout <<"prolongation " << time << endl;


    TestCount::test = 2;
    TestCount::count =0;

    time = 0.0;
    tstart = clock();

    matrix.multiplication2(p,Ax_neu,poissonStencil);
    time = clock() - tstart;
    time = time / CLOCKS_PER_SEC;

    cout <<"restriction " << time << endl;

    TestCount::count =0;
    TestCount::test = 3;
    time = 0.0;
    tstart = clock();

    matrix.multiplication2(p,Ax_neu,poissonStencil);
    time = clock() - tstart;
    time = time / CLOCKS_PER_SEC;

    cout <<"stencil " << time << endl;

    TestCount::count =1;
    TestCount::test = 0;

    time = 0.0;
    tstart = clock();

    matrix.multiplication2<PoissonStencil>(p,Ax_neu,poissonStencil);
    time = clock() - tstart;
    time = time / CLOCKS_PER_SEC;

    cout <<"neu " << time << endl;
    p = 1.0;
    time = 0.0;
    tstart = clock();



    matrix.multiplication<PoissonStencil>(p,Ax,poissonStencil);
    time = clock() - tstart;
    time = time / CLOCKS_PER_SEC;

    cout <<"alt " << time << endl;



    VectorSparseG d(grid);
    d = Ax - Ax_neu;

    cout << L_infty(Ax) << endl;
    cout << L_infty(Ax_neu) << endl;
    cout << L_infty(d)<<endl;


    exit(1);

    for(unsigned long k =0; k <= grid.getMaximalOccupiedSecondTable(); k++){
        IndexDimension I = grid.getIndexOfTable(k);
        Depth T(I);
        TestCount::AddPoint(T);
    }



    TestCount::PrintPoints(grid);

    TestCount::PrintRestriction(grid);

    TestCount::PrintProlongation(grid);

    TestCount::PrintStencil(grid);







}

