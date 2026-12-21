//
// Created by scherner on 01.07.21.
//
#include "source/sparseEXPDE.h"
#include <experimental/filesystem>

namespace fs = std::experimental::filesystem;

int main(int argc, char **argv) {


    IndexDimension centerPoint;
    AdaptiveSparseGrid sgrid;
    sgrid.AddPoint(centerPoint);


    sgrid.completeNeumannGrid();

    //Potenzmethode(&sgrid);


    ExpFunctor ExpFunc;
    Functor <ExpFunctor> Exp(ExpFunc);

    SinFunctor SinFunc;
    Functor <SinFunctor> Sin(SinFunc);

    SqrtFunctor SqrtFunc;
    Functor <SqrtFunctor> Sqrt(SqrtFunc);

    Atan2Functor AtanFunc;
    Functor <Atan2Functor> Atan2(AtanFunc);



/*
    fstream fs;
    fs.open("../results", ios::in);
    if (!fs){
        cout << "directory   ../results   doesnt exist" << endl;
        return 0;
    }

    fs.open("../results/plotdata", ios::in);
    if (!fs){
        cout << "directory   ../results/plotdata  doesnt exist" << endl;
        return 0;
    }
*/


    std::ofstream DateiZ;

    string namez = "../results/ergebnisse.txt";
    DateiZ.open(namez, std::ios::out);
    if (!DateiZ) {
        cout << "directory ../results doesn't exist " << endl;
        return 0;
    }
    DateiZ << "Lösung von -lap u = f mit  uExact = Exp(-10*(x+y+z))\n";
    DateiZ << "DOFS " << "\t" << "L_infty \n";

    Coordinate x(sgrid, 0);
    Coordinate y(sgrid, 1);
    //Coordinate z(sgrid,2);


    VectorSparseG uExact(sgrid);
    VectorSparseG w(sgrid);
    VectorSparseG f(sgrid);
    VectorSparseG uB(sgrid);
    VectorSparseG uSolution(sgrid);
    VectorSparseG hier(sgrid);
    VectorSparseG prew(sgrid);
    VectorSparseG prew_new(sgrid);


    for (int level = 1; level < 15; level++) {
        cout << "level " << level << " -------------------------------------" << endl;


        // checkgrid(sgrid);


        string name = "grid";
        string gnu = ".gnu";
        string folder = "../results/plotdata/";


        name = folder + name + to_string(level) + gnu;
        ofstream Datei;

        Datei.open(name, std::ios::out);
        sgrid.Print_gnu(Datei);
        Datei.close();


        int dofs = sgrid.getDOFS();
        cout << "dofs " << dofs << endl;

        cout << "hanging nodes " << sgrid.getHangingNodes() << endl;


        uExact = 0.0;
        uExact = Sin(0.5 * Atan2(y, x - 0.5)) * Sqrt(Sqrt((x - 0.5) * (x - 0.5) + y * y));
        //uExact =Exp(-10 * (x + y ));

        name = "uExact";
        name = folder + name + to_string(level) + gnu;
        Datei.open(name, std::ios::out);
        uExact.Print_gnu(Datei);
        Datei.close();


        f = 0.0;
        f = -1.0 * f;


        ListOfDepthOrderedSubgrids list(sgrid);
        ListOfDepthOrderedSubgrids::iterator iter(list);
        iter.gotoEnd();
        do {
            if (!(iter.getDepth() > 0))
                uB = uExact | *iter.getSubgrid();
        } while (iter.previous());


        prew = 0.0;
        CalcPrew_inhomogen(prew, f);
        f = 0.0;
        MatrixVectorPrewavelet_inhomog(prew, f, Mass);


        prew = 0.0;
        CalcPrew_inhomogen(prew, uB);
        uB = 0.0;
        MatrixVectorPrewavelet_inhomog(prew, uB, Stiffness);


        f = f - uB;

        uB = 0.0;
        iter.gotoEnd();
        do {
            if (!(iter.getDepth() > 0))
                uB = uExact | *iter.getSubgrid();
        } while (iter.previous());


        VectorSparseG r(sgrid), g(sgrid), d(sgrid);

        bool test = true;
        prew = 0.0;
        test = CG::solveNeumann(200, 1e-10, prew, r, f, g, d);

        if (!test) {
            cout << "error in cg, check grid" << endl;
            checkgrid(sgrid);
            break;
        }


        w = 0.0;
        CalcUbyPrew_Neumann(prew, w);

        uB = 0.0;
        iter.gotoEnd();
        do {
            if (!(iter.getDepth() > 0))
                uB = uExact | *iter.getSubgrid();
        } while (iter.previous());


        uSolution = uB + w;

        d = 0.0;
        d = uExact - uSolution;

        name = "uSolution";
        name = folder + name + to_string(level) + gnu;
        Datei.open(name, std::ios::out);
        uSolution.Print_gnu(Datei);
        Datei.close();


        cout << L_infty(d) << endl;

        DateiZ << dofs << "\t" << L_infty(d) << "\n";

        bool changed = AdaptiveRefinement(sgrid, uSolution, 0.01);


        if (!changed) {
            cout << "no more points added " << endl;
            break;
        }


        sgrid.completeNeumannGrid();

        prew_new = 0.0;
        CalcPrew_inhomogen(prew_new, w);


    }
    DateiZ.close();

}

