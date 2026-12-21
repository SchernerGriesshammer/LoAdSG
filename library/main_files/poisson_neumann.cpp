//
// Created by scherner on 01.07.21.
//
#include "source/sparseEXPDE.h"


int main(int argc, char **argv) {

    ////////////////////////////////////////// Create grid

    AdaptiveSparseGrid sgrid;
    IndexDimension centerPoint;
    sgrid.AddPoint(centerPoint);
    sgrid.completeNeumannGrid();

    ///////////////////////////////////////// Funktoren

    ExpFunctor ExpFunc;
    Functor<ExpFunctor> Exp(ExpFunc);


    SinFunctor SinFunc;
    Functor<SinFunctor> Sin(SinFunc);

    SqrtFunctor SqrtFunc;
    Functor<SqrtFunctor> Sqrt(SqrtFunc);

    Atan2Functor AtanFunc;
    Functor<Atan2Functor> Atan2(AtanFunc);


    ///////////////////////////////////////// Files zum Speichern der Ergebnisse
    std::ofstream DateiZ;

    string namez = "../results/ergebnisse.txt";
    DateiZ.open(namez, std::ios::out);
    if (!DateiZ) {
        cout << "directory ../results doesn't exist " << endl;
        return 0;
    }
    DateiZ << "Lösung von -lap u = f mit  uExact = sin(alpha*phi)*r^(alpha))\n";
    DateiZ << "level\t&DOFS\t&hanging nodes\t&time matrix vector\t&#MultilevelGrid\t&eps\t&cg iterations\\\\ \n";

    ofstream DateiError;
    DateiError.open("../results/plotdata/error.gnu", std::ios::out);



    ///////////////////////////////////////// Coordinaten und Vektoren
    Coordinate x(sgrid, 0);
    Coordinate y(sgrid, 1);
    Coordinate z(sgrid, 2);


    VectorSparseG uExact(sgrid);
    VectorSparseG w(sgrid);
    VectorSparseG f(sgrid);
    VectorSparseG uB(sgrid);
    VectorSparseG uSolution(sgrid);
    VectorSparseG prew(sgrid);


    VectorSparseG r(sgrid), g(sgrid), d(sgrid);
    VectorSparseG matrixg(sgrid), matrixAxneu(sgrid), matrixz(sgrid), matrixu(sgrid);


    ///////////////////////////////////////// Optional: Beginne mit feinem vollen Gitter
    int l = 1;
    fullgrid(l, sgrid);



    ///////////////////////////////////////// eps als Abbruchkriterium für CG und Adaptivitätsfaktor
    double eps = 0.001;


    for (int level = 1; level < 15; level++) {


        cout << "level " << level << " -------------------------------------" << endl;

        //////////////////////////////////// Multilevelgitter
        MultiLevelAdaptiveSparseGrid mgrid;
        mgrid.createbysparsegrid(&sgrid);
        MultiLevelVector gM(mgrid);
        MultiLevelVector nodal(mgrid);


        //checkgrid(sgrid, mgrid);


        //////////////////////////////////// Plotte Gitter
        string name = "grid";
        string gnu = ".gnu";
        string folder = "../results/plotdata/";


        name = folder + name + to_string(level) + gnu;
        ofstream Datei;

        Datei.open(name, std::ios::out);
        sgrid.Print_gnu(Datei);
        Datei.close();


        //////////////////////////////////// output
        cout << "dofs " << sgrid.getDOFS() << endl;
        cout << "hanging nodes " << sgrid.getHangingNodes() << endl;
        cout << "nodes on multilevelgrid " << mgrid.getDOFS() + mgrid.getHangingNodes() << endl;


        //////////////////////////////////// uExact und rechte Seite
        // uExact = Sin(0.5 * Atan2(y, x - 0.5)) * Sqrt(Sqrt((x - 0.5) * (x - 0.5) + y * y));
        uExact = Sin(0.5 * Atan2(y, x - 0.5)) * Sqrt(Sqrt((x - 0.5) * (x - 0.5) + y * y)) * z * z;
        f = Sin(0.5 * Atan2(y, x - 0.5)) * Sqrt(Sqrt((x - 0.5) * (x - 0.5) + y * y)) * 2;
        /* uExact =Exp(-10* (x + y +z));
        f =  300* Exp(-10*(x+y+z));*/
        /* uExact = Sin(M_PI*x)*Sin(M_PI*y);
        f = - 2.0*M_PI*M_PI*uExact;*/

        name = "uExact";
        name = folder + name + to_string(level) + gnu;
        Datei.open(name, std::ios::out);
        uExact.Print_gnu(Datei);
        Datei.close();


        f = -1.0 * f;


        TopologyObject boundary;
        uB = uExact | boundary;

/*        ListOfDepthOrderedSubgrids list(sgrid);
        ListOfDepthOrderedSubgrids::iterator iter(list);
        iter.gotoEnd();
        do {
            if (!(iter.getDepth() > 0))
                uB = uExact | *iter.getSubgrid();
        } while (iter.previous());*/
        MatrixVector_Neumann matrix(gM, matrixAxneu, matrixg, matrixz, matrixu, nodal);

        prew = 0.0;
        CalcPrew_inhomogen(prew, f);
        f = 0.0;


        matrix.multiplication(prew, f, Mass);


        prew = 0.0;
        CalcPrew_inhomogen(prew, uB);
        uB = 0.0;


        double time = 0.0;
        double tstart = clock();
        //MatrixVectorPrewavelet_inhomog(prew, uB, Stiffness,gM);
        matrix.multiplication(prew, uB, Stiffness);
        time = clock() - tstart;
        time = time / CLOCKS_PER_SEC;


        cout << "time matrix vector " << time << endl;

        f = f - uB;

        uB = 0.0;
        uB = uExact | boundary;
/*        iter.gotoEnd();
        do {
            if (!(iter.getDepth() > 0))
                uB = uExact | *iter.getSubgrid();
        } while (iter.previous());*/


        bool test = true;
        prew = 0.0;



        prew = 0.0;
        int iterations;
        test = CG::solveNeumann(2000, eps, prew, r, f, g, d, gM, nodal, &iterations);


        if (!test) {
            cout << "error in cg, check grid" << endl;
            checkgrid(sgrid, mgrid);
            break;
        }


        w = 0.0;
        CalcUbyPrew_Neumann(prew, w);


        uB = 0.0;
        uB = uExact | boundary;
/*
        ListOfDepthOrderedSubgrids list(sgrid);
        ListOfDepthOrderedSubgrids::iterator iter(list);
        iter.gotoEnd();
        do {
            if (!(iter.getDepth() > 0))
                uB = uExact | *iter.getSubgrid();
        } while (iter.previous());
*/


        uSolution = uB + w;

        d = 0.0;
        d = uExact - uSolution;

        name = "uSolution";
        name = folder + name + to_string(level) + gnu;
        Datei.open(name, std::ios::out);
        uSolution.Print_gnu(Datei);
        Datei.close();

        name = "d";
        name = folder + name + to_string(level) + gnu;
        Datei.open(name, std::ios::out);
        d.Print_gnu(Datei);
        Datei.close();


        cout << "L_infty(usolution-uexact) " << L_infty(d) << endl;

        DateiError << sgrid.getDOFS() << "\t " << L_infty(d) << "\n";
        DateiZ << sgrid.getMaxDepth() << "\t&" << sgrid.getDOFS() << "\t&" << sgrid.getHangingNodes() << "\t&" << time
               << "\t&" "\t" << mgrid.getDOFS() << "\t\t\t&" << eps << "\t\t&" << iterations << "\\" << "\\ " << " \n";

        cout << "eps " << eps << endl;
        bool changed = AdaptiveRefinement(sgrid, uSolution, 0.01);


        if (level % 4 == 1)
            eps = 0.5 * eps;

        if (level < 3) {
            sgrid.AddRecursiveSonsOfPoint(centerPoint, level);
            changed = true;
        }


        if (!changed) {
            cout << "no more points added " << endl;
            break;
        }


        sgrid.completeNeumannGrid();


    }
    DateiZ.close();
    DateiError.close();

}
