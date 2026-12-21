//
// Created by to35jepo on 1/12/23.
//
#include "source/sparseEXPDE.h"

#define testNOW
int check_fullgrid(int max_depth, AdaptiveSparseGrid& adaptiveSGrid, VectorSparseG& d, double* l2){
    cout << max_depth << endl;
    IndexDimension pointL;
    pointL.replace(0,0);
    pointL.replace(1,0);

    IndexDimension pointR;
    pointR.replace(0,1);
    pointR.replace(1,1);

    double sum = 0.0;

    int count = 0;
    for(int depth = 0; depth <= max_depth; ++depth) {
        Depth T(depth);
        sum = 0.0;
        count = 0;
        for (RectangularIterator iter(pointL, pointR, T); iter.goon(); ++iter) {
            IndexDimension iterIndex = iter.getIndex();
            count++;
            unsigned long k;
            if(!adaptiveSGrid.occupied(k,iterIndex)) {
                depth -= 1;
                return (depth);
            }
            else
                sum += (d.getValue(iterIndex)*d.getValue(iterIndex));

        }
        cout << count << endl;
        *l2 = sqrt(sum/count);
    }
    return max_depth;

}

double discretel2_sparsegrid(AdaptiveSparseGrid& adaptiveSGrid, VectorSparseG& d){

    double sum = 0.0;

    int count = 0;
    for(unsigned long k=0; k<adaptiveSGrid.getMaximalOccupiedSecondTable(); k++){
                if(adaptiveSGrid.getActiveTable()[k]) {
                    sum += (d.getValue(k) * d.getValue(k));
                    count++;
                }
    }

    double l2 = sum/count;

    return sqrt(l2);

}

double L2_sparsegrid(AdaptiveSparseGrid& sgrid, VectorSparseG& d){



    int count = 0;
    double sum1 = 0.0;
    double sum2 = 0.0;

    for (unsigned long i = 0; i < sgrid.getMaximalOccupiedSecondTable(); i++) {
        if (sgrid.getSecondTable()[i] != 0 && sgrid.getActiveTable()[i]) {
            IndexDimension I = sgrid.getIndexOfTable(i);
            Depth T(I);

            double value = 1.0;
            double h = 0.0;
            for (int d = 0; d < DimensionSparseGrid; d++) {
                int exp = T.at(d);
                if(exp == 0) {
                    h = 1.0;
                    value *= 2*h/6;
                }
                else {

                    int value2 = 1 << exp;
                    h = 1 / double(value2);
                    value *= 4*h/6;

                }

            }

            sum1 += d.getValue(i)*d.getValue(i)*value*value;
            sum2 += value*value;
            count++;
        }
    }


    return sqrt(sum1/sum2);

}

int main(int argc, char **argv) {

    cout << "test mit randpunkten " << endl;
    IndexDimension centerPoint;


    AdaptiveSparseGrid sgrid;


    SinFunctor SinFunc;
    Functor<SinFunctor> Sin(SinFunc);

    Coordinate x(sgrid, 0);
    Coordinate y(sgrid, 1);
    Coordinate z(sgrid, 2);


    VectorSparseG uExact(sgrid);
    VectorSparseG w(sgrid);
    VectorSparseG f(sgrid);
    VectorSparseG uB(sgrid);
    VectorSparseG uSolution(sgrid);

    VectorSparseG prew(sgrid);
    VectorSparseG prew_new(sgrid);
    VectorSparseG r(sgrid), g(sgrid), d(sgrid);
    VectorSparseG w_new(sgrid);


    ofstream DateiError;
    DateiError.open("../results/plotdata/error.gnu", std::ios::out);
    DateiError.precision(5);


    string name = "grid";
    string gnu = ".gnu";
    string folder = "../results/plotdata/";


    double eold = 1.0;
    double pwold = 1.0;
    double l2old = 1.0;



    for (int level = 1; level < 9
    ; level++) {
        centerPoint=centerPoint.leftSon(0).leftSon(1);
        sgrid.AddPoint(centerPoint);
        sgrid.completeNeumannGrid();

        MultiLevelAdaptiveSparseGrid mgrid;
        mgrid.createbysparsegrid(&sgrid);



        cout << "level " << level << " -------------------------------------" << endl;

        cout << "dofs " << sgrid.getDOFS() << endl;
        cout << "hanging nodes " << sgrid.getHangingNodes() << endl;

        uExact = Sin(M_PI*x)*Sin(M_PI*y)*Sin(M_PI*z);
        f = - 3.0*M_PI*M_PI*uExact;

/*

        uExact = Sin(0.5 * Atan2(y, x - 0.5)) * Sqrt(Sqrt((x - 0.5) * (x - 0.5) + y * y)) ;
        f = 0 ;
*/




/*      uExact = Exp((x + y + x1));
        f = 3.0 * uExact;*/





        f = -1.0 * f;


        ListOfDepthOrderedSubgrids list(sgrid);
        ListOfDepthOrderedSubgrids::iterator iter(list);
        iter.gotoEnd();
        do {
            if (!(iter.getDepth() > 0))
                uB = uExact | *iter.getSubgrid();
        } while (iter.previous());

        MatrixVectorInhomogen matrixH(sgrid,mgrid);
        PoissonStencil stiffnessStencilH;
        MassStencil massStencil;

        prew = 0.0;
        CalcPrew_inhomogen(prew, f);
        //CalcPrew(prew, f);
        f = 0.0;

        //MatrixVectorPrewavelet_inhomog(prew, f, Mass,gM);
        matrixH.multiplication(prew,f,massStencil);
        w = 0.0;


        prew = 0.0;
        //CalcPrew_inhomogen(prew, uB);
        CalcPrew_inhomogen(prew, uB);
        uB = 0.0;


#ifdef testNOW

        checkgrid(sgrid, mgrid);
        VectorSparseG testuB(sgrid);

        prew = 1.0;
        double time = 0.0;
        double tstart = clock();
        //MatrixVectorPrewavelet(prew, uB, Stiffness,gM);
        matrixH.multiplication<MassStencil>(prew, uB, massStencil);
        time = clock() - tstart;
        time = time / CLOCKS_PER_SEC;
        cout << "time matrix vector neu" << time << endl;




#else
        matrixH.multiplication(prew, uB, stiffnessStencilH);
        f = f - uB;

             uB = 0.0;
             iter.gotoEnd();
             do {
                 if (!(iter.getDepth() > 0))
                     uB = uExact | *iter.getSubgrid();
             } while (iter.previous());


             bool test = true;
             prew = 0.0;

             int iterations;
             test = CG::solveNeumann(2000, 1e-10, prew, f, &iterations,matrixH);



             if (!test) {
                 cout << "error in cg, check grid" << endl;
                 checkgrid(sgrid, mgrid);
                 break;
             }


             w = 0.0;
             CalcUbyPrew_Neumann(prew, w);
             //CalcUbyPrew(prew, w);
             w_new = w;
             CalcHierarchicalBasis(w_new);


             uB = 0.0;
             iter.gotoEnd();
             do {
                 if (!(iter.getDepth() > 0))
                     uB = uExact | *iter.getSubgrid();
             } while (iter.previous());


             uSolution = uB + w;

             d = 0.0;
             d = uExact - uSolution;


             string gnu = ".gnu";
             string folder = "../results/plotdata/";



             ofstream Datei;
             name = "uSolution";
             name = folder + name + to_string(level) + gnu;
             Datei.open(name, std::ios::out);
             uSolution.Print_gnu(Datei);
             Datei.close();


            ofstream Datei2;
            name = "grid";
            name = folder + name + to_string(level) + gnu;
            Datei.open(name, std::ios::out);
            sgrid.Print_gnu(Datei);
            Datei.close();


        double e = L_infty(d);
        cout << "L_infty(usolution-uexact) " << e<< " " << eold/e << endl;
        eold=e;

        double pw = abs(d.getValue(centerPoint));
        cout << "punktweise " <<  pw << "  " << pwold/pw <<  endl;
        pwold = pw;





        double l2;
        l2 = L2_sparsegrid(sgrid,d);
        //l2 = discretel2_sparsegrid(sgrid,d);
        cout << " discrete l2 " << l2 << " " <<l2old/l2 << endl;
        l2old=l2;
             DateiError <<sgrid.getMaxDepth(0) <<"\t" << sgrid.getMaxDepth(1)<< "\t" << sgrid.getDOFS() << "\t " <<     L_infty(d) <<   "\t" << abs(d.getValue(centerPoint)) << "\t" << l2<< "\t" << sgrid.getHangingNodes() <<  "\n";


        sgrid.AddRecursiveSonsOfPoint(centerPoint,level+1);


/*        bool changed = AdaptiveRefinement(sgrid,uSolution,0.01);

        if(!changed) {
            cout << " no more points added" << endl;
            DateiError.close();
            exit(0);
        }*/


             //sgrid.completeNeumannGrid();
             sgrid.completeNeumannGrid();
#endif
    }
    DateiError.close();
}

