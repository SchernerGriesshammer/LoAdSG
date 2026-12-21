//
// Created by scherner on 19.04.21.
//
#include "source/sparseEXPDE.h"

enum StencilType {
    Stiffness, Mass
};


IndexDimension GetStencilValueIndex(IndexDimension Index, MultiDimCompass mc, double *stencilvalue, Depth T, int dir,
                                    StencilType type) {
    double val = 1.0;

    IndexDimension J = Index;

    for (int d = 0; d < DimensionSparseGrid; ++d) {

        int exp = -1 * T.at(d);
        double h = pow(2, exp);


        if (d == dir && type == Stiffness) val = 1 / h * val;
        if (d != dir || type == Mass) val = (1.0 / 6.0) * h * val;

        unsigned int t = T.at(d);
        Richtung r = mc.getRichtung(d);
        if (r == Links) {
            if (d == dir && type == Stiffness) val = -1.0 * val;
            J = J.nextLeft(d, t);
        }


        if (r == Rechts) {

            if (d == dir && type == Stiffness) val = -1 * val;
            J = J.nextRight(d, t);

        }

        if (r == Mitte) {
            if (d == dir && type == Stiffness)val = 2 * val;
            else if (d != dir || type == Mass) val = 4 * val;
        }


    }


    *stencilvalue = val;
    return J;
}

double CalcStencilValue(IndexDimension Index, Depth T, VectorSparseG &u, StencilType type) {
    double val = 0.0;
    for (MultiDimCompass mc; mc.goon(); ++mc) {

        IndexDimension NextIndex;
        double val_new = 0.0;
        double val_test = 0.0;

        for (int d = 0; d < DimensionSparseGrid; d++) {
            if (type == Mass) d = DimensionSparseGrid - 1;

            NextIndex = GetStencilValueIndex(Index, mc, &val_test, T, d, type);
            val_new = val_new + val_test;
        }


        val = val + val_new * u.getValue(NextIndex);
    }
    return val;
}

void ApplyStencil(VectorSparseG &x, VectorSparseG &Ax, Depth T, StencilType type) {
    AdaptiveSparseGrid_Base *grid = x.getSparseGrid();
    int maxocc = grid->getMaximalOccupiedSecondTable();
    Depth Tzero(0);


    for (int i = 0; i <= maxocc; i++) {
        IndexDimension Index = grid->getIndexOfTable(i);

        Depth Tlocal(Index);
        if (Tlocal > Tzero && Tlocal <= T) {
            double val = CalcStencilValue(Index, T, x, type);
            Ax.setValue(Index, val);
        }
    }
}
/*
bool StencilOccupied(AdaptiveSparseGrid_Base* grid, Depth* T,IndexDimension J){
    for(MultiDimCompass mc; mc.goon(); ++mc) {
        IndexDimension Index = J;
        unsigned long k;
        for (int d = 0; d < DimensionSparseGrid; ++d) {
            unsigned int t = T->at(d);
            Richtung r = mc.getRichtung(d);
            if (r == Links) {
                Index = J.nextLeft(d, t);
            }


            if (r == Rechts) {
                Index = J.nextRight(d, t);
            }

            if(r == Mitte){
                Index = J;
            }

            if (!grid->occupied(k, Index)) {
                T->set(t - 1, d);
                return false;
            }


        }
    }
    return true;
}*/

/*void ApplyStencilSparse(VectorSparseG& x,VectorSparseG& Ax, Depth T,StencilType type){
    AdaptiveSparseGrid_Base* grid = x.getSparseGrid();

    int maxocc = grid->getMaximalOccupiedSecondTable();
    Depth Tzero(0);

    for(int i=0; i <= maxocc; i++){
        IndexDimension Index = grid->getIndexOfTable(i);

        Depth Tlocal(Index);
        Depth Tnew(T);

        if(Tlocal>Tzero && Tlocal <= T){
            //while(!StencilOccupied(grid,&Tnew,Index));
            if(!(T ==Tnew)) {
                cout << " T: " << endl;
                T.Print();
                cout << " Tnew: " << endl;
                Tnew.Print();
            }
            double val = CalcStencilValue(Index,Tnew,x, type);
            Ax.setValue(Index,val);
        }
    }
}*/

void ApplyStencil(VectorSparseG &x, VectorSparseG &Ax, StencilType type) {
    AdaptiveSparseGrid_Base *grid = x.getSparseGrid();
    int maxocc = grid->getMaximalOccupiedSecondTable();

    for (int i = 0; i <= maxocc; i++) {
        IndexDimension Index = grid->getIndexOfTable(i);
        Depth T(0);


        bool doit = true;
        for (int d = 0; d < DimensionSparseGrid; d++) {

            if (Index.getDepth(d) == 0) doit = false;
            else {
                int t = x.getSparseGrid()->getMaxDepth(d, Index);

                T.set(t, d);
            }

        }

        if (doit) {
            double val = CalcStencilValue(Index, T, x, type);
            Ax.setValue(Index, val);

        }
    }
}


void restriction(VectorSparseG &fine, VectorSparseG &coarse, int t, int d) {
    AdaptiveSparseGrid_Base *grid = fine.getSparseGrid();
    int maxocc = grid->getMaximalOccupiedSecondTable();
    Depth Tzero(0);
    for (int i = 0; i <= maxocc; i++) {
        IndexDimension Index = grid->getIndexOfTable(i);
        Depth Tlocal(Index);

        if (Index.getDepth(d) <= t && Tlocal > Tzero) {
            double value = fine.getValue(Index) + 0.5 * fine.getValue(Index.nextLeft(d, t + 1)) +
                           0.5 * fine.getValue(Index.nextRight(d, t + 1));


            coarse.setValue(Index, value);
        }


    }

}

void restriction3(VectorSparseG &vec, int t, int d) {
    AdaptiveSparseGrid_Base *grid = vec.getSparseGrid();
    int maxocc = grid->getMaximalOccupiedSecondTable();
    for (int i = 0; i <= maxocc; i++) {
        IndexDimension Index = grid->getIndexOfTable(i);

        if (Index.getDepth(d) <= t && Index.getDepth(d) != 0) {
            double value = vec.getValue(Index) + 0.5 * vec.getValue(Index.nextLeft(d, t + 1)) +
                           0.5 * vec.getValue(Index.nextRight(d, t + 1));


            vec.setValue(Index, value);
        }


    }

}

void restriction_local(VectorSparseG &fine, VectorSparseG &coarse, Depth Tfine, Depth Tcoarse) {
    coarse = fine;
    for (int d = 0; d < DimensionSparseGrid; d++) {
        for (int t = Tfine.at(d) - 1; t >= int(Tcoarse.at(d)); --t) {

            restriction3(coarse, t, d);
            //restriction(coarse,coarse,t,d);



        }
    }
}


void copy_exact(VectorSparseG &x, VectorSparseG &xcopy, Depth T) {
    AdaptiveSparseGrid_Base *grid = x.getSparseGrid();
    for (int i = 0; i <= grid->getMaximalOccupiedSecondTable(); i++) {
        IndexDimension Index = grid->getIndexOfTable(i);

        Depth TIndex(Index);
        if (T == TIndex) {
            xcopy.setValue(Index, x.getValue(Index));
        }
    }
}

void ConvertToPrewavelet(VectorSparseG &Ax_hier, VectorSparseG &Ax, Depth T) {
    AdaptiveSparseGrid_Base *grid = Ax.getSparseGrid();
    VectorSparseG Ax_hierCP(*grid);
    int maxocc = grid->getMaximalOccupiedSecondTable();
    for (int i = 0; i <= maxocc; i++) {
        IndexDimension Index = grid->getIndexOfTable(i);
        Depth Tneu(Index);
        if (Tneu == T) {
            double coeff = 0.0;
            for (MultiDimFiveCompass mc; mc.goon(); ++mc) {
                double basis_coeff = 1.0;
                IndexDimension J = Index.nextFive(&mc, Depth(Index), &basis_coeff);
                coeff = coeff + Ax_hier.getValue(J) * basis_coeff;
            }
            Ax.setValue(Index, coeff);
        }
    }

}

/*void restriction(VectorSparseG& fine, VectorSparseG& coarse, Depth T,int d){
    restriction4(fine,coarse,T.at(d),d);
    *//*AdaptiveSparseGrid_Base* grid = fine.getSparseGrid();
    int maxocc = grid->getMaximalOccupiedSecondTable();
    Depth Tzero(0);
    for(int i=0; i <= maxocc; i++){
        IndexDimension Index = grid->getIndexOfTable(i);
        Depth TLocal(Index);


       // if(TLocal.at(d)>T.at(d)) doit = false;
        if (TLocal.at(d)<=T.at(d) && TLocal > Tzero) {
            double value = fine.getValue(Index) + 0.5 * fine.getValue(Index.nextLeft(d, T.at(d) + 1)) +
                           0.5 * fine.getValue(Index.nextRight(d, T.at(d) + 1));

            coarse.setValue(Index, value);
        }


    }
*//*
}*/
void prolongation(VectorSparseG &fine, VectorSparseG &coarse, int t, int d) {

    AdaptiveSparseGrid_Base *grid = fine.getSparseGrid();
    int maxocc = grid->getMaximalOccupiedSecondTable();
    Depth Tzero(0);
    for (int i = 0; i <= maxocc; i++) {
        IndexDimension Index = grid->getIndexOfTable(i);
        Depth TLocal(Index);


        // if(TLocal.at(d)>T.at(d)) doit = false;
        if (TLocal.at(d) == t + 1 && TLocal > Tzero) {
            double value = 0.5 * coarse.getValue(Index.nextLeft(d)) +
                           0.5 * coarse.getValue(Index.nextRight(d));

            fine.setValue(Index, value);
        }
        if (TLocal.at(d) <= t && TLocal > Tzero) {

            fine.setValue(Index, coarse.getValue(Index));
        }


    }
}

void PPprew(VectorSparseG &prew, VectorSparseG &u, VectorSparseG &Ax, StencilType type) {


    VectorSparseG z(*prew.getSparseGrid());
    VectorSparseG Ax_hier(*prew.getSparseGrid());
    VectorSparseG u_local(*prew.getSparseGrid());
    ListOfDepthOrderedSubgrids list(*prew.getSparseGrid());

    Depth T(0);
    for (int ty = 1; ty <= prew.getSparseGrid()->getMaxDepth(1); ty++) {
        T.set(ty, 1);

        for (int tx = 1; tx <= prew.getSparseGrid()->getMaxDepth(0); tx++) {
            u = 0.0;
            T.set(tx, 0);
            if (list.isIncluded(T)) {
                for (int tty = 1; tty <= ty; tty++) {
                    T.set(tty, 1);
                    for (int ttx = 1; ttx <= tx; ttx++) {
                        T.set(ttx, 0);
                        copy_exact(prew, z, T);
                    }
                }

                T.set(tx, 0);

                CalcUbyPrew(z, u);

                z = 0.0;
                ApplyStencil(u, Ax_hier, T, type);

                ConvertToPrewavelet(Ax_hier, Ax, T);
                Ax_hier = 0.0;
            }

        }
    }
}

void PPprew_neu(VectorSparseG &prew, VectorSparseG &u, VectorSparseG &Ax, StencilType type) {


    VectorSparseG Ax_hier(*prew.getSparseGrid());
    VectorSparseG ucoarse(*prew.getSparseGrid());
    VectorSparseG ucoarsey(*prew.getSparseGrid());
    VectorSparseG g(*prew.getSparseGrid());

    ListOfDepthOrderedSubgrids list(*prew.getSparseGrid());

    Depth T(0);
    for (int ty = 1; ty <= prew.getSparseGrid()->getMaxDepth(1); ty++) {
        T.set(ty, 1);
        for (int tx = 1; tx <= prew.getSparseGrid()->getMaxDepth(0); tx++) {

            T.set(tx, 0);

            if (list.isIncluded(T)) {
                bool dimensions[2] = {1, 1};
                CalcUbyPrewLEQDimension(prew, u, T, dimensions);


                ApplyStencil(u, Ax_hier, T, type);
                ConvertToPrewavelet(Ax_hier, Ax, T);
                Ax_hier = 0.0;
            }

        }
        ucoarse = 0.0;
        prolongation(ucoarsey, ucoarse, ty, 1);
    }
}

void PyRxprew(VectorSparseG &hier, VectorSparseG &u, VectorSparseG &Ax, StencilType type) {


    VectorSparseG z(*hier.getSparseGrid());
    VectorSparseG g(*hier.getSparseGrid());
    VectorSparseG n(*hier.getSparseGrid());

    ListOfDepthOrderedSubgrids list(*hier.getSparseGrid());

    Depth T(0);
    for (int ty = 1; ty <= hier.getSparseGrid()->getMaxDepth(1); ty++) {
        T.set(ty, 1);

        g = 0.0;
        for (int tx = hier.getSparseGrid()->getMaxDepth(0); tx > 1; tx--) {
            T.set(tx, 0);

            if (list.isIncluded(T)) {

                u = 0.0;
                z = 0.0;

/*

                CalcUbyPrew(z, u);*/

                CalcUbyPrew(hier, u, T);


                z = 0.0;
                ApplyStencil(u, z, T, type);


                z = z + g;
                g = 0.0;


                Depth Tcoarse(T);
                Tcoarse.set(tx - 1, 0);

                restriction(z, g, tx - 1, 0);


                ConvertToPrewavelet(g, Ax, Tcoarse);

            } else {
                g = 0.0;
            }
        }
    }
}


void PyRxprew_neu(VectorSparseG &hier, VectorSparseG &u, VectorSparseG &Ax, StencilType type) {


    VectorSparseG z(*hier.getSparseGrid());
    VectorSparseG g(*hier.getSparseGrid());
    VectorSparseG n(*hier.getSparseGrid());

    ListOfDepthOrderedSubgrids list(*hier.getSparseGrid());

    Depth T(0);
    for (int ty = 1; ty <= hier.getSparseGrid()->getMaxDepth(1); ty++) {
        T.set(ty, 1);

        g = 0.0;
        for (int tx = hier.getSparseGrid()->getMaxDepth(0); tx > 1; tx--) {
            T.set(tx, 0);


            if (list.isIncluded(T)) {

                u = 0.0;
                z = 0.0;

/*

                CalcUbyPrew(z, u);*/
                bool dimensions[2] = {0, 1};
                CalcUbyPrewLEQDimension(hier, u, T, dimensions);


                z = 0.0;
                ApplyStencil(u, z, T, type);

                z = z + g;
                g = 0.0;


                Depth Tcoarse(T);
                Tcoarse.set(tx - 1, 0);

                restriction(z, g, tx - 1, 0);


                ConvertToPrewavelet(g, Ax, Tcoarse);

            } else {
                g = 0.0;
            }
        }
    }
}

void PP_Alg(VectorSparseG &prew, VectorSparseG &u, VectorSparseG &Ax, StencilType type, bool *restrictions) {


    ListOfDepthOrderedSubgrids list(*prew.getSparseGrid(), restrictions);
    VectorSparseG Ax_hier(*prew.getSparseGrid());
    VectorSparseG g(*prew.getSparseGrid());
    VectorSparseG z(*prew.getSparseGrid());
    Depth Told = *list.getSortierteTiefen()->begin();

    for (Depth T:*list.getSortierteTiefen()) {
/*        CalcUbyPrewRestrictions(prew, u,T,restrictions);
        ApplyStencil(u, Ax_hier, T, type);
        ConvertToPrewavelet(Ax_hier, Ax, T);
        Ax_hier = 0.0;*/
        for (int d = 0; d < DimensionSparseGrid; d++) {
            if (!restrictions[d] && (Told.at(d) != T.at(d))) {
                g = 0.0;
            }
        }

        u = 0.0;

        CalcUbyPrewRestrictions(prew, u, T, restrictions);


        ApplyStencil(u, z, T, type);
        z = z + g;
        g = z;


        Depth Tcoarse(T);
        for (int d = 0; d < DimensionSparseGrid; d++) {
            if (restrictions[d]) {
                Tcoarse.set(T.at(d) - 1, d);
                z = g;
                g = 0.0;
                restriction(z, g, T.at(d) - 1, d);

            }
        }


        ConvertToPrewavelet(g, Ax, Tcoarse);
        Told = T;
    }

}

void PxRyprew(VectorSparseG &hier, VectorSparseG &u, VectorSparseG &Ax, StencilType type) {
    VectorSparseG z(*hier.getSparseGrid());
    VectorSparseG g(*hier.getSparseGrid());
    VectorSparseG n(*hier.getSparseGrid());

    ListOfDepthOrderedSubgrids list(*hier.getSparseGrid());
    Depth T(0);
    for (int tx = 1; tx <= hier.getSparseGrid()->getMaxDepth(0); tx++) {
        T.set(tx, 0);
        g = 0.0;
        for (int ty = hier.getSparseGrid()->getMaxDepth(1); ty > 1; ty--) {
            T.set(ty, 1);
            if (list.isIncluded(T)) {
                u = 0.0;
                z = 0.0;


/*                copy_exact(hier, z, T);
                CalcUbyPrew(z, u);*/


                CalcUbyPrew(hier, u, T);
                //   z = 0.0;


                ApplyStencil(u, z, T, type);


                Depth Tcoarse(T);
                Tcoarse.set(ty - 1, 1);


                z = z + g;
                g = 0.0;

                restriction(z, g, ty - 1, 1);

                ConvertToPrewavelet(g, Ax, Tcoarse);

                /* z = z+Ax;
                 restriction5(z,Ax,Tcoarse,0);
                 */
            } else {
                g = 0.0;
            }
        }
    }

}


void PxRyprew_neu(VectorSparseG &hier, VectorSparseG &u, VectorSparseG &Ax, StencilType type) {


    VectorSparseG z(*hier.getSparseGrid());
    VectorSparseG g(*hier.getSparseGrid());
    VectorSparseG n(*hier.getSparseGrid());

    ListOfDepthOrderedSubgrids list(*hier.getSparseGrid());
    Depth T(0);
    Depth Told(1);
    for (int tx = 1; tx <= hier.getSparseGrid()->getMaxDepth(0); tx++) {
        T.set(tx, 0);

        for (int ty = hier.getSparseGrid()->getMaxDepth(1); ty > 1; ty--) {
            T.set(ty, 1);


            //if(Told.at(0)!=T.at(0))g=0.0;
            if (list.isIncluded(T)) {

                if ((Told.at(0) != T.at(0))) {
                    g = 0.0;

                }

                u = 0.0;
                z = 0.0;


                bool dimensions[2] = {1, 0};
                // TODO: CalcUbyPrewLEQDimension auf Restrictions umbauen
                // bool restrictions[DimensionSparseGrid]={0,1};
                CalcUbyPrewLEQDimension(hier, u, T, dimensions);

                //   z = 0.0;


                ApplyStencil(u, z, T, type);


                Depth Tcoarse(T);
                Tcoarse.set(ty - 1, 1);


                z = z + g;
                g = 0.0;

                restriction(z, g, ty - 1, 1);


                ConvertToPrewavelet(g, Ax, Tcoarse);


                Told = T;
            }
        }
    }
}


void RxRyprew_neu(VectorSparseG &hier, VectorSparseG &u, VectorSparseG &Ax, StencilType type) {
    VectorSparseG z(*hier.getSparseGrid());
    VectorSparseG g(*hier.getSparseGrid());
    VectorSparseG n(*hier.getSparseGrid());

    ListOfDepthOrderedSubgrids list(*hier.getSparseGrid());
    Depth T(0);
    Depth Told(1);
    for (int tx = hier.getSparseGrid()->getMaxDepth(0); tx > 1; tx--) {
        T.set(tx, 0);

        for (int ty = hier.getSparseGrid()->getMaxDepth(1); ty > 1; ty--) {

            T.set(ty, 1);
            //if(Told.at(0)!=T.at(0))g=0.0;
            if (list.isIncluded(T)) {
                u = 0.0;
                z = 0.0;


                bool dimensions[2] = {0, 0};
                CalcUbyPrewLEQDimension(hier, u, T, dimensions);
                //   z = 0.0;


                ApplyStencil(u, z, T, type);


                Depth Tcoarse(T);
                Tcoarse.set(ty - 1, 1);


                z = z + g;
                g = z;

                z = g;
                g = 0.0;
                restriction(z, g, ty - 1, 1);

                Tcoarse.set(tx - 1, 0);
                z = g;
                g = 0.0;
                restriction(z, g, tx - 1, 0);


                ConvertToPrewavelet(g, Ax, Tcoarse);


                Told = T;
            }
        }
    }
}

class CasesIterator {
public:
    CasesIterator() { snum = 0; }

    bool goon() { return (snum < pow(2, DimensionSparseGrid)); }

    void operator++() {
        snum++;
    }

    bool *getcase() {
        static bool cases[DimensionSparseGrid];
        for (int i = 0; i < DimensionSparseGrid; ++i) cases[i] = 0;

        for (int i = 0; i < DimensionSparseGrid; ++i) {
            // the following condition checks
            // if the ith bit of snum in binary form
            // is 1 or not
            if ((snum & (1 << i)) != 0) {

                cases[i] = 1;
            }
        }
        return cases;
    };
private:

    int snum;
};


void MatrixVectorMultiplication_prewavelet2D(VectorSparseG &prew, VectorSparseG &Ax, StencilType type) {


    Ax = 0.0;
    AdaptiveSparseGrid_Base *grid = prew.getSparseGrid();
    VectorSparseG u(*grid);
    VectorSparseG Ax_neu(*grid);

    PPprew_neu(prew, u, Ax_neu, type);
/*    bool restrictions[DimensionSparseGrid]={0,0};
    PP_Alg(prew,u,Ax_neu,type,restrictions);*/
    Ax = Ax + Ax_neu;

    Ax_neu = 0.0;
    //restrictions[0]=1;
    PyRxprew_neu(prew, u, Ax_neu, type);
    //PP_Alg(prew,u,Ax_neu,type,restrictions);
    Ax = Ax + Ax_neu;

    Ax_neu = 0.0;
/*    restrictions[0]=0;
    restrictions[1]=1;*/
    PxRyprew_neu(prew, u, Ax_neu, type);
    //PP_Alg(prew,u,Ax_neu,type,restrictions);
    Ax = Ax + Ax_neu;


    Ax_neu = 0.0;
    //restrictions[0]=1;
    RxRyprew_neu(prew, u, Ax_neu, type);
    //PP_Alg(prew,u,Ax_neu,type,restrictions);
    Ax = Ax_neu + Ax;

}


void MatrixVectorMultiplication_prewavelet2D_alg(VectorSparseG &prew, VectorSparseG &Ax, StencilType type) {


    Ax = 0.0;
    AdaptiveSparseGrid_Base *grid = prew.getSparseGrid();
    VectorSparseG u(*grid);
    VectorSparseG Ax_neu(*grid);

    for (CasesIterator iter; iter.goon(); ++iter) {
        bool *restrictions = iter.getcase();
        Ax_neu = 0.0;
        PP_Alg(prew, u, Ax_neu, type, restrictions);
        Ax = Ax + Ax_neu;
    }

    /* //PPprew_neu(prew,u,Ax_neu,type);
     bool restrictions[DimensionSparseGrid]={0,0};
     PP_Alg(prew,u,Ax_neu,type,restrictions);
     Ax = Ax+Ax_neu;

     Ax_neu = 0.0;
     restrictions[0]=1;
     //PyRxprew_neu(prew,u,Ax_neu,type);
     PP_Alg(prew,u,Ax_neu,type,restrictions);
     Ax = Ax+Ax_neu;

     Ax_neu=0.0;
     restrictions[0]=0;
     restrictions[1]=1;
     //PxRyprew_neu(prew,u,Ax_neu,type);
     PP_Alg(prew,u,Ax_neu,type,restrictions);
     Ax= Ax+Ax_neu;


     Ax_neu = 0.0;
     restrictions[0]=1;
     //RxRyprew_neu(prew, u, Ax_neu, type);
     PP_Alg(prew,u,Ax_neu,type,restrictions);
     Ax = Ax_neu+Ax;
 */
}


void matrixmult_prew_fullgrid(VectorSparseG &x, VectorSparseG &Ax) {
    AdaptiveSparseGrid_Base *grid = x.getSparseGrid();


    ListOfDepthOrderedSubgrids list(*grid);
    ListOfDepthOrderedSubgrids::iterator outer(list);
    outer.gotoEnd();
    Depth T = outer.getSubgrid()->getT();

    VectorSparseG nodal(*grid);


    VectorSparseG finest_nodal(*grid);
    VectorSparseG Ax_hier(*grid);
    CalcUbyPrew(x, nodal);

    ApplyStencil(nodal, finest_nodal, Stiffness);


    Depth Tzero(0);
    do {
        Depth Tcoarse = outer.getSubgrid()->getT();
        if (Tcoarse > Tzero) {

            restriction_local(finest_nodal, Ax_hier, T, Tcoarse);

            ConvertToPrewavelet(Ax_hier, Ax, Tcoarse);

            Ax_hier = 0.0;
        }
    } while (outer.previous());


}


void solve_cg_prew(int maxIteration,
                   double eps,
                   VectorSparseG &x,
                   VectorSparseG &r,
                   VectorSparseG &f,
                   VectorSparseG &g,
                   VectorSparseG &d) {
    double tau;
    double delta;
    double delta_prime;
    double beta;



    // solves  Ax = f;
    // r = A*x - f;

    MatrixVectorMultiplication_prewavelet2D_alg(x, r, Stiffness);

    r = r - f;


    d = -r;
    delta = product(r, r);

    //cout << "\n Solve cg" << endl;
    //cout << " First residuum:" << delta << endl;

    int zahl = 0;
    for (int i = 1; i <= maxIteration && delta > eps; ++i) {
        zahl++;
        // matrix.multiplication(d,g);  //g = A*d;

        //matrixmult_hier_fullgrid(d,g,level);
        g = 0.0;
        MatrixVectorMultiplication_prewavelet2D_alg(d, g, Stiffness);
        tau = delta / product(d, g);


        r = r + tau * g;
        x = x + tau * d;


        delta_prime = product(r, r);
        beta = delta_prime / delta;
        delta = delta_prime;
        d = beta * d - r;


    }
    cout << "number iteration: " << zahl << " eps: " << eps << "    residuum:  " << delta << endl;

}


int main(int argc, char **argv) {

    for (int level = 1; level < 3; level++) {


        cout << "---------------------------------------------------------" << endl;
        cout << "level " << level << endl;


/*
        AdaptiveSparseGrid grid;
        fullgrid(level + 1, grid);
        grid.completeGrid();
*/

        IndexDimension centerPoint;

        AdaptiveSparseGrid sgrid;
        sgrid.AddRecursiveSonsOfPoint(centerPoint, level);
        //fullgrid(level+1,sgrid);
        //sgrid.completeGrid();
        VectorSparseG values(sgrid);


        VectorSparseG sprew(sgrid);
        VectorSparseG sf(sgrid);
        VectorSparseG diff(sgrid);

        VectorSparseG su(sgrid);
        VectorSparseG sUexact(sgrid);

        Coordinate SX(sgrid, 0);
        Coordinate SY(sgrid, 1);


        SinFunctor SinFunc;
        Functor <SinFunctor> Sin(SinFunc);

        SinHFunctor SinHFunc;
        Functor <SinHFunctor> SinH(SinHFunc);


/*

       cout << " Teste Matrix-Vektor-Multiplikation auf vollem Gitter:" << endl;
        cout << "Ax = A*x = a(prew,phi) mit phi prewavelet-Basisfunktionen" << endl;

*/
/*        VectorSparseG prew(grid);
        VectorSparseG Ax(grid);*//*

        VectorSparseG sAx(sgrid);
        VectorSparseG sAx_test(sgrid);
        VectorSparseG diff(sgrid);

        ListOfDepthOrderedSubgrids list(sgrid);
        ListOfDepthOrderedSubgrids::iterator iter(list);
        iter.gotoBegin();
        Depth Tzero(0);
        do{
            Depth T=iter.getSubgrid()->getT();
            if(T>Tzero)
                sprew = 1.0 | *iter.getSubgrid();

        }while(iter.next());
        prew = sprew;


        matrixmult_prew_fullgrid(prew,Ax);
        sAx = Ax;


        MatrixVectorMultiplication_prewavelet2D_alg(sprew,sAx_test,Stiffness);

        diff = sAx_test - sAx;
        cout << L_infty(diff) << endl;
*/


        cout << " ------------------------------ " << endl;

        cout << " Löse lap(u)=f auf reg. dünnem Gitter mit prew-Basis" << endl;


        ListOfDepthOrderedSubgrids list(sgrid);
        ListOfDepthOrderedSubgrids::iterator iter(list);
        iter.gotoBegin();
        Depth Tzero(0);
        sprew = 1.0;
        cout << "DOFs " << product(sprew, sprew) << endl;
        sprew = 0.0;
        do {
            Depth T = iter.getSubgrid()->getT();
            if (T > Tzero)
                sprew = 1.0 | *iter.getSubgrid();

        } while (iter.next());
        cout << "DOFs " << product(sprew, sprew) << endl;


        int maxIteration = 100;
        double eps = 0.0005;
        VectorSparseG r(sgrid), g(sgrid), d(sgrid);


        if (DimensionSparseGrid == 3) {
            Coordinate SZ(sgrid, 2);
            sUexact = Sin(M_PI * SX) * Sin(M_PI * SY) * Sin(M_PI * SZ);
            sf = 3 * M_PI * M_PI * Sin(M_PI * SX) * Sin(M_PI * SY) * Sin(M_PI * SZ);
        }

        if (DimensionSparseGrid == 2) {
            sUexact = Sin(M_PI * SX) * Sin(M_PI * SY);
            sf = 2 * M_PI * M_PI * Sin(M_PI * SX) * Sin(M_PI * SY);
        }
        if (DimensionSparseGrid == 4) {
            Coordinate SZ(sgrid, 2);
            Coordinate ST(sgrid, 3);
            sUexact = Sin(M_PI * SX) * Sin(M_PI * SY) * Sin(M_PI * SZ) * Sin(M_PI * ST);
            sf = 4 * M_PI * M_PI * Sin(M_PI * SX) * Sin(M_PI * SY) * Sin(M_PI * SZ) * Sin(M_PI * ST);
        }
        if (DimensionSparseGrid == 6) {
            Coordinate SZ(sgrid, 2);
            Coordinate SX1(sgrid, 3);
            Coordinate SY1(sgrid, 4);
            Coordinate SZ1(sgrid, 5);
            sUexact = Sin(M_PI * SX) * Sin(M_PI * SY) * Sin(M_PI * SZ) * Sin(M_PI * SX1) * Sin(M_PI * SY1) *
                      Sin(M_PI * SZ1);
            sf = 6 * M_PI * M_PI * Sin(M_PI * SX) * Sin(M_PI * SY) * Sin(M_PI * SZ) * Sin(M_PI * SX1) *
                 Sin(M_PI * SY1) * Sin(M_PI * SZ1);

        }

        sprew = 0.0;


        CalcPrew(sprew, sf);
        sf = 0.0;
        MatrixVectorMultiplication_prewavelet2D_alg(sprew, sf, Mass);

        sprew = 0.0;
        eps = 1e-10;
        solve_cg_prew(100, eps, sprew, r, sf, g, d);
        su = 0.0;

        CalcUbyPrew(sprew, su);


        diff = sUexact - su;


        cout << "uExact - su " << endl;
        cout << L_infty(diff) << endl;

        MatrixVectorMultiplication_prewavelet2D_alg(sprew, su, Stiffness);
        cout << "lap(u)-f" << endl;
        diff = su - sf;
        cout << L_infty(diff) << endl;


        cout << endl;

    }

    cout << "ENDE" << endl;
}

