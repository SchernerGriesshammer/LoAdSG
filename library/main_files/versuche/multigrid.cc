// ------------------------------------------------------------
// Test: local tensorproduct grid
//
// ------------------------------------------------------------



//test NOW
using namespace std;

#include "source/sparseEXPDE.h"

void restriction(VectorSparseG &fine, VectorSparseG &coarse, Depth Tfine, Depth Tcoarse, int dir) {
    AdaptiveSparseGrid_Base *grid = fine.getSparseGrid();
    int maxocc = grid->getMaximalOccupiedSecondTable();
    for (int i = 0; i <= maxocc; i++) {
        IndexDimension Index = grid->getIndexOfTable(i);
        if (Index.getDepth(dir) <= Tcoarse.at(dir) && Index.getDepth(dir) != 0) {
            double value = fine.getValue(Index) + 0.5 * fine.getValue(Index.nextLeft(dir, Tfine.at(dir))) +
                           0.5 * fine.getValue(Index.nextRight(dir, Tfine.at(dir)));

            double val_coarse = coarse.getValue(Index);
            coarse.setValue(Index, value + val_coarse);
        }
    }
}

void prolongation(VectorSparseG &fine, VectorSparseG &coarse, Depth T, int dir) {
    AdaptiveSparseGrid_Base *grid = fine.getSparseGrid();
    int maxocc = grid->getMaximalOccupiedSecondTable();
    for (int i = 0; i <= maxocc; i++) {
        IndexDimension Index = grid->getIndexOfTable(i);
        if (Index.getDepth(dir) <= T.at(dir) && Index.isNotAtBoundary()) {
            double value = coarse.getValue(Index);

            fine.setValue(Index.nextLeft(dir, T.at(dir) + 1),
                          0.5 * value + fine.getValue(Index.nextLeft(dir, T.at(dir) + 1)));
            fine.setValue(Index.nextRight(dir, T.at(dir) + 1),
                          0.5 * value + fine.getValue(Index.nextRight(dir, T.at(dir) + 1)));
            fine.setValue(Index, value + fine.getValue(Index));
        }
    }
}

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

void ApplyStencil2D(VectorSparseG &x, VectorSparseG &Ax, Depth T, StencilType type) {
    AdaptiveSparseGrid_Base *grid = x.getSparseGrid();
    int maxocc = grid->getMaximalOccupiedSecondTable();

    for (int i = 0; i <= maxocc; i++) {
        IndexDimension Index = grid->getIndexOfTable(i);

        bool doit = true;
        for (int d = 0; d < DimensionSparseGrid; d++) {
            if (T.at(d) < Index.getDepth(d)) doit = false;
            if (Index.getDepth(d) == 0) doit = false;

        }

        if (doit) {
            double val = CalcStencilValue(Index, T, x, type);
            Ax.setValue(Index, val);
        }
    }
}


void nodalmultiplication(VectorSparseG nodal, VectorSparseG &Ax, int level) {


    IteratorObject iterPostOrder;
    iterPostOrder.setOrder(PostOrder);


    ShiftOperatorDimension N(North, level);
    ShiftOperatorDimension NE(NorthEast, level);
    ShiftOperatorDimension E(East, level);
    ShiftOperatorDimension SE(SouthEast, level);
    ShiftOperatorDimension S(South, level);
    ShiftOperatorDimension SW(SouthWest, level);
    ShiftOperatorDimension W(West, level);
    ShiftOperatorDimension NW(NorthWest, level);


    Ax = (1.0 / 3.0) *
         (-N(nodal) - NE(nodal) - E(nodal) - SE(nodal) - S(nodal) - SW(nodal) - W(nodal) - NW(nodal) + 8.0 * nodal) |
         iterPostOrder;


};


void Jacobi_alt(VectorSparseG &nodal, VectorSparseG &nodal_neu, VectorSparseG &f, int level) {


    IteratorObject iterPostOrder;
    iterPostOrder.setOrder(PostOrder);


    ShiftOperatorDimension N(North, level);
    ShiftOperatorDimension NE(NorthEast, level);
    ShiftOperatorDimension E(East, level);
    ShiftOperatorDimension SE(SouthEast, level);
    ShiftOperatorDimension S(South, level);
    ShiftOperatorDimension SW(SouthWest, level);
    ShiftOperatorDimension W(West, level);
    ShiftOperatorDimension NW(NorthWest, level);


    nodal_neu =
            (3.0 * f + (N(nodal) + NE(nodal) + E(nodal) + SE(nodal) + S(nodal) + SW(nodal) + W(nodal) + NW(nodal))) *
            1.0 / 8.0 | iterPostOrder;
    //Ax = (1.0/3.0)*(-N(nodal)-NE(nodal)-E(nodal)-SE(nodal)-S(nodal)-SW(nodal)-W(nodal)-NW(nodal)+8.0*nodal) |iterPostOrder;

};

void Jacobi(IndexDimension Index, VectorSparseG &u, VectorSparseG &u_neu, VectorSparseG &f, Depth T, int *operations) {


    IndexDimension NextIndex;


    double val_new = 0.0;
    double test = 0.0;


    double aii = 0.0;
    for (MultiDimCompass mc; mc.goon(); ++mc) {

        for (int d = 0; d < DimensionSparseGrid; d++) {
            NextIndex = GetStencilValueIndex(Index, mc, &val_new, T, d, Stiffness);
            double uwert = u.getValue(NextIndex);
            if (NextIndex != Index) test = test + val_new * uwert;
            if (NextIndex == Index) aii = aii + val_new;

        }
    }
    double fwert = f.getValue(Index);
    double omega = 1.0;
    val_new = omega * (1.0 / aii * (fwert - test)) + (1.0 - omega) * u.getValue(Index);
    (*operations)++;
    u_neu.setValue(Index, val_new);
}


void JacobiNeu(VectorSparseG &u, VectorSparseG &u_neu, VectorSparseG &f, Depth T, int *operations) {

    for (unsigned long i = 0; i <= u.getSparseGrid()->getMaximalOccupiedSecondTable(); i++) {

        IndexDimension Index = u.getSparseGrid()->getIndexOfTable(i);
        if (!(Index.getDepth(0) == 0 || Index.getDepth(1) == 0))
            if (Index.getDepth(0) <= T.at(0) && Index.getDepth(1) <= T.at(1))
                Jacobi(Index, u, u_neu, f, T, operations);


    }
}

void multigrid(int level, VectorSparseG &x, VectorSparseG &b, int *count) {
    AdaptiveSparseGrid_Base *grid = x.getSparseGrid();
    Depth T(level);
    VectorSparseG x_neu(*x.getSparseGrid());
    //Jacobi_alt(x,x_neu,b,level);
    JacobiNeu(x, x_neu, b, T, count);
    x = x_neu;


    if (level > 1) {

        //  r = f - A*x;
        VectorSparseG res(*x.getSparseGrid());
        ApplyStencil2D(x, res, T, Stiffness);

        for (int i = 0; i < grid->getMaximalOccupiedSecondTable(); i++) {
            IndexDimension Index = grid->getIndexOfTable(i);
            if (Index.getDepth(0) <= level && Index.getDepth(1) <= level)
                res.setValue(Index, b.getValue(Index) - res.getValue(Index));
        }


        // restrict res
        Depth Tcoarse(level - 1);
        VectorSparseG res_coarse(*x.getSparseGrid());
        restriction(res, res_coarse, T, Tcoarse, 0);
        res = res_coarse;
        res_coarse = 0.0;

        restriction(res, res_coarse, T, Tcoarse, 1);


        for (int i = 0; i <= grid->getMaximalOccupiedSecondTable(); i++) {
            IndexDimension Index = grid->getIndexOfTable(i);
            if (Index.getDepth(1) > Tcoarse.at(1)) {

                res_coarse.setValue(Index, 0.0);
            }
            if (Index.getDepth(1) == 0) res_coarse.setValue(Index, 0.0);
        }


        VectorSparseG e_coarse(*x.getSparseGrid());
        VectorSparseG e_fine(*x.getSparseGrid());

        multigrid(level - 1, e_coarse, res_coarse, count);

        //prolongation from coarse to fine
        prolongation(e_fine, e_coarse, Tcoarse, 0);
        //e_fine.PrintDouble(3);
        e_coarse = e_fine;
        e_fine = 0.0;


        prolongation(e_fine, e_coarse, Tcoarse, 1);
        // e_fine.PrintDouble(3);


        //correction
        x = x + e_fine;


        //PostSmoothing
        //Jacobi_alt(x,x_neu,b,level);
        JacobiNeu(x, x_neu, b, T, count);
        x = x_neu;


    }

}

void nodalmultiplication_helm(VectorSparseG &u, VectorSparseG &Ax, int depth) {

    IteratorObject iterPostOrder;
    iterPostOrder.setOrder(PostOrder);


    ShiftOperatorDimension N(North, depth);
    ShiftOperatorDimension NE(NorthEast, depth);
    ShiftOperatorDimension E(East, depth);
    ShiftOperatorDimension SE(SouthEast, depth);
    ShiftOperatorDimension S(South, depth);
    ShiftOperatorDimension SW(SouthWest, depth);
    ShiftOperatorDimension W(West, depth);
    ShiftOperatorDimension NW(NorthWest, depth);


    double h = 1.0 / (double(1 << (depth)));


    Ax = ((h * h) / 36.0) * (4.0 * (N(u) + S(u) + W(u) + E(u)) + (SE(u) + SW(u) + NE(u) + NW(u)) + 16.0 * u) |
         iterPostOrder;


}


int main(int argc, char **argv) {
    int level = 2;
    AdaptiveSparseGrid grid;
    fullgrid(level, grid);
    grid.completeGrid();





    //u= sin(x*pi)*sinh(y*pi), f= 0.0;



    Coordinate X(grid, 0);
    Coordinate Y(grid, 1);


    SinFunctor SinFunc;
    Functor <SinFunctor> Sin(SinFunc);

    SinHFunctor SinHFunc;
    Functor <SinHFunctor> SinH(SinHFunc);

    VectorSparseG u(grid);
    VectorSparseG uExact(grid);
    VectorSparseG f(grid);
    VectorSparseG ftest(grid);
    VectorSparseG ftest2(grid);


    uExact = Sin(X) * SinH(Y);


    ListOfDepthOrderedSubgrids list(grid);
    ListOfDepthOrderedSubgrids::iterator iter(list);
    Depth Tzero(0);
    iter.gotoEnd();
    do {
        Depth T = iter.getSubgrid()->getT();
        if (!(T > Tzero))
            u = uExact | *iter.getSubgrid();
    } while (iter.previous());


    Depth T(level);
    VectorSparseG u_neu(grid);

    VectorSparseG w(grid);
    VectorSparseG sol(grid);
    w = uExact - u;
    sol = w;


    ApplyStencil2D(u, f, T, Stiffness);


    w = 0.0;


    f = -1.0 * f;

    int count_old;

    int count = 0;
    VectorSparseG d(grid);
    double linfty = 1;
    w = u;
    for (int i = 0; i < 20; i++) {

        multigrid(level, w, f, &count);

        sol = u + w;
        d = uExact - sol;
        cout << L_infty(d) << endl;
        linfty = L_infty(d);
    }

    count = 0.0;
    w = 0.0;
    linfty = 1.0;
    for (int i = 0; i < 0; i++) {
        //40*n operationen
        JacobiNeu(w, w, f, T, &count);
        //  w = u_neu;

        sol = w + u;


        d = uExact - sol;
        cout << L_infty(d) << endl;
        linfty = L_infty(d);

    }


}

