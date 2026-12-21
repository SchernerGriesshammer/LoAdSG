//
// Created by scherner on 17.11.20.
// first experiments for prewavelet calculations: things like gauss-seidel, bi-cg (didn't work)
//
#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdio>
//test NOW
using namespace std;

#include "source/sparseEXPDE.h"


IndexDimension Norden(IndexDimension Index, int depthx, int depthy){

    return Index.nextLeft(1,depthy);

}
IndexDimension Sueden(IndexDimension Index, int depthx, int depthy){

    return Index.nextRight(1,depthy);

}


IndexDimension Osten(IndexDimension Index, int depthx, int depthy){

    return Index.nextRight(0,depthx);
}
IndexDimension Westen(IndexDimension Index, int depthx, int depthy){

    return Index.nextLeft(0,depthx);
}


void stencil(IndexDimension Index,double* compass){
double vx[5]={0.1, -0.6, 1.0, -0.6, 0.1};
double vy[5]={0.1, -0.6, 1.0, -0.6, 0.1};

int depthx = Index.getDepth(0);
int depthy = Index.getDepth(1);
    if(Westen(Index,depthx,depthy).isAtLeftBoundary(0)&&depthx > 1) {
        vx[0] = 0.0;
        vx[1] = 0.0;
        vx[2] = 0.9;
        vx[3] = -0.6;
        vx[4] = 0.1;

    }
    if(Norden(Index,depthx,depthy).isAtLeftBoundary(1)&&depthy > 1) {

        vy[0] = 0.0;
        vy[1] = 0.0;
        vy[2] = 0.9;
        vy[3] = -0.6;
        vy[4] = 0.1;

    }

    if(Osten(Index,depthx,depthy).isAtRightBoundary(0)&&depthx >1) {
        vx[0]=0.1;
        vx[1]=-0.6;
        vx[2]=0.9;
        vx[3]= 0.0;
        vx[4]=0.0;
    }
    if(Sueden(Index,depthx,depthy).isAtRightBoundary(1)&&depthy > 1) {
        vy[0] = 0.1;
        vy[1] = -0.6;
        vy[2] = 0.9;
        vy[3] = 0.0;
        vy[4] = 0.0;

    }
int zaehler[]={0,1,2,3,4};
    if (depthx == 1) {

        for (int i:zaehler)vx[i] = 0.0;
        vx[2] = 1.0;
    }

    if (depthy == 1) {
        for (int i = 0; i < 5; i++)vy[i] = 0.0;
        vy[2] = 1.0;
    }


    for (int i = 0; i < 5; i++) {
        for (int j = 0; j < 5; j++) {
            compass[i * 5 + j] = vx[j] * vy[i];
        }
    }
}

enum Compass2 {
    NNWW,
    NNW,
    NN,
    NNE,
    NNEE,
    NWW,
    NW,
    N,
    NE,
    NEE,
    WW,
    W,
    C,
    E,
    EE,
    SWW,
    SW,
    S,
    SE,
    SEE,
    SSWW,
    SSW,
    SS,
    SSE,
    SSEE,
    COMPASS_LAST
};

int computeind(Compass2 dir) {
    int i;
    int j;
    switch (dir) {
        case NNWW:
            i = 0;
            j = 0;
            break;
        case NNW:
            i = 0;
            j = 1;
            break;
        case NN:
            i = 0;
            j = 2;
            break;
        case NNE:
            i = 0;
            j = 3;
            break;
        case NNEE:
            i = 0;
            j = 4;
            break;
        case NWW:
            i = 1;
            j = 0;
            break;
        case NW:
            i = 1;
            j = 1;
            break;
        case N:
            i = 1;
            j = 2;
            break;
        case NE:
            i = 1;
            j = 3;
            break;
        case NEE:
            i = 1;
            j = 4;
            break;

        case WW:
            i = 2;
            j = 0;
            break;
        case W:
            i = 2;
            j = 1;
            break;
        case C:
            i = 2;
            j = 2;
            break;
        case E:
            i = 2;
            j = 3;
            break;
        case EE:
            i = 2;
            j = 4;
            break;

        case SWW:
            i = 3;
            j = 0;
            break;
        case SW:
            j = 1;
            i = 3;
            break;
        case S:
            j = 2;
            i = 3;
            break;
        case SE:
            j = 3;
            i = 3;
            break;
        case SEE:
            j = 4;
            i = 3;
            break;

        case SSWW:
            j = 0;
            i = 4;
            break;
        case SSW:
            j = 1;
            i = 4;
            break;
        case SS:
            j = 2;
            i = 4;
            break;
        case SSE:
            j = 3;
            i = 4;
            break;
        case SSEE:
            j = 4;
            i = 4;
            break;
        case COMPASS_LAST:
            exit(-1);
    }
    return i * 5 + j;

}

void apply_stencil(IndexDimension Index, VectorSparseG &u, VectorSparseG &prew) {
    double compass[25] = {0.0};
    stencil(Index, compass);


    double factor = 0.0;
    IndexDimension newIndex;
    for (int CompInt = NNWW; CompInt != COMPASS_LAST; CompInt++) {

        auto dir = static_cast<Compass2 >(CompInt);
        newIndex = Index;
//enum Compass2 {NNWW,NNW,NN,NNE,NNEE,NWW,NW,N,NE,NEE,WW,W,C,E,EE,SWW,SW,S,SE,SEE,SSWW,SSW,SS,SSE,SSEE,COMPASS_LAST};
        if (dir == NNWW) {
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == NNW) {
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == NN) {
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));

        }
        if (dir == NNE) {
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == NNEE) {
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == NWW) {

            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == NW) {

            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == N) {

            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));

        }
        if (dir == NE) {

            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == NEE) {

            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));

        }
        if (dir == WW) {


            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == W) {

            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == C) {

            newIndex = Index;

        }
        if (dir == E) {


            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == EE) {


            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == SWW) {

            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == SW) {
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == S) {

            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));

        }
        if (dir == SE) {

            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == SEE) {

            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }

        if (dir == SSWW) {
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == SSW) {
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == SS) {
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));

        }
        if (dir == SSE) {
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == SSEE) {
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }


        factor = compass[computeind(dir)];

        double value;
        IndexDimension centerpoint;


        value = u.getValue(newIndex) + factor * prew.getValue(Index);

        u.setValue(newIndex, value);

        factor = 0.0;
    }
}
void apply_stencil2(IndexDimension Index, VectorSparseG &u, VectorSparseG &prew, int levelx,int levely) {



    double factor = 0.0;
    IndexDimension newIndex;
    for (int CompInt = NNWW; CompInt != COMPASS_LAST; CompInt++) {

        auto dir = static_cast<Compass2 >(CompInt);
        newIndex = Index;
//enum Compass2 {NNWW,NNW,NN,NNE,NNEE,NWW,NW,N,NE,NEE,WW,W,C,E,EE,SWW,SW,S,SE,SEE,SSWW,SSW,SS,SSE,SSEE,COMPASS_LAST};

        if (dir == NW) {

            newIndex = Index.nextLeft(0, levelx).nextLeft(1,levely);
            factor = 0.25;
        }
        if (dir == N) {

            newIndex = Index.nextLeft(1,levely);
                    factor = 0.5;
        }
        if (dir == NE) {
            newIndex = Index.nextLeft(1,levely).nextRight(0,levelx);

            factor = 0.25;
        }

        if (dir == W) {

            newIndex = Index.nextRight(0,levelx);
           factor = 0.5;
        }
        if (dir == C) {

            newIndex = Index;
            factor = 1;

        }
        if (dir == E) {


            newIndex = Index.nextLeft(0,levelx);
            factor = 0.5;
        }

        if (dir == SW) {
            newIndex = Index.nextRight(1,levely).nextLeft(0,levelx);
            factor = 0.25;
        }
        if (dir == S) {

            newIndex = Index.nextRight(1,levely);
            factor = 0.5;
        }
        if (dir == SE) {

          newIndex = Index.nextRight(1,levely).nextRight(0,levelx);
            factor = 0.25;
        }




        double value;



        value = u.getValue(newIndex) + factor * prew.getValue(Index);

        u.setValue(newIndex, value);

        factor = 0.0;
    }
}
void compass_index(IndexDimension& Index, IndexDimension& newIndex, Compass2 dir){

        newIndex = Index;
//enum Compass2 {NNWW,NNW,NN,NNE,NNEE,NWW,NW,N,NE,NEE,WW,W,C,E,EE,SWW,SW,S,SE,SEE,SSWW,SSW,SS,SSE,SSEE,COMPASS_LAST};
        if (dir == NNWW) {
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == NNW) {
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == NN) {
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));

        }
        if (dir == NNE) {
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == NNEE) {
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == NWW) {

            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == NW) {

            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == N) {

            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));

        }
        if (dir == NE) {

            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == NEE) {

            newIndex = Norden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));

        }
        if (dir == WW) {


            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == W) {

            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == C) {

            newIndex = Index;

        }
        if (dir == E) {


            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == EE) {


            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == SWW) {

            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == SW) {
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == S) {

            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));

        }
        if (dir == SE) {

            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == SEE) {

            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }

        if (dir == SSWW) {
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == SSW) {
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Westen(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == SS) {
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));

        }
        if (dir == SSE) {
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }
        if (dir == SSEE) {
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Sueden(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
            newIndex = Osten(newIndex, Index.getDepth(0), Index.getDepth(1));
        }





}

void prolongation(VectorSparseG &u, int dir, int level, int maxlevel = MaximumDepth) {
    // from level to all finer levels
    int levelx = maxlevel;
    int levely = maxlevel;
    if (dir == 0) levelx = level;
    if (dir == 1) levely = level;
    for (int i = level + 1; i <= maxlevel; i++) {
        if (dir == 0) {


            IteratorAllExact iter(u.getSparseGrid(), i, levely, true, false);
            while (iter.hasNext()) {
                IndexDimension *Index = iter.getIndex();

                if (Index->getDepth(dir) > level) {
                    IndexDimension L = Index->nextLeft(dir);
                    IndexDimension R = Index->nextRight(dir);
                    double value = u.getValue(*Index) + 0.5 * u.getValue(L) + 0.5 * u.getValue(R);

                    u.setValue(*Index, value);
                }

            }
        }
        if (dir == 1) {


            IteratorAllExact iter(u.getSparseGrid(), levelx, i, false, true);
            while (iter.hasNext()) {
                IndexDimension *Index = iter.getIndex();

                if (Index->getDepth(dir) > level) {
                    IndexDimension L = Index->nextLeft(dir);
                    IndexDimension R = Index->nextRight(dir);
                    double value = u.getValue(*Index) + 0.5 * u.getValue(L) + 0.5 * u.getValue(R);

                    u.setValue(*Index, value);
                }

            }
        }
    }


}
bool support_overlap(IndexDimension I1, IndexDimension I2){
    int d = 0;
    IndexDimension search = I1;
    IndexDimension compare = I2;
    for (int CompInt = NNWW; CompInt != COMPASS_LAST; CompInt++) {

        auto dir = static_cast<Compass2 >(CompInt);
        IndexDimension newIndex;
        compass_index(search, newIndex, dir);
        if(newIndex == compare)return true;
    }
    search = I2;
    compare = I1;
    for (int CompInt = NNWW; CompInt != COMPASS_LAST; CompInt++) {

        auto dir = static_cast<Compass2 >(CompInt);
        IndexDimension newIndex;
        compass_index(search, newIndex, dir);
        if(newIndex == compare)return true;
    }
    return false;



}
bool isfather(IndexDimension son, IndexDimension father){
    if(son.nextLeft(0)==father ||son.nextLeft(0)==father||son.nextRight(0)==father||son.nextRight(1)==father)
        return true;
    if(son.nextLeft(0).getDepth(0) >= father.getDepth(0))
        return isfather(son.nextLeft(0),father);
    if(son.nextLeft(1).getDepth(1) >= father.getDepth(1))
        return isfather(son.nextLeft(1),father);
    if(son.nextRight(0).getDepth(0) >= father.getDepth(0))
        return isfather(son.nextRight(0),father);
    if(son.nextRight(1).getDepth(1) >= father.getDepth(1))
        return isfather(son.nextRight(1),father);

    return false;
}

bool check_support(IndexDimension i, IndexDimension j){

    for (int CompInt = NNWW; CompInt != COMPASS_LAST; CompInt++) {

        auto dir = static_cast<Compass2 >(CompInt);
        IndexDimension newIndex;
        compass_index(j, newIndex, dir);
        IndexDimension test = i;
        return isfather(i,newIndex);
    }
    return false;

}

double matrix_eintrag(IndexDimension p, IndexDimension q, AdaptiveSparseGrid_Base& grid){
    VectorSparseG w(grid),w2(grid);
    IteratorObject inner;
    w2 = 1.0 | inner;


    apply_stencil(q, w, w2);
    prolongation(w, 0, q.getDepth(0));
    prolongation(w, 1, q.getDepth(1));

    return w.getValue(p);


}
void matrix_mult(VectorSparseG& x,VectorSparseG& b, VectorSparseG& w, VectorSparseG& w2){

    IteratorAllExact iter2(b.getSparseGrid(), MaximumDepth, MaximumDepth);

    while (iter2.hasNext()) {

        IndexDimension i = *iter2.getIndex();
        IteratorAllExact iter3(b.getSparseGrid(),MaximumDepth,MaximumDepth);
        while(iter3.hasNext()) {
            IndexDimension j = *iter3.getIndex();
            //TODO: check if i lies in support of j
            if ( true) {
                double val = b.getValue(i) + matrix_eintrag(i, j, *x.getSparseGrid()) * x.getValue(j);
                b.setValue(i, val);
            }


/*
        IndexDimension point = *iter2.getIndex();
        w = 0.0;
        apply_stencil(point, w, w2);
        prolongation(w, 0, point.getDepth(0));
        prolongation(w, 1, point.getDepth(1));

        w = x.getValue(point)*w;
        b = b+w;
*/

            /* for (int CompInt = NNWW; CompInt != COMPASS_LAST; CompInt++) {

                 auto dir = static_cast<Compass2 >(CompInt);
                 IndexDimension newIndex;
                 compass_index(point, newIndex, dir);
                 double val;
                 //val = (w.getValue(newIndex) * x.getValue(newIndex));
                 b = b+ w*x;
                // b.setValue(newIndex,val);

             }*/
            /*IteratorAllExact iter3(b.getSparseGrid(), MaximumDepth, MaximumDepth);
                // Ax = b -> M(prew)=u wobei M in w gespeichert ist
                double val = 0.0;
                while (iter3.hasNext()) {

                    IndexDimension Index = *iter3.getIndex();
                    if( support_overlap(point,Index)) {
                        w = 0.0;
                        apply_stencil(Index, w, w2);
                        prolongation(w, 0, Index.getDepth(0));
                        prolongation(w, 1, Index.getDepth(1));
                        val = val + (w.getValue(point) * x.getValue(Index));
                    }
                }
            b.setValue(point,val);*/
        }
    }
}
void matrix_mult_trans(VectorSparseG& x,VectorSparseG& b, VectorSparseG& w, VectorSparseG& w2){

    IteratorAllExact iter2(b.getSparseGrid(), MaximumDepth, MaximumDepth);
b = 0.0;
    while (iter2.hasNext()) {

        IndexDimension i = *iter2.getIndex();
        IteratorAllExact iter3(b.getSparseGrid(),MaximumDepth,MaximumDepth);
        while(iter3.hasNext()){
            IndexDimension j = *iter3.getIndex();

            double val = b.getValue(i)+matrix_eintrag(j,i,*x.getSparseGrid())*x.getValue(j);
            b.setValue(i,val);
        }
/*
        IndexDimension point = *iter2.getIndex();
        w = 0.0;
        apply_stencil(point, w, w2);
        prolongation(w, 0, point.getDepth(0));
        prolongation(w, 1, point.getDepth(1));

        w = x.getValue(point)*w;
        b = b+w;
*/

        /* for (int CompInt = NNWW; CompInt != COMPASS_LAST; CompInt++) {

             auto dir = static_cast<Compass2 >(CompInt);
             IndexDimension newIndex;
             compass_index(point, newIndex, dir);
             double val;
             //val = (w.getValue(newIndex) * x.getValue(newIndex));
             b = b+ w*x;
            // b.setValue(newIndex,val);

         }*/
        /*IteratorAllExact iter3(b.getSparseGrid(), MaximumDepth, MaximumDepth);
            // Ax = b -> M(prew)=u wobei M in w gespeichert ist
            double val = 0.0;
            while (iter3.hasNext()) {

                IndexDimension Index = *iter3.getIndex();
                if( support_overlap(point,Index)) {
                    w = 0.0;
                    apply_stencil(Index, w, w2);
                    prolongation(w, 0, Index.getDepth(0));
                    prolongation(w, 1, Index.getDepth(1));
                    val = val + (w.getValue(point) * x.getValue(Index));
                }
            }
        b.setValue(point,val);*/
    }
}
class MatrixPrewTest{
public:
    MatrixPrewTest(int depth_, AdaptiveSparseGrid_Base* grid_):depth(depth_){

        grid = grid_;};
    void multiplication(VectorSparseG& prew, VectorSparseG& u){

        VectorSparseG h(*grid), w(*grid), w2(*grid);
        IteratorObject inner;
        w2 = 1.0 | inner;

        IteratorAllExact iter(grid,MaximumDepth,MaximumDepth);
        while(iter.hasNext()){
            IndexDimension Index= *iter.getIndex();
                double val = 0.0;
            bool doit = false;
            if(Index.getDepth(0) <= depth && Index.getDepth(1) <= depth) {
   //      if((Index.getDepth(0)-1)+(Index.getDepth(1)-1) < depth ) {
                if (Index.getDepth(0) == depth || Index.getDepth(1) == depth) {
//                if ((Index.getDepth(0)-1)+(Index.getDepth(1)-1) == depth-1) {
                    w = 0.0;

                    apply_stencil(Index, w, w2);
                    prolongation(w, 0, Index.getDepth(0));
                    prolongation(w, 1, Index.getDepth(1));


                    w = prew.getValue(Index) * w;
                    doit = true;


                } else  {
                    w = 0.0;


                    apply_stencil2(Index, w, w2,depth,depth);

                    //w = 0.0;
                    w = prew.getValue(Index) * w;
                    //u = w+u;
                    doit = true;


                }
               // u = u+w;

                IteratorAllExact iter3(grid, depth + 1, depth + 1);

                while (iter3.hasNext() && doit) {

                    IndexDimension point = *iter3.getIndex();

                   if((point.getDepth(0) <= depth && point.getDepth(1) <= depth)) {

                        val = u.getValue(point) + w.getValue(point);

                        u.setValue(point, val);
                    }


                }


                w = 0.0;
                val = 0.0;
            }

        }



    };
private:
    int depth;
    AdaptiveSparseGrid_Base* grid;

};

class MatrixVectorPrewaveletBasisTwoD {public:
    MatrixVectorPrewaveletBasisTwoD(VectorSparseG& u_,
                                      VectorSparseG& factor_, VectorSparseG& factor2_):u(u_),
            factor(factor_), factor2(factor2_){ };


    /*~MatrixVectorPrewaveletBasisTwoD(){};*/
    /**
     * calculates matrix vector multiplication for
     * \f[
     * \int_{\Omega} \nabla u \nabla v ~ d(x,y)
     * \f]
     * for interior hierarchical basis functions \f$ v \f$ .
     * @param hier hierachical basis representation
     **/
    void multiplication(VectorSparseG& prew, VectorSparseG& Ax){
        matrix_mult(prew,Ax,factor,factor2);
    };

    void multiplication_transpose(VectorSparseG& prew, VectorSparseG& Ax){
        matrix_mult_trans(prew,Ax,factor,factor2);
    };


    void array_matrix(double* mat,VectorSparseG& w, VectorSparseG&w2) {
        IteratorAllExact iter2(u.getSparseGrid(), MaximumDepth, MaximumDepth);
        int i = 0;
        IteratorObject inner;
        w = 0.0;
        w = 1.0 | inner;
        int numberofinnerpoints = product(w,w);
        while (iter2.hasNext()) {
            IndexDimension p= *iter2.getIndex();




            IteratorAllExact iter3(u.getSparseGrid(),MaximumDepth,MaximumDepth);
            int j = 0;

            while(iter3.hasNext()){
                IndexDimension q = *iter3.getIndex();
                mat[i*numberofinnerpoints+j]=matrix_eintrag(p,q,*u.getSparseGrid());
                j++;

            }
            i++;
        }
    }



private:
    VectorSparseG u;
    VectorSparseG factor;
    VectorSparseG factor2;

};



void solve_cg(int maxIteration,
              double eps,
              MatrixVectorPrewaveletBasisTwoD& matrix,
              VectorSparseG& x,
              VectorSparseG& r,
              VectorSparseG& f,
              VectorSparseG& g,
              VectorSparseG& d) {
    double tau;
    double delta;
    double delta_prime;
    double beta;

VectorSparseG h(*f.getSparseGrid());

    // solves  Ax = f;
    // r = A*x - f;


    matrix.multiplication(x,r); // = A*x ( = A*hier)
    matrix.multiplication_transpose(r,h);
    r = h;
    h = 0.0;
    r = f - r ;


    d = r ;
    delta = product(r,r);

    //cout << "\n Solve cg" << endl;
    //cout << " First residuum:" << delta << endl;

    int zahl =0;
    for(int i=1;i<=maxIteration && delta > eps;++i) {
        zahl++;

        g = 0.0;
        matrix.multiplication(d,g);  //g = A*d;

        h = 0.0;
        matrix.multiplication_transpose(g,h);
        g = h;

        h = 0.0;
        tau = delta / product(d,g);


        r = r - tau*g ;
        x = x + tau*d ;



        delta_prime = product(r,r);
        beta = delta_prime / delta;

        delta = delta_prime;
        d = beta*d + r ;

        cout << "number iteration: " << zahl << " eps: " << eps << "    residuum:  " << delta << endl;


    }



}




void solve_cg(int maxIteration,
              double eps,
              MatrixPrewTest& matrix,
              VectorSparseG& x,
              VectorSparseG& r,
              VectorSparseG& f,
              VectorSparseG& g,
              VectorSparseG& d) {
    double tau;
    double delta;
    double delta_prime;
    double beta;



    // solves  Ax = f;
    // r = A*x - f;

    matrix.multiplication(x,r);

    r = r - f  ;



    d = -r ;
    delta = product(r,r);

    //cout << "\n Solve cg" << endl;
    //cout << " First residuum:" << delta << endl;

    int zahl =0;
    for(int i=1;i<=maxIteration && delta > eps;++i) {
        zahl++;
        matrix.multiplication(d,g);  //g = A*d;
        tau = delta / product(d,g);


        r = r + tau*g ;
        x = x + tau*d ;


        delta_prime = product(r,r);
        beta = delta_prime / delta;
        delta = delta_prime;
        d = beta*d - r ;

        cout << "number iteration: " << zahl << " eps: " << eps << "    residuum:  " << delta << endl;


    }



}


void solve_cgs(int maxIteration,
               double eps,
               MatrixVectorPrewaveletBasisTwoD &matrix,
               VectorSparseG &x,
               VectorSparseG &r,
               VectorSparseG &b,
               VectorSparseG &rt,
               VectorSparseG &u,
               VectorSparseG &p,
               VectorSparseG &q,
               VectorSparseG &rold,
               VectorSparseG &h1,
               VectorSparseG &h2) {
    double alpha;
    double res;
    double beta;

    // solves  Ax = f;
    // r = A*x - f;


    matrix.multiplication(x, r); // = A*x
    r = b - r;
    rt = r;
    u = r;
    p = r;

    res = product(r, r);

    //cout << "\n Solve cg" << endl;
    //cout << " First residuum:" << delta << endl;

   int zahl = 0;
    for (int i = 1; i <= maxIteration && res > eps; ++i) {
zahl++;
        h1 = 0.0;

        matrix.multiplication(p, h1);


        alpha = product(r, rt) / product(h1, rt);
        q = u - alpha * h1;


        x = x + alpha * (q + u);

        h1 = 0.0;
        h1 = u + q;
        h2 = 0.0;
        matrix.multiplication(h1, h2);
        rold = r;
        r = r - alpha * h2;
        beta = product(r,rt)/product(rold,rt);
        u = r + beta * q;
        p = u + beta * (q + beta * p);
        res = product(r, r);


        cout << "number iteration: " << zahl << " eps: " << eps << "    residuum:  " << res << endl;

    }
    cout << zahl << " Iterations" << endl;

}
void solve_cgs(int maxIteration,
               double eps,
               MatrixPrewTest &matrix,
               VectorSparseG &x,
               VectorSparseG &r,
               VectorSparseG &b,
               VectorSparseG &rt,
               VectorSparseG &u,
               VectorSparseG &p,
               VectorSparseG &q,
               VectorSparseG &rold,
               VectorSparseG &h1,
               VectorSparseG &h2) {
    double alpha;
    double res;
    double beta;

    // solves  Ax = f;
    // r = A*x - f;


    matrix.multiplication(x, r); // = A*x
    r = b - r;
    rt = r;
    u = r;
    p = r;

    res = product(r, r);

    //cout << "\n Solve cg" << endl;
    //cout << " First residuum:" << delta << endl;

    int zahl = 0;
    for (int i = 1; i <= maxIteration && res > eps; ++i) {
        zahl++;
        h1 = 0.0;

        matrix.multiplication(p, h1);


        alpha = product(r, rt) / product(h1, rt);
        q = u - alpha * h1;


        x = x + alpha * (q + u);

        h1 = 0.0;
        h1 = u + q;
        h2 = 0.0;
        matrix.multiplication(h1, h2);
        rold = r;
        r = r - alpha * h2;
        beta = product(r,rt)/product(rold,rt);
        u = r + beta * q;
        p = u + beta * (q + beta * p);
        res = product(r, r);


        cout << "number iteration: " << zahl << " eps: " << eps << "    residuum:  " << res << endl;

    }
    cout << zahl << " Iterations" << endl;

}


void solve_bicgstab(int maxIteration,
                    double eps,
                    MatrixPrewTest &matrix,
                    VectorSparseG &x,
                    VectorSparseG &r,
                    VectorSparseG &b,
                    VectorSparseG &rt,
                    VectorSparseG &s,
                    VectorSparseG &p,
                    VectorSparseG &rold,
                    VectorSparseG &h1,
                    VectorSparseG &h2) {
    double alpha;
    double res;
    double beta;
    double omega;
    // solves  Ax = f;
    // r = A*x - f;

    VectorSparseG h3(*b.getSparseGrid());
    matrix.multiplication(x, r); // = A*x

    r = b - r;
    rt = r;
    //u = r;
    p = r;

    res = product(r, r);

    //cout << "\n Solve cg" << endl;
    //cout << " First residuum:" << delta << endl;

    int zahl = 0;
    for (int i = 1; i <= maxIteration && res > eps; ++i) {
        zahl++;
        h1 = 0.0;

        matrix.multiplication(p, h1);


        alpha = product(r, rt) / product(h1, rt);
        s = r - alpha*h1;
        h2= 0.0;
        matrix.multiplication(s,h2);

        omega = product(s,h2)/product(h2,h2);
        x = x + alpha*p+omega*s;
        rold = r;
        r= s - omega*h2;
        beta = (alpha*product(r,rt))/(omega*product(rold,rt));
        p = r + beta*(p-omega*h1);



        res = product(r, r);

        cout << "number iteration: " << zahl << " eps: " << eps << "    residuum:  " << res << endl;



    }
    cout << "number iteration: " << zahl << " eps: " << eps << "    residuum:  " << res << endl;

}




void gauss_seidel(VectorSparseG&b, VectorSparseG& x){

    IteratorAllExact iter2(b.getSparseGrid(), MaximumDepth, MaximumDepth);



    while (iter2.hasNext()) {

        IndexDimension i = *iter2.getIndex();
        IteratorAllExact iter3(b.getSparseGrid(), MaximumDepth, MaximumDepth);
        double val = 0.0;
        while (iter3.hasNext()) {

            IndexDimension j = *iter3.getIndex();
            if (j != i) {
                val = val + (matrix_eintrag(i, j, *x.getSparseGrid())*x.getValue(j));
            }
        }
        double val2= (b.getValue(i)-val)/matrix_eintrag(i,i,*x.getSparseGrid());
        x.setValue(i,val2);
    }
}



int main(int argc, char **argv) {

    AdaptiveSparseGrid grid;

    AdaptiveSparseGrid full;
    fullgrid(8,full);
    fullgrid(3,grid);
    full.completeGrid();



//   GridVersion version(&grid);
//    int gridversion = 0;
//    if(argc > 1){
//        gridversion = *argv[1]- '0';
//   }
//   version.complete(gridversion);
    IndexDimension centerpoint;
   grid.AddRecursiveSonsOfPoint(centerpoint,1);

/*   grid.AddPoint(centerpoint.rightSon(0).leftSon(1));
   grid.AddPoint(centerpoint.leftSon(1).rightSon(1));
   grid.AddPoint(centerpoint.leftSon(1).leftSon(1));
   grid.AddPoint(centerpoint.rightSon(1).leftSon(1));
   grid.AddPoint(centerpoint.rightSon(1).rightSon(1));*/
   /*
grid.AddPoint(centerpoint.rightSon(0).rightSon(0).leftSon(1).leftSon(1));
    grid.AddPoint(centerpoint.rightSon(1).rightSon(1).leftSon(0).leftSon(0));
    grid.AddPoint(centerpoint.leftSon(0).leftSon(0).leftSon(1));
    grid.AddPoint(centerpoint.leftSon(0).leftSon(1).leftSon(1));
    grid.AddPoint(centerpoint.rightSon(0).rightSon(1).rightSon(1));
    grid.AddPoint(centerpoint.rightSon(0).rightSon(0).rightSon(1));
    grid.AddPoint(centerpoint.rightSon(0).leftSon(1).leftSon(1));
    grid.AddPoint(centerpoint.rightSon(1).leftSon(0).leftSon(0));
    grid.AddPoint(centerpoint.leftSon(0).rightSon(1).rightSon(1));
    grid.AddPoint(centerpoint.leftSon(1).rightSon(0).rightSon(0));*/
    grid.completeGrid();
//   grid.AddPoint(centerpoint.rightSon(0).leftSon(1).leftSon(0));



    grid.PrintActiveHanging(4);
    VectorSparseG u(grid);
    VectorSparseG prew(grid);
    Coordinate X(grid,0);
    Coordinate Y(grid,1);

    IteratorObject inner;
   // prew = 1.0| inner;
    prew.setValue(centerpoint.leftSon(0).leftSon(1), 1.0);
    prew.setValue(centerpoint.leftSon(0).rightSon(1),1.0);
    prew.setValue(centerpoint.rightSon(0).leftSon(1), 1.0);
    prew.setValue(centerpoint.rightSon(0).rightSon(1),1.0);
    IndexDimension centerPoint;
    VectorSparseG prew_full(full);
    prew_full = prew;
    prew_full.PrintDouble(2);

    VectorSparseG u_full(full);

    calcU2D(prew_full,u_full);

    VectorSparseG u_vergleich(grid);
    u_vergleich = u_full;
    u_full.PrintDouble(2);
    u_vergleich.PrintDouble(3);

/*
    VectorSparseG w(grid), w2(grid);
    w2 = 1.0 | inner;

    u = 0.0;
    VectorSparseG prew_old(grid);

    //MatrixVectorPrewaveletBasisTwoD A(u, w, w2);
    //A.multiplication(prew, u);
    u = 0.0;
    cout << grid.getMaxDepth(0) << grid.getMaxDepth(1) << endl;
    int end = max(grid.getMaxDepth(0),grid.getMaxDepth(1));
    end = 3;
    for(int k=2; k < end; k++){
        MatrixPrewTest M(k,&grid);
        M.multiplication(prew,u);
        //prew = u;
    }



    cout << "u nach M" << endl;
    u.PrintDouble(4);
    cout << "u_vergleich" << endl;
    u_vergleich.PrintDouble(5);
    prew.PrintDouble(4);





//    VectorSparseG r(grid),g(grid),d(grid);
//    solve_cg(500,0.001,A,prew,r,u,g,d);
    prew = 0.0;

   // prew = 1.0 | inner;

    w2 = 1.0 | inner;
   // u = 0.0;
    w = 0.0;
    int depth = grid.getMaxDepth(1);
    if(grid.getMaxDepth(0)>grid.getMaxDepth(1)) depth =grid.getMaxDepth(0);
   depth++;


    for(int i=0; i < 1; i++) {


        cout << "umrechnung" <<endl;
        for(int k = depth-1; k>1; k--) {

            MatrixPrewTest M(k, &grid);
            prew = 0.0;
            u.PrintDouble(4);
            //M.multiplication(prew, u);

           // solve_cg(100,0.01,M,prew,r,u,g,d);
            //solve_cgs(300, 1e-5,M, prew, r, u, rt, u2, p, q, rold, h1, h2);
           // solve_bicgstab(5000, 1e-2,M,prew,r,u,rt,s,p,rold,h1,h2);
            cout << "PREW" << endl;


          u = 0.0;
          IteratorAllExact iter(u.getSparseGrid(),MaximumDepth,MaximumDepth);
          while(iter.hasNext()){
              IndexDimension point = *iter.getIndex();
              if(point.getDepth(0)<k && point.getDepth(1)<k){
                  u.setValue(point,prew.getValue(point));
              }else{

                  if(!grid.getChecked(point)) {
                      prew_old.setValue(point, prew.getValue(point));
                      grid.setChecked(point);
                  }
              }

          }

          if(k==2) {
              prew_old.setValue(centerPoint, u.getValue(centerPoint));

          }


        }



prew_old.PrintDouble(4);






    }*/
/*
        MatrixVectorPrewaveletBasisTwoD A(u, w, w2);
        A.multiplication(prew, u);
        A.multiplication_transpose(u,w);
        u = w;
        w = 0.0;

        A.array_matrix(mat,w,w2);
        ofstream file;
        file.open("matrix.csv");

        for(int i=0; i < numberinner; i++) {
            for (int j = 0; j < numberinner; j++) {
                file << mat[i * numberinner + j] << ",";
            }
            file << "\n";
        }
        file.close();
        cout << "csv file fertig" << endl;

       // SparseGridOperation::calcHier(prew_old,u);
        u.PrintDouble(4);
        //solve_cg(500,1e-10,A,prew_old, r, u, g, d);
        //solve_cgs(10, 1e-3, A, prew_old, r, u, rt, u2, p, q, rold, h1, h2);
        r = 0.0;
        rt = 0.0;
        s = 0.0;
        p = 0.0;
        rold = 0.0;
        h1= 0.0;
        h2= 0.0;
        solve_bicgstab(5000, 1e-3,A,prew_old,r,u,rt,s,p,rold,h1,h2);
        //
        double res = 1.0;

    */
/*for(int l = 0; l < 10000 && res > 1e-6; l++){
            gauss_seidel(u,prew_old);
            d = r-prew_old;
            r = prew_old;
            cout << L_infty(d) << endl;
            res = L_infty(d);
        }*//*

        prew_old.PrintDouble(4);

        d = 0.0;

        d = prew - prew_old;


        cout << L_infty(d) << endl;
        u = 0.0;
        A.multiplication(prew_old,u);



        prew_full = 0.0;
        prew_full = prew;


        u_full = 0.0;
        calcU2D(prew_full,u_full);
        u_vergleich = u_full;

        u.PrintDouble(4);
        u_vergleich.PrintDouble(4);
        d = 0.0;
        d = u - u_vergleich;
        cout << L_infty(d) << endl;
    }
*/



















/*for(int i=0; i <2; i++) {

        IteratorAllExact iter2(u.getSparseGrid(), MaximumDepth, MaximumDepth);
        while (iter2.hasNext()) {
            IndexDimension point = *iter2.getIndex();


            if (true|| point==centerpoint || point == centerpoint.leftSon(0) ||point == centerpoint.rightSon(0)) {

                IteratorAllExact iter3(&grid, MaximumDepth, MaximumDepth);
                // Ax = b -> M(prew)=u wobei M in w gespeichert ist
                double val = u.getValue(point);
                while (iter3.hasNext()) {

                        IndexDimension Index = *iter3.getIndex();
                        if(true|| Index == centerpoint || Index == centerpoint.leftSon(0) || Index == centerpoint.rightSon(0)) {
                            if (Index != point) {
                                //TODO: gausseidel richtig

                                w = 0.0;
                                apply_stencil(Index, w, w2);
                                prolongation(w, 0, Index.getDepth(0));
                                prolongation(w, 1, Index.getDepth(1));

                                val = val - (w.getValue(point) * prew.getValue(Index));

                            }
                        }

                }
                w = 0.0;
                apply_stencil(point, w, w2);


                prolongation(w, 0, point.getDepth(0));
                prolongation(w, 1, point.getDepth(1));


                val = (1.0/w.getValue(point))*val;

                prew.setValue(point,val);





            }
        }
    prew.PrintDouble(4);
    }*/

/*    IndexDimension point = centerpoint.leftSon(0);
    w = 0.0;
    u.PrintDouble(4);
    apply_stencil(point, w, u);
    prolongation(w, 0, 1);
    prolongation(w, 1, 1);
    w.PrintDouble(4);
    IteratorAllExact iter3(&grid, MaximumDepth, MaximumDepth);
    while (iter3.hasNext()) {
        IndexDimension Index = *iter3.getIndex();
        if(Index.isNotAtBoundary()) {
            if (Index != point)
                u.setValue(Index, u.getValue(Index) - w.getValue(Index));
            if (Index == point)
                u.setValue(Index, w.getValue(Index));
        }
    }
    u.PrintDouble(4);*/
cout << "fertig" << endl;



return 1;



}
