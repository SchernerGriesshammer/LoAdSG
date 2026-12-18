//
// Created by to35jepo on 4/12/23.
//

#include <omp.h>
#include "GridGeneration.h"
#include "../iterator/RectangularIterator.h"
#include "../iterator/depthIterator.h"
#include "../mympi.h"

#include <array>
#include <map>
#include <unordered_map>
#include <algorithm>



void support(const IndexDimension& P, IndexDimension& Imin, IndexDimension& Imax){
    Depth TP(P);
    Imin = P;
    Imax = P;
    for(int d=0; d<DimensionSparseGrid; d++){

        int t= TP.at(d);

        if(t<=2){
            Imin.replace(d,0);
            Imax.replace(d,1);
        }else {
            if (P.isLinksRandNah(d)){
                Imin.replace(d,0);
            }else{
                Imin = Imin.nextLeft(d).nextLeft(d,t).nextLeft(d,t);
            }
            if (P.isRechtsRandNah(d)){
                Imax.replace(d,1);
            }else{
                Imax = Imax.nextRight(d).nextRight(d,t).nextRight(d,t);
            }
        }
    }
}
bool overlap2(const IndexDimension& P, const IndexDimension& Q,IndexDimension& Imin, IndexDimension& Imax){

    Depth TP(P);
    Depth TQ(Q);

    IndexDimension IminP = P;
    IndexDimension ImaxP = P;

    IndexDimension IminQ = Q;
    IndexDimension ImaxQ = Q;

    for(int d=0; d<DimensionSparseGrid; d++){

        int t= TP.at(d);

        if(t<=2){
            IminP.replace(d,0);
            ImaxP.replace(d,1);

        }else {
            if (P.isLinksRandNah(d)){
                IminP.replace(d,0);
            }else{
                IminP = IminP.nextLeft(d).nextLeft(d,t).nextLeft(d,t);
            }
            if (P.isRechtsRandNah(d)){
                ImaxP.replace(d,1);
            }else{
                ImaxP = ImaxP.nextRight(d).nextRight(d,t).nextRight(d,t);
            }
        }



        t= TQ.at(d);

        if(t<=2){
            IminQ.replace(d,0);
            ImaxQ.replace(d,1);

        }else {
            if (Q.isLinksRandNah(d)){
                IminQ.replace(d,0);
            }else{
                IminQ = IminQ.nextLeft(d).nextLeft(d,t).nextLeft(d,t);
            }
            if (Q.isRechtsRandNah(d)){
                ImaxQ.replace(d,1);
            }else{
                ImaxQ = ImaxQ.nextRight(d).nextRight(d,t).nextRight(d,t);
            }
        }

        if(ImaxQ.coordinate(d)<IminP.coordinate(d) || ImaxP.coordinate(d)<IminQ.coordinate(d)) {
            return false;
        }


        if(IminP.coordinate(d)>IminQ.coordinate(d))
            Imin.replace(d,IminP.getIndex(d));
        else
            Imin.replace(d,IminQ.getIndex(d));

        if(ImaxP.coordinate(d)<ImaxQ.coordinate(d))
            Imax.replace(d,ImaxP.getIndex(d));
        else
            Imax.replace(d,ImaxQ.getIndex(d));
    }

    return true;



}

bool overlap(unsigned long p,unsigned long q, IndexDimension& Imin, IndexDimension& Imax, AdaptiveSparseGrid& grid){
    IndexDimension IminP,IminQ,ImaxP,ImaxQ;

    // ToDo: Speichere IminP und ImaxP für jeden Punkt einmal!

    IminP = grid.getSupportIMin(p);
    ImaxP = grid.getSupportIMax(p);

    IminQ = grid.getSupportIMin(q);
    ImaxQ = grid.getSupportIMax(q);






    for(int d=0; d<DimensionSparseGrid; d++){
        if(ImaxQ.coordinate(d)<IminP.coordinate(d) || ImaxP.coordinate(d)<IminQ.coordinate(d)) {
            return false;
        }


        if(IminP.coordinate(d)>IminQ.coordinate(d))
            Imin.replace(d,IminP.getIndex(d));
        else
            Imin.replace(d,IminQ.getIndex(d));

        if(ImaxP.coordinate(d)<ImaxQ.coordinate(d))
            Imax.replace(d,ImaxP.getIndex(d));
        else
            Imax.replace(d,ImaxQ.getIndex(d));
    }

    return true;

}

Depth max(Depth& TP, Depth& TQ){
    Depth T=TQ;
    for(int d=0;d<DimensionSparseGrid;d++){
        if(TP.at(d)>TQ.at(d))
            T.set(TP.at(d),d);
    }
    return T;
}

bool refill(AdaptiveSparseGrid& grid, IndexDimension P, IndexDimension Q, Depth T, unsigned long p, unsigned long q){

    bool returnbool=false;

        IndexDimension Imin, Imax;



        if (overlap(p, q, Imin, Imax, grid)) {


            bool addNodes = false;


            for(RectangularIteratorExact iter(Imin, Imax, T); iter.goon(); ++iter) {
                IndexDimension I = iter.getIndex();
                Depth Tneu(I);
                unsigned long k;
                if (Tneu == T) {
                    if (grid.occupied(k, I)) {
                            addNodes = true;
                            break;
                    }
                }
            }

            if (addNodes) {
                for(RectangularIteratorExact iter(Imin, Imax, T); iter.goon(); ++iter) {
                    IndexDimension I = iter.getIndex();
                    if(I.isNotAtBoundary()){
                        Depth Tneu(I);
                        unsigned long k;
                        if (Tneu == T) {
                            if (!grid.occupied(k, I)) {
                                grid.AddPoint(I, false);
                                returnbool = true;
                            }
                        }
                    }
                }
            }
        }


    return returnbool;
}

bool refill_NEU(AdaptiveSparseGrid& grid, IndexDimension P, IndexDimension Q, Depth T, unsigned long p, unsigned long q, std::vector<IndexDimension>& pointsToAdd){

    bool returnbool=false;

    IndexDimension Imin, Imax;



    if (overlap(p, q, Imin, Imax, grid)) {


        bool addNodes = false;



        for(RectangularIteratorExact iter(Imin, Imax, T); iter.goon(); ++iter) {
            IndexDimension I = iter.getIndex();
            Depth Tneu(I);
            unsigned long k;
            if (Tneu == T) {
                if (grid.occupied(k, I)) {
                    addNodes = true;
                    break;
                }
            }
        }

        if (addNodes) {

            for(RectangularIteratorExact iter(Imin, Imax, T); iter.goon(); ++iter) {
                IndexDimension I = iter.getIndex();
                if(I.isNotAtBoundary()){
                    Depth Tneu(I);
                    unsigned long k;
                    if (Tneu == T) {
                        if (!grid.occupied(k, I)) {

                            //grid.AddPoint(I, false);

                            pointsToAdd.push_back(I);
                            returnbool = true;
                        }
                    }
                }
            }
        }
    }


    return returnbool;
}

// refill_v2 / refill_NEU_v2: functionally identical to refill()/refill_NEU() (same
// D_(p,q)^full completion criterion), but faster in two ways:
//  1. The "does this box already contain an occupied depth-T point" check and the
//     "add every missing depth-T point" fill are done in a single RectangularIteratorExact
//     pass instead of two. Cells seen before the first occupied hit are buffered in
//     `pending` and only committed if a hit is found later in the same pass; cells seen
//     after the hit are added immediately. This preserves the original semantics (add
//     nothing unless some point in the box already exists) while walking the box once.
//  2. occupied() checks go through the depth-T SingleDepthHashGrid (fetched once, outside
//     the loop) instead of the whole-grid hash table. Every candidate cell here already
//     satisfies Tneu == T, and every point added to the grid is unconditionally registered
//     in its own depth's SingleDepthHashGrid too (see setIndexInTable()), so this is the
//     same lookup restricted to a much smaller, depth-local table.
bool refill_v2(AdaptiveSparseGrid& grid, IndexDimension P, IndexDimension Q, Depth T, unsigned long p, unsigned long q){

    bool returnbool = false;

    IndexDimension Imin, Imax;

    if (overlap(p, q, Imin, Imax, grid)) {

        SingleDepthHashGrid& depthGrid = grid.getMultiDepthHashGrid()->getGridForDepth(T);

        bool addNodes = false;
        std::vector<IndexDimension> pending;

        for (RectangularIteratorExact iter(Imin, Imax, T); iter.goon(); ++iter) {
            IndexDimension I = iter.getIndex();
            Depth Tneu(I);
            if (!(Tneu == T)) continue;

            unsigned long k;
            if (depthGrid.occupied(k, I)) {
                addNodes = true;
            } else if (I.isNotAtBoundary()) {
                if (addNodes) {
                    grid.AddPoint(I, false);
                    returnbool = true;
                } else {
                    pending.push_back(I);
                }
            }
        }

        if (addNodes) {
            for (const IndexDimension& I : pending) {
                grid.AddPoint(I, false);
                returnbool = true;
            }
        }
    }

    return returnbool;
}

// Parallel-safe counterpart to refill_v2(), matching refill_NEU()'s contract: never calls
// AddPoint() (not thread-safe), instead appends missing points to the caller-owned
// `pointsToAdd` buffer. Callers running this inside an OpenMP region must ensure every
// depth T passed in already has its SingleDepthHashGrid created (see addPoints2_omp_v2()) -
// getGridForDepth() lazily inserts into a shared unordered_multimap on a miss, which is not
// thread-safe.
bool refill_NEU_v2(AdaptiveSparseGrid& grid, IndexDimension P, IndexDimension Q, Depth T, unsigned long p, unsigned long q, std::vector<IndexDimension>& pointsToAdd){

    bool returnbool = false;

    IndexDimension Imin, Imax;

    if (overlap(p, q, Imin, Imax, grid)) {

        SingleDepthHashGrid& depthGrid = grid.getMultiDepthHashGrid()->getGridForDepth(T);

        bool addNodes = false;
        std::vector<IndexDimension> pending;

        for (RectangularIteratorExact iter(Imin, Imax, T); iter.goon(); ++iter) {
            IndexDimension I = iter.getIndex();
            Depth Tneu(I);
            if (!(Tneu == T)) continue;

            unsigned long k;
            if (depthGrid.occupied(k, I)) {
                addNodes = true;
            } else if (I.isNotAtBoundary()) {
                if (addNodes) {
                    pointsToAdd.push_back(I);
                    returnbool = true;
                } else {
                    pending.push_back(I);
                }
            }
        }

        if (addNodes) {
            for (const IndexDimension& I : pending) {
                pointsToAdd.push_back(I);
                returnbool = true;
            }
        }
    }

    return returnbool;
}



bool refill2(AdaptiveSparseGrid& grid, IndexDimension P, IndexDimension Q, Depth T){

    bool returnbool = false;


    IndexDimension Imin, Imax;





   if (overlap2(P, Q, Imin, Imax)) {


            bool addNodes = false;
            bool FullNode = false;


/*
           for(RectangularIteratorExact iter(Imin, Imax, T); iter.goon(); ++iter) {
                IndexDimension I = iter.getIndex();
                Depth Tneu(I);
                unsigned long k;
                if (Tneu == T) {
                    bool occu = grid.occupied(k,I);
                    if(!occu && FullNode){
                        addNodes = true;
                        break;
                    }
                    if(occu && !FullNode){
                        FullNode = true;
                    }
                }
            }*/

            if (addNodes) {
                for(RectangularIteratorExact iter(Imin, Imax, T); iter.goon(); ++iter){
                    IndexDimension I = iter.getIndex();
                    if(I.isNotAtBoundary())
                        if(grid.AddPoint(I, false)){
                            returnbool = true;
                        }
                }
            }
        }




    return returnbool;
}

void addPoints(AdaptiveSparseGrid& dGrid){


    for (bool changed = true; changed;) {
        changed = false;
        for (unsigned long k = 0; k < dGrid.getMaximalOccupiedSecondTable(); k++) {
            if (dGrid.getActiveTable()[k]) {

                for (unsigned long j = k + 1; j < dGrid.getMaximalOccupiedSecondTable(); j++) {
                    if (dGrid.getActiveTable()[j]) {
                        IndexDimension P = dGrid.getIndexOfTable(k);
                        IndexDimension Q = dGrid.getIndexOfTable(j);
/*                        if (refill(dGrid, P, Q)) {
                            changed = true;
                        }*/
                    }
                }
            }
        }
    }
}

void addPoints2(AdaptiveSparseGrid& dGrid){

    DepthList list(dGrid);
    for (bool changed = true; changed;) {
        changed = false;

        for (auto it = list.begin_all(); it != list.end_all(); ++it) {
            Depth T1 = *it;
            auto it2 = it;
            ++it2;
            for (; it2 != list.end_all(); ++it2) {
                Depth T2 = *it2;


                int lone = 0;
                for (int d = 0; d < DimensionSparseGrid; d++) {
                    if (T1.at(d) != T2.at(d)) {
                        lone++;
                    }
                }

                if (lone >= 2) {

                    Depth T = max(T1,T2);




                    SingleDepthHashGrid &depthGrid1 = dGrid.getMultiDepthHashGrid()->getGridForDepth(T1);
                    SingleDepthHashGrid &depthGrid2 = dGrid.getMultiDepthHashGrid()->getGridForDepth(T2);

                    const auto &mapping1 = depthGrid1._mapPosToGridPos;
                    const auto &mapping2 = depthGrid2._mapPosToGridPos;
                    for (size_t i = 0; i < mapping1.size(); i++) {
                        IndexDimension I1 = dGrid.getIndexOfTable(mapping1[i]);

                        if (dGrid.getActiveTable()[mapping1[i]]) {
                            for (size_t j = 0; j < mapping2.size(); j++) {
                                if (dGrid.getActiveTable()[mapping2[j]]) {

                                    IndexDimension I2 = dGrid.getIndexOfTable(mapping2[j]);


                                   if (refill(dGrid, I1, I2,T,mapping1[i],mapping2[j])) {

                                        changed = true;

                                    }
                                }
                            }
                        }
                    }
                }

            }

        }
    }



/*
    for (bool changed = true; changed;) {
        changed = false;
        for (unsigned long k = 0; k < dGrid.getMaximalOccupiedSecondTable(); k++) {
            if (dGrid.getActiveTable()[k]) {

                for (unsigned long j = k + 1; j < dGrid.getMaximalOccupiedSecondTable(); j++) {
                    if (dGrid.getActiveTable()[j]) {
                        IndexDimension P = dGrid.getIndexOfTable(k);
                        IndexDimension Q = dGrid.getIndexOfTable(j);
                        if (refill(dGrid, P, Q)) {
                            changed = true;
                        }
                    }
                }
            }
        }
    }*/
}

void addPoints2_omp(AdaptiveSparseGrid& dGrid){

    struct RefillCandidate {
        IndexDimension I1, I2;
        Depth T;
        unsigned long p, q;
    };

    // The set of active points (and which depth each belongs to) never changes during
    // addPoints2: refill/refill_NEU only ever add new points as hanging (AddPoint(I,false)),
    // and never flip an existing point's active flag. So this depth-pair / active-point-pair
    // enumeration is invariant across "changed" passes - build it once.
    std::vector<RefillCandidate> candidates;

    DepthList list(dGrid);
    for (auto it = list.begin_all(); it != list.end_all(); ++it) {
        Depth T1 = *it;
        auto it2 = it;
        ++it2;
        for (; it2 != list.end_all(); ++it2) {
            Depth T2 = *it2;

            int lone = 0;
            for (int d = 0; d < DimensionSparseGrid; d++) {
                if (T1.at(d) != T2.at(d)) {
                    lone++;
                }
            }

            if (lone >= 2) {

                Depth T = max(T1,T2);

                SingleDepthHashGrid &depthGrid1 = dGrid.getMultiDepthHashGrid()->getGridForDepth(T1);
                SingleDepthHashGrid &depthGrid2 = dGrid.getMultiDepthHashGrid()->getGridForDepth(T2);

                const auto &mapping1 = depthGrid1._mapPosToGridPos;
                const auto &mapping2 = depthGrid2._mapPosToGridPos;
                for (size_t i = 0; i < mapping1.size(); i++) {
                    if (dGrid.getActiveTable()[mapping1[i]]) {
                        IndexDimension I1 = dGrid.getIndexOfTable(mapping1[i]);

                        for (size_t j = 0; j < mapping2.size(); j++) {
                            if (dGrid.getActiveTable()[mapping2[j]]) {
                                IndexDimension I2 = dGrid.getIndexOfTable(mapping2[j]);

                                candidates.push_back({I1, I2, T, mapping1[i], mapping2[j]});
                            }
                        }
                    }
                }
            }
        }
    }

    long numCandidates = (long) candidates.size();
    int maxThreads = omp_get_max_threads();

    for (bool changed = true; changed;) {
        changed = false;

        // Each thread accumulates into its own slot - no shared vector, no critical section.
        // AddPoint (not thread-safe: mutates shared hash tables) is never called inside the
        // parallel region; all points found this pass are applied afterward, serially.
        std::vector<std::vector<IndexDimension>> perThreadPoints(maxThreads);
        std::vector<char> perThreadChanged(maxThreads, 0);

        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            std::vector<IndexDimension> &localPoints = perThreadPoints[tid];

            #pragma omp for schedule(dynamic)
            for (long idx = 0; idx < numCandidates; idx++) {
                const RefillCandidate &c = candidates[idx];
                if (refill_NEU(dGrid, c.I1, c.I2, c.T, c.p, c.q, localPoints)) {
                    perThreadChanged[tid] = 1;
                }
            }
        }

        for (int t = 0; t < maxThreads; t++) {
            if (perThreadChanged[t]) changed = true;
            for (const IndexDimension &I : perThreadPoints[t]) {
                dGrid.AddPoint(I, false);
            }
        }
    }
}

// Same depth-pair / active-point-pair enumeration as addPoints2(), but calling refill_v2()
// (single-pass box scan, depth-local occupied() lookups) instead of refill().

void addPoints2_v2(AdaptiveSparseGrid& dGrid){

    DepthList list(dGrid);
    for (bool changed = true; changed;) {
        changed = false;

        for (auto it = list.begin_all(); it != list.end_all(); ++it) {
            Depth T1 = *it;
            auto it2 = it;
            ++it2;
            for (; it2 != list.end_all(); ++it2) {
                Depth T2 = *it2;

                int lone = 0;
                for (int d = 0; d < DimensionSparseGrid; d++) {
                    if (T1.at(d) != T2.at(d)) {
                        lone++;
                    }
                }

                if (lone >= 2) {

                    Depth T = max(T1,T2);

                    SingleDepthHashGrid &depthGrid1 = dGrid.getMultiDepthHashGrid()->getGridForDepth(T1);
                    SingleDepthHashGrid &depthGrid2 = dGrid.getMultiDepthHashGrid()->getGridForDepth(T2);

                    const auto &mapping1 = depthGrid1._mapPosToGridPos;
                    const auto &mapping2 = depthGrid2._mapPosToGridPos;
                    for (size_t i = 0; i < mapping1.size(); i++) {
                        IndexDimension I1 = dGrid.getIndexOfTable(mapping1[i]);

                        if (dGrid.getActiveTable()[mapping1[i]]) {
                            for (size_t j = 0; j < mapping2.size(); j++) {
                                if (dGrid.getActiveTable()[mapping2[j]]) {

                                    IndexDimension I2 = dGrid.getIndexOfTable(mapping2[j]);

                                   if (refill_v2(dGrid, I1, I2,T,mapping1[i],mapping2[j])) {

                                        changed = true;

                                    }
                                }
                            }
                        }
                    }
                }

            }

        }
    }
}

// Same candidate-list / per-thread-buffer structure as addPoints2_omp(), but calling
// refill_NEU_v2() instead of refill_NEU(). refill_NEU_v2() reads (and, on a miss, would
// insert into) MultiDepthHashGrid's shared depth map via getGridForDepth() - not safe to
// call concurrently on an unseen depth. Every candidate's T is therefore pre-created here,
// serially, before the parallel region; every T value refill_NEU_v2() will ever see across
// every "changed" pass comes from this same fixed candidate list (see addPoints2_omp()'s
// comment on why the candidate list itself is pass-invariant), and any point later added by
// AddPoint() lands in one of these same pre-created depth buckets (it's added at exactly
// depth T, see refill_NEU_v2()) - so no further creation is ever needed inside the loop.
void addPoints2_omp_v2(AdaptiveSparseGrid& dGrid){

    struct RefillCandidate {
        IndexDimension I1, I2;
        Depth T;
        unsigned long p, q;
    };

    std::vector<RefillCandidate> candidates;

    DepthList list(dGrid);
    for (auto it = list.begin_all(); it != list.end_all(); ++it) {
        Depth T1 = *it;
        auto it2 = it;
        ++it2;
        for (; it2 != list.end_all(); ++it2) {
            Depth T2 = *it2;

            int lone = 0;
            for (int d = 0; d < DimensionSparseGrid; d++) {
                if (T1.at(d) != T2.at(d)) {
                    lone++;
                }
            }

            if (lone >= 2) {

                Depth T = max(T1,T2);

                SingleDepthHashGrid &depthGrid1 = dGrid.getMultiDepthHashGrid()->getGridForDepth(T1);
                SingleDepthHashGrid &depthGrid2 = dGrid.getMultiDepthHashGrid()->getGridForDepth(T2);

                const auto &mapping1 = depthGrid1._mapPosToGridPos;
                const auto &mapping2 = depthGrid2._mapPosToGridPos;
                for (size_t i = 0; i < mapping1.size(); i++) {
                    if (dGrid.getActiveTable()[mapping1[i]]) {
                        IndexDimension I1 = dGrid.getIndexOfTable(mapping1[i]);

                        for (size_t j = 0; j < mapping2.size(); j++) {
                            if (dGrid.getActiveTable()[mapping2[j]]) {
                                IndexDimension I2 = dGrid.getIndexOfTable(mapping2[j]);

                                candidates.push_back({I1, I2, T, mapping1[i], mapping2[j]});
                            }
                        }
                    }
                }
            }
        }
    }

    // Return value intentionally discarded: this call is here purely for its side effect.
    // getGridForDepth() inserts a new SingleDepthHashGrid into the shared depth map on a
    // miss - not safe to do concurrently. Forcing every needed depth to exist now, serially,
    // means every getGridForDepth() call made later from inside the parallel region below
    // (via refill_NEU_v2) is guaranteed to only ever hit the safe, read-only "found it" path.
    for (const RefillCandidate &c : candidates) {
        (void) dGrid.getMultiDepthHashGrid()->getGridForDepth(c.T);
    }

    long numCandidates = (long) candidates.size();
    int maxThreads = omp_get_max_threads();

    for (bool changed = true; changed;) {
        changed = false;

        std::vector<std::vector<IndexDimension>> perThreadPoints(maxThreads);
        std::vector<char> perThreadChanged(maxThreads, 0);

        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            std::vector<IndexDimension> &localPoints = perThreadPoints[tid];

            #pragma omp for schedule(dynamic)
            for (long idx = 0; idx < numCandidates; idx++) {
                const RefillCandidate &c = candidates[idx];
                if (refill_NEU_v2(dGrid, c.I1, c.I2, c.T, c.p, c.q, localPoints)) {
                    perThreadChanged[tid] = 1;
                }
            }
        }

        for (int t = 0; t < maxThreads; t++) {
            if (perThreadChanged[t]) changed = true;
            for (const IndexDimension &I : perThreadPoints[t]) {
                dGrid.AddPoint(I, false);
            }
        }
    }
}

void addPoints2_NEU(AdaptiveSparseGrid& dGrid, DepthList list) {

    int rank=0; int size=1;
#ifdef MY_MPI_ON
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        MPI_Comm_size(MPI_COMM_WORLD, &size);

#endif
    //DepthList list(dGrid);

    std::vector<Depth> dlist;
    for (auto it = list.begin_all(); it != list.end_all(); ++it) {
        Depth T1 = *it;
        dlist.push_back(T1);
    }

    for (bool changed = true; changed;) {
        changed = false;

        std::vector<IndexDimension> pointsToAdd;

        for (int i1 = 0; i1 < dlist.size(); i1++) {
                if (i1 % dlist.size() == rank) {
                    Depth T1 = dlist.at(i1);
                    auto i2 = i1;
                    ++i2;
                    for (; i2 < dlist.size(); i2++) {
                        Depth T2 = dlist.at(i2);


                        int lone = 0;
                        for (int d = 0; d < DimensionSparseGrid; d++) {
                            if (T1.at(d) != T2.at(d)) {
                                lone++;
                            }
                        }

                        if (lone >= 2) {

                            Depth T = max(T1, T2);


                            SingleDepthHashGrid &depthGrid1 = dGrid.getMultiDepthHashGrid()->getGridForDepth(T1);
                            SingleDepthHashGrid &depthGrid2 = dGrid.getMultiDepthHashGrid()->getGridForDepth(T2);

                            const auto &mapping1 = depthGrid1._mapPosToGridPos;
                            const auto &mapping2 = depthGrid2._mapPosToGridPos;

                            #pragma omp parallel for schedule(dynamic)
                            for (size_t i = 0; i < mapping1.size(); i++) {
                                IndexDimension I1 = dGrid.getIndexOfTable(mapping1[i]);

                                if (dGrid.getActiveTable()[mapping1[i]]) {
                                    for (size_t j = 0; j < mapping2.size(); j++) {
                                        if (dGrid.getActiveTable()[mapping2[j]]) {


                                            IndexDimension I2 = dGrid.getIndexOfTable(mapping2[j]);


                                            if (refill_NEU(dGrid, I1, I2, T, mapping1[i], mapping2[j], pointsToAdd)) {
                                                changed = true;

                                            }


                                        }
                                    }
                                }
                            }

                        }

                    }


                    for (IndexDimension I: pointsToAdd) {
                        dGrid.AddPoint(I, false);
                    }

#ifdef MY_MPI_ON
                    int numberAddPoints[size];
                    int numberAddPoints_send = pointsToAdd.size();
                    int numberAddPoints_rec = 0;
                    MPI_Request request;


                    for (int i = 0; i < size; i++) {
                        if (i != rank) {

                            MPI_Isend(&numberAddPoints_send, 1, MPI_INT, i, 0, MPI_COMM_WORLD, &request);
                            MPI_Irecv(&numberAddPoints_rec, 1, MPI_INT, i, 0, MPI_COMM_WORLD, &request);
                            numberAddPoints[i] = numberAddPoints_rec;
                            if (numberAddPoints_rec > 0) changed = true;
                        }
                    }
                    for (int i = 0; i < size; i++) {
                        if (i != rank) {
                            int index[DimensionSparseGrid];
                            if(pointsToAdd.size()>0){
                            for (IndexDimension I: pointsToAdd) {
                                for (int d = 0; d < DimensionSparseGrid; d++) {
                                    index[d] = I.getIndex(d);
                                }
                                MPI_Isend(&index, DimensionSparseGrid, MPI_INT, i, 0, MPI_COMM_WORLD, &request);
                            }
                            }
                            if(numberAddPoints[i]>0){
                            IndexDimension I;
                            for (int k = 0; k < numberAddPoints[i]; k++) {

                                MPI_Irecv(&index, DimensionSparseGrid, MPI_INT, i, 0, MPI_COMM_WORLD, &request);
                                for (int d = 0; d < DimensionSparseGrid; d++) {
                                    I.replace(d, index[d]);
                                }
                                dGrid.AddPoint(I, false);
                            }
                            }
                        }
                    }
                   MPI_Barrier(MPI_COMM_WORLD);
#endif
                }
        }

    }

}



void addPoints(AdaptiveSparseGrid& dGrid, IndexDimension P){


                for (unsigned long j = 0; j < dGrid.getMaximalOccupiedSecondTable(); j++) {
                    if (dGrid.getActiveTable()[j]) {
                        IndexDimension Q = dGrid.getIndexOfTable(j);
            /*            if(refill(dGrid, P, Q)) {

                        }*/
                    }
                }

}

// =====================================================================================
// LocallyFullOverlap: Ersatz fuer addPoints2 (gleiches Ergebnis, Def. 3/4 der Dissertation)
// =====================================================================================
//
// addPoints2 prueft fuer alle Tiefenpaare (T1,T2) alle Paare aktiver Punkte (p,q), scannt
// die Schnittbox supp(phi_p) ∩ supp(phi_q) auf dem Gitter der Aufloesung T = max(T1,T2)
// und wiederholt das Ganze, bis nichts mehr hinzukommt. LocallyFullOverlap berechnet
// denselben Fixpunkt, aber:
//
//  A1  Nur unvergleichbare Tiefenpaare. Gilt T(p) <= T(q) komponentenweise, liegt die Box
//      in supp(phi_q) und alle Punkte der Tiefe T(q) darin gehoeren zu Five(q), das
//      addHangingNodes bereits eingefuegt hat. refill kann dann nichts hinzufuegen.
//      (Abschaltbar ueber skipComparableDepths = false.)
//  B3  Ausgabesensitive Paarsuche. Pro Tiefe sind die aktiven Punkte nach der linken
//      Traegergrenze in einer Richtung sortiert; fuer p werden per Binaersuche nur die q
//      betrachtet, deren Traeger in dieser Richtung ueberlappen kann. Danach exakter
//      Overlap-Test wie in overlap().
//  B1  Jede Box (T, Imin, Imax) wird nur einmal bearbeitet (sortieren + unique).
//  A2  In der Box werden nur die Punkte mit T(r) = T erzeugt (pro Richtung hoechstens 3),
//      statt alle Punkte der Aufloesung T zu durchlaufen und danach zu filtern.
//  B2  Kein while(changed). refill zur Tiefe T liest und schreibt nur Punkte der Tiefe T,
//      und die aktiven Punkte aendern sich nicht. Pro Tiefe T gilt daher: eine Box wird
//      genau dann gefuellt, wenn ihre Zusammenhangskomponente (Boxen verbunden ueber
//      gemeinsame innere Punkte der Tiefe T) einen bereits vorhandenen Punkt der Tiefe T
//      enthaelt. Das wird mit Union-Find in einem Durchlauf berechnet. Die Tiefen sind
//      unabhaengig und werden mit OpenMP parallel bearbeitet; AddPoint laeuft seriell.
//
// Hinweis: Wie addPoints2 setzt die Funktion voraus, dass addHangingNodes(_fast) vorher
// gelaufen ist (siehe completeDirichletGrid_LocallyFullOverlap).

namespace {

using DepthKey = std::array<int, DimensionSparseGrid>;
using PointKey = std::array<indexInteger, DimensionSparseGrid>;
using BoxKey   = std::array<indexInteger, 2 * DimensionSparseGrid>;

struct PointKeyHash {
    size_t operator()(const PointKey& k) const {
        size_t h = 1469598103934665603ULL;
        for (int d = 0; d < DimensionSparseGrid; d++) {
            h ^= (size_t) (unsigned int) k[d];
            h *= 1099511628211ULL;
        }
        return h;
    }
};

struct ActivePoint {
    unsigned long k;
    double smin[DimensionSparseGrid];
    double smax[DimensionSparseGrid];
    indexInteger imin[DimensionSparseGrid];
    indexInteger imax[DimensionSparseGrid];
};

struct DepthBucket {
    DepthKey T;
    std::vector<ActivePoint> points;
    // sorted[j] = Indizes in points, sortiert nach smin[j]
    std::vector<std::vector<int>> sorted;
    std::vector<std::vector<double>> sortedSmin;
};

inline bool lessEq(const DepthKey& a, const DepthKey& b) {
    for (int d = 0; d < DimensionSparseGrid; d++)
        if (a[d] > b[d]) return false;
    return true;
}

// Union-Find mit Pfadhalbierung
struct UnionFind {
    std::vector<int> parent;
    explicit UnionFind(size_t n) : parent(n) { for (size_t i = 0; i < n; i++) parent[i] = (int) i; }
    int find(int x) {
        while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x]; }
        return x;
    }
    void unite(int a, int b) {
        a = find(a); b = find(b);
        if (a != b) { if (a < b) parent[b] = a; else parent[a] = b; }
    }
};

// Alle 1D-Indizes mit exakter Tiefe t im Intervall [imin, imax], in derselben Reihenfolge,
// in der RectangularIteratorExact sie besucht (Schritt nextRight(t), Stopp bei imax).
inline void exactDepthIndices1D(indexInteger imin, indexInteger imax, int t, std::vector<indexInteger>& out) {
    out.clear();
    IndexOneD P(imin);
    const IndexOneD B(imax);
    while (true) {
        if (P.depth() == t) out.push_back(P.getInteger());
        if (P == B) break;
        P = P.nextRight(t);
    }
}

} // namespace


void LocallyFullOverlap(AdaptiveSparseGrid& grid, bool skipComparableDepths) {

    // ---------------------------------------------------------------------------------
    // 1. Aktive Punkte nach Tiefe gruppieren, Traeger einmal auslesen
    // ---------------------------------------------------------------------------------
    std::map<DepthKey, int> depthIndex;
    std::vector<DepthBucket> buckets;

    const unsigned long end = grid.getMaximalOccupiedSecondTable();
    for (unsigned long k = 0; k < end; k++) {
        if (grid.getSecondTable()[k] == 0 || !grid.getActiveTable()[k]) continue;

        IndexDimension I = grid.getIndexOfTable(k);
        Depth T(I);
        DepthKey key;
        for (int d = 0; d < DimensionSparseGrid; d++) key[d] = T.at(d);

        auto it = depthIndex.find(key);
        int b;
        if (it == depthIndex.end()) {
            b = (int) buckets.size();
            depthIndex[key] = b;
            buckets.push_back(DepthBucket());
            buckets.back().T = key;
        } else {
            b = it->second;
        }

        ActivePoint ap;
        ap.k = k;
        IndexDimension Imin = grid.getSupportIMin(k);
        IndexDimension Imax = grid.getSupportIMax(k);
        for (int d = 0; d < DimensionSparseGrid; d++) {
            ap.smin[d] = Imin.coordinate(d);
            ap.smax[d] = Imax.coordinate(d);
            ap.imin[d] = Imin.getIndex(d);
            ap.imax[d] = Imax.getIndex(d);
        }
        buckets[b].points.push_back(ap);
    }

    const int nB = (int) buckets.size();

    for (DepthBucket& bucket : buckets) {
        bucket.sorted.resize(DimensionSparseGrid);
        bucket.sortedSmin.resize(DimensionSparseGrid);
        for (int d = 0; d < DimensionSparseGrid; d++) {
            std::vector<int>& idx = bucket.sorted[d];
            idx.resize(bucket.points.size());
            for (size_t i = 0; i < idx.size(); i++) idx[i] = (int) i;
            std::sort(idx.begin(), idx.end(), [&](int a, int c) {
                return bucket.points[a].smin[d] < bucket.points[c].smin[d];
            });
            bucket.sortedSmin[d].resize(idx.size());
            for (size_t i = 0; i < idx.size(); i++) bucket.sortedSmin[d][i] = bucket.points[idx[i]].smin[d];
        }
    }

    // Maximale Traegerbreite pro Tiefe und Richtung (fuer das Suchfenster der Binaersuche)
    auto supportWidth = [](int t) -> double {
        if (t <= 2) return 1.0;
        return 6.0 / double(1 << t);
    };

    // ---------------------------------------------------------------------------------
    // 2. Relevante Tiefenpaare (A1)
    // ---------------------------------------------------------------------------------
    // Relevante Tiefenpaare, gruppiert nach Zieltiefe T = max(T1, T2)
    struct DepthPair { int b1, b2; };
    std::map<DepthKey, std::vector<DepthPair>> pairsPerDepth;
    for (int b1 = 0; b1 < nB; b1++) {
        for (int b2 = b1 + 1; b2 < nB; b2++) {
            const DepthKey& T1 = buckets[b1].T;
            const DepthKey& T2 = buckets[b2].T;
            int lone = 0;
            for (int d = 0; d < DimensionSparseGrid; d++) if (T1[d] != T2[d]) lone++;
            if (lone < 2) continue;                                   // wie addPoints2
            if (skipComparableDepths && (lessEq(T1, T2) || lessEq(T2, T1))) continue;  // A1
            DepthKey T;
            for (int d = 0; d < DimensionSparseGrid; d++) T[d] = std::max(T1[d], T2[d]);
            pairsPerDepth[T].push_back({b1, b2});
        }
    }

    std::vector<std::pair<DepthKey, const std::vector<DepthPair>*>> work;
    for (auto& kv : pairsPerDepth) work.push_back({kv.first, &kv.second});

    std::vector<std::vector<IndexDimension>> toAdd(work.size());

    // ---------------------------------------------------------------------------------
    // 3. Pro Zieltiefe T (unabhaengig, parallel): Boxen sammeln (B3) und deduplizieren
    //    (B1), Union-Find (B2) mit Punkten exakter Tiefe (A2). Es werden immer nur die
    //    Boxen einer Tiefe gleichzeitig gehalten.
    // ---------------------------------------------------------------------------------
    #pragma omp parallel for schedule(dynamic)
    for (long w = 0; w < (long) work.size(); w++) {
        const DepthKey& T = work[w].first;

        // --- Boxen sammeln ---
        std::vector<BoxKey> boxes;
        size_t dedupThreshold = 1 << 16;
        auto dedup = [&]() {
            std::sort(boxes.begin(), boxes.end());
            boxes.erase(std::unique(boxes.begin(), boxes.end()), boxes.end());
        };

        for (const DepthPair& dp : *work[w].second) {
            // kleineren Bucket als aeussere Schleife, im groesseren binaer suchen
            const DepthBucket* outer = &buckets[dp.b1];
            const DepthBucket* inner = &buckets[dp.b2];
            if (outer->points.size() > inner->points.size()) std::swap(outer, inner);

            // Suchrichtung: dort, wo beide Tiefen am feinsten sind (schmalste Traeger)
            int jStar = 0;
            int bestScore = -1;
            for (int d = 0; d < DimensionSparseGrid; d++) {
                int score = std::min(outer->T[d], inner->T[d]);
                if (score > bestScore) { bestScore = score; jStar = d; }
            }
            const double wInner = supportWidth(inner->T[jStar]);
            const std::vector<int>& idx = inner->sorted[jStar];
            const std::vector<double>& keys = inner->sortedSmin[jStar];

            for (const ActivePoint& p : outer->points) {
                // q kommt nur in Frage, wenn smin_q in [smin_p - wInner, smax_p]
                auto lo = std::lower_bound(keys.begin(), keys.end(), p.smin[jStar] - wInner);
                auto hi = std::upper_bound(keys.begin(), keys.end(), p.smax[jStar]);
                for (auto it = lo; it != hi; ++it) {
                    const ActivePoint& q = inner->points[idx[it - keys.begin()]];

                    // exakter Overlap-Test wie overlap()
                    bool ov = true;
                    for (int d = 0; d < DimensionSparseGrid; d++) {
                        if (q.smax[d] < p.smin[d] || p.smax[d] < q.smin[d]) { ov = false; break; }
                    }
                    if (!ov) continue;

                    BoxKey box;
                    for (int d = 0; d < DimensionSparseGrid; d++) {
                        box[d] = (p.smin[d] > q.smin[d]) ? p.imin[d] : q.imin[d];
                        box[DimensionSparseGrid + d] = (p.smax[d] < q.smax[d]) ? p.imax[d] : q.imax[d];
                    }
                    boxes.push_back(box);
                }
                // Duplikate schon waehrend des Sammelns entfernen, sonst waechst der
                // Speicher mit der Zahl der Paare statt mit der Zahl verschiedener Boxen
                if (boxes.size() > dedupThreshold) {
                    dedup();
                    dedupThreshold = std::max<size_t>(dedupThreshold, 2 * boxes.size());
                }
            }
        }
        dedup();
        boxes.shrink_to_fit();

        // --- Union-Find ueber die Boxen dieser Tiefe ---
        const int nBoxes = (int) boxes.size();
        UnionFind uf(nBoxes);
        std::vector<char> seeded(nBoxes, 0);
        std::unordered_map<PointKey, int, PointKeyHash> firstBox;

        std::vector<indexInteger> lists[DimensionSparseGrid];

        // Ruft f(I, key) fuer jeden Punkt mit T(r) = T in der Box auf
        auto forEachExactPoint = [&](const BoxKey& box, auto&& f) {
            for (int d = 0; d < DimensionSparseGrid; d++) {
                exactDepthIndices1D(box[d], box[DimensionSparseGrid + d], T[d], lists[d]);
                if (lists[d].empty()) return;
            }
            int pos[DimensionSparseGrid] = {0};
            IndexDimension I;
            PointKey key;
            while (true) {
                for (int d = 0; d < DimensionSparseGrid; d++) {
                    key[d] = lists[d][pos[d]];
                    I.replace(d, key[d]);
                }
                f(I, key);
                int d = 0;
                for (; d < DimensionSparseGrid; d++) {
                    if (++pos[d] < (int) lists[d].size()) break;
                    pos[d] = 0;
                }
                if (d == DimensionSparseGrid) break;
            }
        };

        for (int b = 0; b < nBoxes; b++) {
            forEachExactPoint(boxes[b], [&](IndexDimension& I, const PointKey& key) {
                unsigned long kk;
                if (grid.occupied(kk, I)) seeded[b] = 1;
                if (I.isNotAtBoundary()) {
                    auto it = firstBox.find(key);
                    if (it == firstBox.end()) firstBox.emplace(key, b);
                    else uf.unite(b, it->second);
                }
            });
        }

        std::vector<char> rootSeeded(nBoxes, 0);
        for (int b = 0; b < nBoxes; b++) if (seeded[b]) rootSeeded[uf.find(b)] = 1;

        // Jeder innere Punkt hat genau einen Eintrag in firstBox, und alle Boxen, die ihn
        // enthalten, liegen in derselben Komponente.
        std::vector<PointKey> pointKeys;
        for (const auto& kv : firstBox) {
            if (!rootSeeded[uf.find(kv.second)]) continue;
            pointKeys.push_back(kv.first);
        }
        // feste Reihenfolge, damit das Gitter (Tabellenpositionen) reproduzierbar ist
        std::sort(pointKeys.begin(), pointKeys.end());
        std::vector<IndexDimension>& out = toAdd[w];
        for (const PointKey& key : pointKeys) {
            IndexDimension I;
            for (int d = 0; d < DimensionSparseGrid; d++) I.replace(d, key[d]);
            unsigned long kk;
            if (!grid.occupied(kk, I)) out.push_back(I);
        }
    }

    // ---------------------------------------------------------------------------------
    // 4. Seriell einfuegen (AddPoint ist nicht thread-sicher)
    // ---------------------------------------------------------------------------------
    for (auto& v : toAdd)
        for (const IndexDimension& I : v)
            grid.AddPoint(I, false);
}
