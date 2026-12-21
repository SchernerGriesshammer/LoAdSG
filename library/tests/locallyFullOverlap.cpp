// Vergleicht completeDirichletGrid_LocallyFullOverlap mit der bisherigen Pipeline
// (completeDirichletGrid_omp_v2, d.h. addPoints2_omp_v2, identisch zu addPoints2) auf
// mehreren Startgittern: gleiche aktive und haengende Punkte + Laufzeit.
//
// Build z.B.: cmake -DMAIN_FILE=tests/locallyFullOverlap.cpp -DOPENMP_ON=ON .. && make

#include <chrono>
#include <random>
#include <omp.h>

#include "../source/sparseEXPDE.h"

static bool gridsAreSimilar(AdaptiveSparseGrid &A, AdaptiveSparseGrid &B) {
    if (A.getDOFS() != B.getDOFS() || A.getHangingNodes() != B.getHangingNodes()) return false;
    for (unsigned long k = 0; k < A.getMaximalOccupiedSecondTable(); ++k) {
        if (A.getSecondTable()[k] == 0) continue;
        IndexDimension I = A.getIndexOfTable(k);
        unsigned long j;
        if (!B.occupied(j, I)) return false;
        if (A.getActiveTable()[k] != B.getActiveTable()[j]) return false;
    }
    for (unsigned long k = 0; k < B.getMaximalOccupiedSecondTable(); ++k) {
        if (B.getSecondTable()[k] == 0) continue;
        unsigned long j;
        if (!A.occupied(j, B.getIndexOfTable(k))) return false;
    }
    return true;
}

static std::vector<IndexDimension> seedsCorner(int sons) {
    IndexDimension c;
    IndexDimension l = c, r = c;
    for (int d = 0; d < DimensionSparseGrid; ++d)
        for (int s = 0; s < sons; s++) { l = l.leftSon(d); r = r.rightSon(d); }
    return {l, r};
}

// zufaellige Punkte: zufaellige Folge von Soehnen in zufaelligen Richtungen
static std::vector<IndexDimension> seedsRandom(int n, int maxSteps, unsigned seed) {
    std::mt19937 gen(seed);
    std::vector<IndexDimension> out;
    for (int i = 0; i < n; i++) {
        IndexDimension I;
        int steps = 1 + gen() % maxSteps;
        for (int s = 0; s < steps; s++) {
            int d = gen() % DimensionSparseGrid;
            I = (gen() % 2) ? I.leftSon(d) : I.rightSon(d);
        }
        out.push_back(I);
    }
    return out;
}

static double ms(std::chrono::high_resolution_clock::time_point a, std::chrono::high_resolution_clock::time_point b) {
    return std::chrono::duration<double, std::milli>(b - a).count();
}

static bool runCase(const std::string &name, const std::vector<IndexDimension> &seeds, int regularLevel) {
    using clk = std::chrono::high_resolution_clock;
    AdaptiveSparseGrid g1, g2;
    IndexDimension center;
    if (regularLevel >= 0) { g1.AddRecursiveSonsOfPoint(center, regularLevel); g2.AddRecursiveSonsOfPoint(center, regularLevel); }
    for (const auto &I : seeds) { g1.AddPoint(I); g2.AddPoint(I); }

    auto t0 = clk::now();
    g1.completeDirichletGrid_omp_v2();
    auto t1 = clk::now();
    g2.completeDirichletGrid_LocallyFullOverlap();
    auto t2 = clk::now();

    bool ok = gridsAreSimilar(g1, g2);
    cout << name << ": active " << g1.getDOFS() << ", hanging " << g1.getHangingNodes()
         << " | omp_v2 " << ms(t0, t1) << " ms, LocallyFullOverlap " << ms(t1, t2) << " ms"
         << " | " << (ok ? "IDENTISCH" : "UNTERSCHIEDLICH") << endl;
    return ok;
}

int main() {
    cout << "DimensionSparseGrid = " << DimensionSparseGrid << ", OMP threads = " << omp_get_max_threads() << endl;
    bool all = true;
    for (int s = 1; s <= 4; s++) all &= runCase("corner sons=" + std::to_string(s), seedsCorner(s), -1);
    for (unsigned r = 1; r <= 6; r++) all &= runCase("random seed=" + std::to_string(r), seedsRandom(6, 4 * DimensionSparseGrid, r), -1);
    for (unsigned r = 1; r <= 3; r++) all &= runCase("regular L2 + random seed=" + std::to_string(r), seedsRandom(4, 3 * DimensionSparseGrid, 100 + r), 2);
    cout << (all ? "ALLE FAELLE IDENTISCH" : "ES GIBT UNTERSCHIEDE") << endl;
    return all ? 0 : 1;
}
