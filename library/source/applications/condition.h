//
// Created by to35jepo on 9/19/23.
//

#ifndef RUN_CONDITION_H
#define RUN_CONDITION_H


#include "../sgrid/sparseGrid.h"
#include "../sgrid/multilevelSparseGrid.h"

double potenzmethode(int k, AdaptiveSparseGrid& grid, MultiLevelAdaptiveSparseGrid& mgrid, bool conditioned);
double potenzmethode_min(int k,AdaptiveSparseGrid& grid, MultiLevelAdaptiveSparseGrid& mgrid,bool conditioned, double lambda);


double condition(int k, AdaptiveSparseGrid& grid, MultiLevelAdaptiveSparseGrid&mgrid, bool conditioned);

#endif //RUN_CONDITION_H
