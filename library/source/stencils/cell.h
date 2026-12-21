//
// Created by to35jepo on 3/7/23.
//

#ifndef SGRUN_CELL_H
#define SGRUN_CELL_H

#include "../indices/index.h"
#include "../sgrid/depth.h"
#include "../iterator/RectangularIterator.h"

class Cell {
public:
    Cell(IndexDimension Index, Depth T_, const MultiDimTwoCompass& mc): ICenter(Index) ,T(T_){
        IMin = ICenter;

        for(int d=0; d < DimensionSparseGrid; d++){
            Dir[d]=mc.getRichtung(d);
            if(Dir[d]==Links){
                IMin=IMin.nextLeft(d,T.at(d));
            }
        }

        IMax = IMin;
        for(int d = 0; d < DimensionSparseGrid; d++){
            IMax = IMax.nextRight(d,T.at(d));
        }


    };



    bool CheckSupport(const MultiDimCompass& mc){
        for(int d=0; d < DimensionSparseGrid; d++){
            if(Dir[d]==mc.getRichtung(d)) return true;
        }
        return false;
    }

    bool CheckSupport(IndexDimension Index){
        for (RectangularIterator iter(IMin,IMax, T); iter.goon(); ++iter){
             if(Index == iter.getIndex())
                 return true;

          }
        return false;
    }

    void printIndices(){
        for (RectangularIterator iter(IMin,IMax, T); iter.goon(); ++iter){
            iter.getIndex().PrintCoord();
        }
    }

    Richtung getDir(int d){
        return Dir[d];
    }

private:
    IndexDimension ICenter;
    IndexDimension IMin;
    IndexDimension IMax;
    Depth T;
    Richtung Dir[DimensionSparseGrid];


};


#endif //SGRUN_CELL_H
