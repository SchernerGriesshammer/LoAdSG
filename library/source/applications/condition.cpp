//
// Created by to35jepo on 9/19/23.
//

#include "condition.h"
#include "../extemp/vector.h"
#include "../MatrixVectorMultiplication/MatrixVectorHomogen.h"
#include "../stencils/Stencil.h"
#include "cg_method.h"
#include "norms.h"


double potenzmethode(int k,AdaptiveSparseGrid& grid, MultiLevelAdaptiveSparseGrid& mgrid, bool conditioned){

    VectorSparseG h(grid),xneu(grid),z(grid), xold(grid);


    MatrixVectorHomogen matrix(grid,mgrid);
    double rho;
    double rho_Z;
    double rho_N;
    //ADD<Poisson, VariableCoefficientMass> stencil(&grid);
    Poisson stencil(grid);
    Preconditioning<Poisson> P(z,stencil);
    IndexDimension centerPoint;
    xold.setValue(centerPoint,1.0);
    double rho_old=0.0;
    for(int i = 0;  i<k; i++) {




        h = xold;


        if(conditioned)P.apply_NEU(&h);
        matrix.multiplication(h,xneu,stencil);
        if(conditioned)P.apply_NEU(&xneu);




        rho_Z = product(xold, xneu);
        rho_N= product(xold,xold);
        rho =rho_Z;

        if(abs(rho-rho_old)<1e-4)break;
        rho_old=rho;

        double sum = 0.0;
        for (unsigned long j = 0; j < grid.getMaximalOccupiedSecondTable(); j++) {
            sum += xneu.getValue(j)*xneu.getValue(j);
        }
        sum = 1.0 /sqrt(sum);
        xold = sum * xneu;

    }

    return rho;
}

double potenzmethode_min(int k,AdaptiveSparseGrid& grid, MultiLevelAdaptiveSparseGrid& mgrid,bool conditioned, double lambda){

    VectorSparseG h(grid),xneu(grid),z(grid), xold(grid),l(grid);


    MatrixVectorHomogen matrix(grid,mgrid);
    double rho;
    double rho_Z;
    double rho_N;
    //ADD<Poisson, VariableCoefficientMass> stencil(&grid);
    Poisson stencil(grid);
    Preconditioning<Poisson> P(z,stencil);
    IndexDimension centerPoint;
    xold.setValue(centerPoint,1.0);

    double rho_old=0.0;
    for(int i = 0;  i<k; i++) {




        h = xold;
        l=xold;

        if(conditioned)P.apply_NEU(&h);
        matrix.multiplication(h,xneu,stencil);
        if(conditioned)P.apply_NEU(&xneu);
        l = lambda*l;
        xneu = l - xneu;




        rho_Z = product(xold, xneu);
        rho_N= product(xold,xold);
        rho =rho_Z;
        if(abs(rho_old-rho)<1e-5)break;
        rho_old=rho;
        double sum = 0.0;
        for (unsigned long j = 0; j < grid.getMaximalOccupiedSecondTable(); j++) {
            sum += xneu.getValue(j)*xneu.getValue(j);
        }
        sum = 1.0 /sqrt(sum);
        xold = sum * xneu;

    }

    rho = -rho+lambda;

    return rho;
}
double condition(int k, AdaptiveSparseGrid& grid, MultiLevelAdaptiveSparseGrid&mgrid, bool conditioned){
    double lmax = potenzmethode(k,grid,mgrid,conditioned);
    double lmin= potenzmethode_min(k,grid,mgrid,conditioned,lmax);
    cout << lmax << " " << lmin << endl;
    return lmax/lmin;
}

double potenzmethode_invers(int k, AdaptiveSparseGrid& grid, MultiLevelAdaptiveSparseGrid& mgrid){
    VectorSparseG a(grid),x(grid),uExact(grid),z(grid),Ax(grid), q(grid),xold(grid),xneu(grid),diff(grid),h(grid);
    MatrixVectorHomogen matrix(grid,mgrid);

    double rho;
    double rho_Z;
    double rho_N;
    IndexDimension centerPoint;
    xold.setValue(centerPoint,1.0);
    //ADD<Poisson, VariableCoefficientMass> stencil(&grid);
    Poisson stencil(grid);
    Preconditioning<Poisson> P(z,stencil);
    int iterations = 100;
    int i;
    for(i = 0;  i<k; i++) {
        double sum = 0.0;
        for (unsigned long j = 0; j < grid.getMaximalOccupiedSecondTable(); j++) {
            sum += xold.getValue(j)*xold.getValue(j);
        }
        sum = 1.0 /sqrt(sum);
        q = sum * xold;



        iterations = 150;
        xneu = 0.0;
        h = q;

        double time;
        CG::solveHomogen<Poisson>(1e-15, xneu, h, &iterations, uExact, matrix, stencil, &time);


        diff=xold-xneu;
        sum = 0.0;
        for (unsigned long j = 0; j < grid.getMaximalOccupiedSecondTable(); j++) {
            sum += diff.getValue(j)*diff.getValue(j);
        }
        sum = 1.0 /sqrt(sum);
        if(L_infty(diff)<1e-2)break;




        rho_Z = product(xneu, q);
        rho_N= product(xneu,xneu);
        rho =1/rho_Z;

        xold = xneu;




    }

    return rho;

}
