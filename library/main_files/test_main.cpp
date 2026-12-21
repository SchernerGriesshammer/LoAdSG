//
// Created by to35jepo on 11/16/22.
//

#include "source/sparseEXPDE.h"
#include "source/iterator/depthIterator.h"
//#define testNOW
//#define goolePerf
#include <string>

double laplace_f(double x, double y, double a, double b) {
    double n = 5.0;
    double m = 1.0;
    double term1 = -M_PI * M_PI * (m * m + n * n) * sin(M_PI * m * y) * sin(M_PI * n * x);

    return term1;
}


double f(double x, double y, double a, double b) {
    double n=5.0;
    double m=1.0;
    return  sin(n*M_PI*x)*sin(m*M_PI*y);
}


double laplace_f3D(double x, double y,double z, double a, double b) {
    double n = 1.0;
    double m = 1.0;
    double term1 = -M_PI * M_PI * (3.0) * sin(M_PI * m * y) * sin(M_PI * n * x)*sin(M_PI*z);

    return term1;
}


double f3D(double x, double y,double z, double a, double b) {
    double n=1.0;
    double m=1.0;
    return  sin(n*M_PI*x)*sin(m*M_PI*y)*sin(m*M_PI*z);
}


double laplace_f4(double x, double y, double a, double b) {


    double result = pow(M_PI, 2) * sin(M_PI * y) * (2 * cos(M_PI * x) * cosh(M_PI * x) - sin(M_PI * x) * sinh(M_PI * x));
    return result;
}


double f4(double x, double y, double a, double b) {
    return  sin(M_PI*x)*sinh(M_PI*x)*sin(M_PI*y);
}


double laplace_f5(double x, double y, double a, double b) {
    double result = 2 * M_PI * M_PI * (sin(M_PI * x) * sinh(M_PI * x) * cos(M_PI * y) * cosh(M_PI * y) +
                                       cos(M_PI * x) * cosh(M_PI * x) * sin(M_PI * y) * sinh(M_PI * y));
    return result;
}


double f5(double x, double y, double a, double b) {
    return  sin(M_PI*x)*sinh(M_PI*x)*sin(M_PI*y)*sinh(M_PI*y);
}




double f2(double x, double y, double a, double b) {
    double result = exp(-a * a / (a * a - x * x - y * y));
    return result;
}


double laplace_f2(double x, double y, double a, double b) {
    double denominator = pow(-a * a + x * x + y * y, 4);
    double numerator = 4 * a * a * exp(-a * a / (a * a - x * x - y * y)) *
                       (-a * a * a * a + a * a * (x * x + y * y) + (x * x + y * y) * (x * x + y * y));

    double delta = numerator / denominator;
    return delta;
}

double f3(double x, double y, double a, double b) {
    int k = 1;
    double term1 = pow(x - b, 2 * k);
    double term2 = pow(y - b, 2 * k);
    double denominator = a * a - term1 - term2;

    double result = exp(-a * a / denominator);

    return result;
}

double laplace_f3(double x, double y, double a, double b) {
    int k=1;
    double term1 = pow(x - b, 2 * (k - 1));
    double term2 = pow(y - b, 2 * (k - 1));
    double term3 = pow(x - b, 4 * k - 2);
    double term4 = pow(y - b, 4 * k - 2);
    double denominator = a * a - pow(x - b, 2 * k) - pow(y - b, 2 * k);

    double result = (2 * a * a * k * exp(-a * a / denominator) *
                     (-(2 * k - 1) * term1 * pow(a * a - pow(x - b, 2 * k) - pow(y - b, 2 * k), 2) -
                      4 * k * term3 * (a * a - pow(x - b, 2 * k) - pow(y - b, 2 * k)) -
                      (2 * k - 1) * term2 * pow(a * a - pow(x - b, 2 * k) - pow(y - b, 2 * k), 2) -
                      4 * k * term4 * (a * a - pow(x - b, 2 * k) - pow(y - b, 2 * k)) +
                      2 * a * a * k * term3 + 2 * a * a * k * term4)) /
                    pow(a * a - pow(x - b, 2 * k) - pow(y - b, 2 * k), 4);

    return result;
}


void mpi_cout(string s){
    int rank = 0;
#ifdef MY_MPI_ON
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        if(rank ==0){
        cout << s << endl;
    }
#else
        cout << s << endl;
#endif


}






int main(int argc, char **argv) {
    int rank = 0;
#ifdef MY_MPI_ON
    MPI_Init(&argc,&argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif

    mpi_cout("test im Inneren" );



    AdaptiveSparseGrid isgrid;



    int level_start=1;



    IndexDimension centerPoint;
    isgrid.AddRecursiveSonsOfPoint(centerPoint,level_start);
    cout << isgrid.getDOFS() << endl;




    AdaptiveSparseGrid newgrid;







    double val=0.0;



    double b= 0.5;
    double a= 0.15;
    double c= 1.0-b;






    string st = "Level \t Max |T| \t  Max Depth x \t Max Depth y \tdofs \t hangingnodes \t cg iterations \t L_infty(usolution-uexact) \t L_infty_old/L_infty \t L_2(usolution-uexact) \t L_2_old/L_2 ";
    mpi_cout(st);



    double Linfty_old = 1.0;
    double L2_old = 1.0;
    double eps1 = 0.01;
    double eps = 1e-10;








    for (int level = level_start+1; level <20; level++) {



        st =std::to_string(level);

        DepthList depthList(isgrid);


        st += "\t"+std::to_string(depthList.getMaxLOne());
        st += "\t" + std::to_string( depthList.getMaxDepth().at(0));
        st +="\t"+ std::to_string( depthList.getMaxDepth().at(1));




        MultiLevelAdaptiveSparseGrid mgrid;

        mgrid.createbysparsegrid(&isgrid);
        MultiLevelVector gM(mgrid);
        MultiLevelVector nodal(mgrid),P(mgrid);
        //checkgrid_dirichlet(isgrid,mgrid);


        VectorSparseG z(isgrid);



        VectorSparseG iuExact(isgrid);
        VectorSparseG iw(isgrid);
        VectorSparseG iif(isgrid);
        VectorSparseG iuB(isgrid);
        VectorSparseG iuSolution(isgrid);
        VectorSparseG ic(isgrid);

        VectorSparseG iprew(isgrid);
        VectorSparseG iprew_old(isgrid);
        VectorSparseG iprew_new(isgrid);
        VectorSparseG ir(isgrid), ig(isgrid), id(isgrid);
        VectorSparseG iw_new(isgrid);
        VectorSparseG imatrixg(isgrid), imatrixAxneu(isgrid), imatrixz(isgrid), imatrixu(isgrid), imatrixuneu(isgrid), imatrixualt(isgrid);

        int dofs = 0;
        int hangingnodes=0;
        int L = 0;
        int R = 0;
        for(int i = 0; i < isgrid.getMaximalOccupiedSecondTable();i++) {
            IndexDimension I = isgrid.getIndexOfTable(i);
            if (Depth(I) > 0){
                if(isgrid.getActiveTable()[i])
                    dofs++;
                else
                    hangingnodes++;

            }
            if(I.coordinate(0)==0.75) L++;
            if(I.coordinate(1)==0.75) R++;
        }

        st+= "\t"+  to_string(dofs);
        st+= "\t"+  to_string(hangingnodes);



        SinFunctor sin;
        Functor<SinFunctor> Sin(sin);








        iif = 0.0;
        iuExact = 0.0;

    double val = 0.0;
    double val_u=0.0;
    iuExact=0.0;
    iif=0.0;

        for(unsigned long i = 0; i < isgrid.getMaximalOccupiedSecondTable(); i++){
            if(isgrid.getActiveTable()[i]) {
                IndexDimension I = isgrid.getIndexOfTable(i);
                double x = I.coordinate(0);
                double y = I.coordinate(1);
                val = laplace_f(x, y, a, b);
                val_u = f(x, y,a,b);
                 /*  if ((x-b)*(x-b)+(y-b)*(y-b)< a*a) {
                       val = laplace_f2(x-b, y-b, a, b);

                        val_u = f2(x-b, y-b,a,b);


                    }
                     else if ((x-c)*(x-c)+(y-c)*(y-c)< a*a) {

                        val = laplace_f2(x-c, y-c, a, c);
                        val_u = f2(x-c, y-c, a, c);


                    }
                    else{
                        val = 0.0;
                        val_u=0.0;
                    }*/
                iif.setValue(i,val);
                iuExact.setValue(i,val_u);




            }

        }

        string name;
        name = "../results/plotdata/grid"+ to_string(level)+ ".gnu";
        isgrid.Print_gnu(name);




        name = "../results/plotdata/rhs"+ to_string(level)+ ".gnu";
        iif.Print_gnu(name);




        MatrixVectorHomogen matrix(isgrid,mgrid);

        HelmHoltz massStencil(iprew.getSparseGrid());
        Poisson stencil(iprew.getSparseGrid());

        VariableCoefficientMass stencil2(iprew.getSparseGrid());

        iprew=0.0;
        calcPrewByNodal(iprew,iif);
        iif = 0.0;

        matrix.multiplication<HelmHoltz>(iprew, iif, massStencil);

      /*  iprew=0.0;
        calcPrewByNodal(iprew,iuExact);


        ic = 0.0;
        matrix.multiplication<VariableCoefficientMass>(iprew,ic,stencil2);*/

        iif = - 1.0 * iif + ic;

        iprew=0.0;







        VectorSparseG testuB(isgrid);
        VectorSparseG diff(isgrid);




#ifdef goolePerf
        isgrid.AddRecursiveSonsOfPoint(centerPoint,9);
        isgrid.completeDirichletGrid();
        cout << "dofs " << isgrid.getDOFS() << endl;

        iprew=1.0;
        matrix.multiplication(iprew,iuB,poissonStencil);
        exit(1);

#endif

#ifdef testNOW
        checkgrid_dirichlet(isgrid,mgrid);
        centerPoint=centerPoint.leftSon(0).leftSon(1);
        isgrid.AddPoint(centerPoint);
        isgrid.completeDirichletGrid();


#else





/*
        double time = 0.0;
        double tstart = clock();
        matrix.multiplication<MassStencil>(iprew, iif, massStencilH);
        time = clock() - tstart;
        time = time / CLOCKS_PER_SEC;





        mpi_cout("time matrix vector " + to_string(time));
        */



        bool test = true;



        int iterations;

/*
        ADD<Poisson,VariableCoefficientMass> stencil3(iprew.getSparseGrid());
        iprew = 0.0;
        test = CG::solveHomogen<ADD<Poisson,VariableCoefficientMass>>(eps, iprew, iif, &iterations, iuExact, matrix,stencil3);
*/


        Poisson stencil3(iprew.getSparseGrid());
        iprew = 0.0;
        test = CG::solveHomogen<Poisson>(eps, iprew, iif, &iterations, iuExact, matrix,stencil3);


        iprew_old = iprew;


        name = "../results/plotdata/prew"+ to_string(level)+ ".gnu";
        iprew.Print_gnu(name);



        st+= "\t "+ to_string(iterations);

        if (!test) {
            cout << "error in cg, check grid" << endl;
            checkgrid(isgrid, mgrid);
            break;
        }


        iw = 0.0;
        calcNodalByPrew(iprew, iw);
        iuSolution=iw;



        string name2 = "../results/plotdata/hier" + to_string(level)+".gnu";
        iuSolution.Print_gnu(name2);



        iuSolution = iw;

        id = 0.0;
        id = iuExact - iuSolution;

        st+= "\t"+  to_string(L_infty(id));
        st+= "\t"+  to_string(Linfty_old/ L_infty(id));
        Linfty_old = L_infty(id);
        st+= "\t"+  to_string(L_2(id));
        st+= "\t"+  to_string(L2_old/ L_2(id));


        L2_old = L_2(id);
        name2 = "../results/plotdata/solution" + to_string(level)+".gnu";

        iuSolution.Print_gnu(name2);

        name2 = "../results/plotdata/error" + to_string(level)+".gnu";
        id.Print_gnu(name2);
        name2 = "../results/plotdata/exact" + to_string(level)+".gnu";
        iuExact.Print_gnu(name2);

        bool changed = false;

        bool all = false;



        //newgrid.clear();
 /*       changed = AdaptiveRefinement(isgrid, iuSolution, eps1);
        //isgrid.clear();
        //isgrid.copy(newgrid);



        if(!changed && level > 15 ){
            cout << "no more points added " << endl;
            #ifdef MY_MPI_ON
            MPI_Finalize();
            #endif
            return 1;
        }else if(!changed && level <=15){

            for(int j=0; j<3; j++) {
                eps1=0.01*eps1;
                changed = AdaptiveRefinement(isgrid, iuSolution, eps1);
                if (changed) break;
            }
            if(!changed)
                isgrid.AddRecursiveSonsOfPoint(centerPoint,level);

        }

        st+= "\t"+  to_string(eps1);
        isgrid.completeDirichletGrid();*/

       isgrid.AddRecursiveSonsOfPoint(centerPoint,level);

        mpi_cout(st);




#endif
    }
#ifdef MY_MPI_ON
    MPI_Finalize();
#endif
    return 0;

    //CG::printError();

}