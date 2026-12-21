//
// Created by to35jepo on 12/7/22.
//

#ifndef SGRUN_MATRIXVECTORHOMOGENH_H
#define SGRUN_MATRIXVECTORHOMOGENH_H

#include "../extemp/vector.h"
#include "../tests/old_versions/MatrixVectorMultiplicationPrewavelets.h"
#include "../sgrid/multiDepthHashGrid.h"
#include "../BasisTransformations/BasisTransformations.h"
#include "../stencils/PoissonStencil.h"
#include "../iterator/depthIterator.h"
#include "../cells/CellStructure.h"
#include "../applications/norms.h"
#include "../mycomm.h"


#include <omp.h>
#include <thread>
#include <sstream>
#include <sys/time.h>


class MatrixVectorHomogen {
public:

    bool option_symmetry = false;
    bool option_mpi = false;
    MatrixVectorHomogen(AdaptiveSparseGrid& grid, MultiLevelAdaptiveSparseGrid& mgrid) : gM(mgrid), g(grid), z(grid), u(grid),
                                                                                         nodal(mgrid),
                                                                                         u_new(grid),
                                                                                         u_old(grid), P(mgrid), Ax_neu(grid), nodal_test(mgrid), Ax_solution(grid),
                                                                                         depthList(grid), cellData(grid){};
    MatrixVectorHomogen(AdaptiveSparseGrid& grid, MultiLevelAdaptiveSparseGrid& mgrid, bool symmetry) : gM(mgrid), g(grid), z(grid), u(grid),
                                                                                         nodal(mgrid),
                                                                                         u_new(grid),
                                                                                         u_old(grid), P(mgrid), Ax_neu(grid), nodal_test(mgrid), Ax_solution(grid),
                                                                                         depthList(grid), option_symmetry(
                    symmetry),cellData(grid){};

    MatrixVectorHomogen(AdaptiveSparseGrid& grid, MultiLevelAdaptiveSparseGrid& mgrid, bool symmetry, bool mpi_on) : gM(mgrid), g(grid), z(grid), u(grid),
                                                                                                        nodal(mgrid),
                                                                                                        u_new(grid),
                                                                                                        u_old(grid), P(mgrid), Ax_neu(grid), nodal_test(mgrid), Ax_solution(grid),
                                                                                                        depthList(grid), option_symmetry(
                    symmetry),option_mpi(mpi_on),cellData(grid){};

    int stencil_count=0;
    template<class Problem>
    void multiplication(VectorSparseG &prew, VectorSparseG &Ax, Problem &matrixProblem);

    template<class Problem>
    double applyStencilLocal(const IndexDimension &Index, const VectorSparseG &input, Problem &matrixProblem, Depth &T);


    template<class Problem>
    double applyStencilOnCell(CellDimension &Cell, const VectorSparseG &input, const VectorSparseG &output, Problem &matrixProblem, Depth &T);

private:

    MultiLevelVector gM;
    MultiLevelVector nodal;
    MultiLevelVector P;
    VectorSparseG Ax_neu;
    VectorSparseG g;
    VectorSparseG z;
    VectorSparseG u;
    VectorSparseG u_new;
    VectorSparseG u_old;
    MultiLevelVector nodal_test;
    VectorSparseG Ax_solution;

    CellData cellData;
    //ListOfDepthOrderedSubgrids list;
    DepthList depthList;

    template<class StencilClass>
    void caseFunction(VectorSparseG &prew, bool *restrictions, StencilClass &stencil);

    void calcNodal(VectorSparseG &prew, Depth &Tiefe);

    template<class Problem>
    void applyStencilGlobal(const VectorSparseG &input, VectorSparseG &output, Problem &matrixProblem, Depth &T);

    template<class Problem>
    void applyStencilGlobal_symmetry(VectorSparseG &input, VectorSparseG &output, Problem &matrixProblem, Depth &T);

    template<class Problem>
    void applyStencilGlobal_MPI(VectorSparseG &input, VectorSparseG &output, Problem &matrixProblem, Depth &T);


    inline void prolongation1D_inplace(VectorSparseG &vec, int &t, int &d) {



        AdaptiveSparseGrid_Base *grid = vec.getSparseGrid();

        for (auto it = depthList.begin_all(); it != depthList.end_all(); ++it){
            Depth Tlocal = *it;
            if (Tlocal.at(d) == t) {
                SingleDepthHashGrid& depthGrid = grid->getMultiDepthHashGrid()->getGridForDepth(Tlocal);
                const auto& mapping = depthGrid._mapPosToGridPos;
                if(depthGrid.getNumberOfEntries()>0) {
                    for (size_t i = 0; i < mapping.size(); i++) {

                        IndexDimension Index = depthGrid._map.getIndexOfTable(i);

                        unsigned long j = mapping[i];
                        double value = vec.getValue(j);
                        if ((!Index.isAtRightBoundary(d)) && (!Index.isAtLeftBoundary(d)))
                            value = value + 0.5 * (vec.getValue(Index.nextRight(d)) + vec.getValue(Index.nextLeft(d)));

                        vec.setValue(j, value);


                    }
                }
            }

        }
    }


    inline void restriction1D_inverted_inplace( const VectorSparseG &vec, int t, int d) {

        AdaptiveSparseGrid_Base *grid = vec.getSparseGrid();

        double value;
        double valueL;
        double valueR;

        for (auto it = depthList.begin_all(); it != depthList.end_all(); ++it) {
            Depth Tlocal = *it;

            // SingleDepthHashGrid& coarseDepthGrid = grid->getMultiDepthHashGrid()->getGridForDepth(Tlocal);
            if (Tlocal.at(d) == t + 1 && Tlocal > 0) {
                SingleDepthHashGrid &depthGrid = grid->getMultiDepthHashGrid()->getGridForDepth(Tlocal);
                const auto &mapping = depthGrid._mapPosToGridPos;
                if (depthGrid.getNumberOfEntries() > 0) {
                    for (size_t i = 0; i < mapping.size(); i++) {
                        IndexDimension Index = depthGrid._map.getIndexOfTable(i);

                        unsigned long j = mapping[i];
                        value = 0.5 * vec.getValue(j);

                        if (t >= 0) {
                            IndexDimension rightIndex = Index.nextRight(d);
                            if (!rightIndex.isAtRightBoundary(d)) {
                                // vec.getValue(rightIndex,value,singleDepthHashGrid)
                                vec.addToValue(rightIndex, value);
                                // value += vec.getValue(rightIndex);
                            }

                            IndexDimension leftIndex = Index.nextLeft(d);
                            if (!leftIndex.isAtRightBoundary(d)) {
                                // vec.getValue(rightIndex,value,singleDepthHashGrid)
                                vec.addToValue(leftIndex, value);
                                // value += vec.getValue(rightIndex);
                            }
                        }
                    }
                }
            }

        }
    };

    inline void ConvertToPrewavelet2(VectorSparseG &Ax_hier, VectorSparseG &Ax, Depth &T) {
        SingleDepthHashGrid& depthGrid = Ax_hier.getSparseGrid()->getMultiDepthHashGrid()->getGridForDepth(T);
        const auto& mapping = depthGrid._mapPosToGridPos;
        // cout << mapping.size() << ", " << depthGrid.getNumberOfEntries() <<endl;
        for (size_t i = 0; i < mapping.size(); i++)
        {
            if(Ax_hier.getSparseGrid()->getActiveTable()[mapping[i]]) {
                IndexDimension I = depthGrid._map.getIndexOfTable(i);
                double coeff = 0.0;
                IndexDimension J;

                for (MultiDimFiveCompass mc; mc.goon(); ++mc) {
                    double basis_coeff = 1.0;
                    J = I.nextFiveP(&mc, T, &basis_coeff);
                    if (mc.goon())
                        coeff = coeff + Ax_hier.getValue(J) * basis_coeff;
                }

                Ax.setValue(mapping[i], coeff);
            }
        }
    }

};



/////////  INLINE TEMPLATE FUNCTIONS//////////////////////////////////////////////////////////


template<class Problem>
void MatrixVectorHomogen::multiplication(VectorSparseG &prew, VectorSparseG &Ax, Problem &matrixProblem) {


    Ax = 0.0;
    nodal = 0.0;

    AdaptiveSparseGrid_Base *grid = prew.getSparseGrid();
    int world_rank=0;
    double min_count=1e+12;
    double max_count=0;


#ifdef MY_MPI_ON
    // Process *mpi = grid->mpi;
    int k = 0;
    int num_cases = POW(2,DimensionSparseGrid);
    // Get the rank of the process

    MPI_Comm_rank(MPI_COMM_WORLD, &world_rank); // TODO use mpi->getMyRank() instead. But is not correctly implemented
    // Get the number of processes
    int world_size;
    MPI_Comm_size(MPI_COMM_WORLD, &world_size); // TODO could be done better with own defined COMM but maybe not needed

    MPI_Barrier(MPI_COMM_WORLD); // TODO do we need this barrier?

#endif



    grid->WorkOnHangingNodes = true;


    for (auto it = depthList.begin_all(); it != depthList.end_all(); ++it){
        Depth T = *it;
        u = 0.0;
        calcNodal(prew, T);
        nodal.setMultiLevelValues2(u, T);
    }



    grid->WorkOnHangingNodes = false;

    stencil_count=0;
   for (CasesIterator iter2; iter2.goon(); ++iter2) {

        Ax_neu = 0.0;

#ifdef MY_MPI_ON
        //cout << k%world_size << "  " << k << "  " << world_rank << "  " << world_size ;

        int thread_id, nthreads, cxx_procs;
        // TODO we could just jump to next relevant iterator (+=world_size) instead of checking every single one. Maybe better without iterator
        if (world_rank == k % world_size) {
        //if(world_rank % num_cases == k){
            //cout << k << " "<<world_rank << endl;

            int row_rank, row_size;
            //MPI_Comm_rank(case_comm, &row_rank);
            //MPI_Comm_size(case_comm, &row_size);
            //cout << row_rank << "  " << row_size << endl;
            /* #pragma omp parallel private(thread_id, nthreads, cxx_procs)
                {
                    thread_id = omp_get_thread_num();
                    nthreads = omp_get_num_threads();
                    cxx_procs = std::thread::hardware_concurrency();
                    std::stringstream omp_stream;
                    omp_stream << "I'm thread " << thread_id
                    << " out of " << nthreads
                    << " on MPI process nr. " << world_rank
                    << " out of " << world_size
                    << ", while hardware_concurrency reports " << cxx_procs
                    << " processors\n";
                    std::cout << omp_stream.str();
                }*/





#endif
        bool *restrictions = iter2.getcase();




        grid->WorkOnHangingNodes = true;


        Ax_neu = 0.0;
        gM = 0.0;


       stencil_count=0;
       caseFunction(prew, restrictions, matrixProblem);
       if(stencil_count>max_count)max_count=stencil_count;
       if(stencil_count<min_count)min_count=stencil_count;








        grid->WorkOnHangingNodes = false;
        Ax = Ax + Ax_neu;
#ifdef MY_MPI_ON

        }
        k++;
#endif
    }
    cout << min_count << "  " << max_count;






#ifdef MY_MPI_ON

    MPI_Allreduce(MPI_IN_PLACE,Ax.getDatatableVector(),Ax.getSparseGrid()->getMaximalOccupiedSecondTable(),MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);

/*   if (case_comm_base != MPI_COMM_NULL) {

        MPI_Allreduce(MPI_IN_PLACE,Ax.getDatatableVector(),Ax.getSparseGrid()->getMaximalOccupiedSecondTable(),MPI_DOUBLE,MPI_SUM,case_comm_base); // TODO will send the result to all MPI threads. Use MPI_Reduce below instead if only a single target process should have to correct result. Saves < 1sec

   }

    MPI_Bcast(Ax.getDatatableVector(),Ax.getSparseGrid()->getMaximalOccupiedSecondTable(),MPI_DOUBLE,0,MPI_COMM_WORLD);*/
#endif

    // int targetProcess = 0;
    // if (world_rank == targetProcess)
    //     MPI_Reduce(MPI_IN_PLACE,Ax.getDatatableVector(), Ax.getSparseGrid()->getMaximalOccupiedSecondTable(), MPI_DOUBLE, MPI_SUM, targetProcess,       MPI_COMM_WORLD);
    // else
    //     MPI_Reduce(Ax.getDatatableVector(),nullptr, Ax.getSparseGrid()->getMaximalOccupiedSecondTable(), MPI_DOUBLE, MPI_SUM, targetProcess,       MPI_COMM_WORLD);


};


template<class StencilClass>
void MatrixVectorHomogen::caseFunction(VectorSparseG &prew, bool *restrictions, StencilClass &stencil) {





    gM= 0.0;


    depthList.sortDepths(restrictions);


    VectorSparseG test_stencil(*prew.getSparseGrid());

/*    list.sortDepths(restrictions);
    ListOfDepthOrderedSubgrids::iterator iter(list);*/




       AdaptiveSparseGrid_Base *grid = prew.getSparseGrid();
/*
       std::list<Depth>* sortedDepths = list.getSortierteTiefen(); // TODO maybe not deference to prevent useless copy of all elements

       if (sortedDepths->size() == 0) return;
*/


       std::list<Depth>* sortedDepths = depthList.getSortierteTiefen();
       if(depthList.getSortierteTiefen()->size()==0) return;


       P += nodal;


       grid->WorkOnHangingNodes = true;

       string mpi_string;


       for(int d=0; d < DimensionSparseGrid; d++) {
           if(restrictions[d]==0) {
               for (Depth T: *sortedDepths) {
                   int t = T.at(d) + 1;
                   Depth T_fine = T;
                   T_fine.set(t, d);


                   //if (list.isIncluded(T_fine)) {
                   if(depthList.isIncluded(T_fine)){
                       u_new = 0.0;
                       u_new.setMultiLevelValues2(P,T);

                       prolongation1D_inplace(u_new, t, d);

                       P.addMultiLevelValues(u_new, T_fine);

                   }

               }

           }
       }



    for (Depth T: *sortedDepths) {



        grid->WorkOnHangingNodes = true;


        u= 0.0;
        u.setMultiLevelValues2(P,T);

        z = 0.0;


        stencil.initialize(T);




       if(option_mpi) {
           //VectorSparseG z_test(u.getSparseGrid()),d_test(u.getSparseGrid());
           //applyStencilGlobal_symmetry(u, z_test, stencil, T);


#ifdef MY_MPI_ON
           applyStencilGlobal_MPI(u,z,stencil,T);
           //d_test=z-z_test;
           //if(L_infty(d_test)>1e-12) {cout << L_infty(d_test) << endl;
           //    z.PrintDouble(3);
           //z_test.PrintDouble(3);}
#else
           cout << "MPI not enabled!" << endl;
           exit(1);
#endif
       }else {

           if (option_symmetry) applyStencilGlobal_symmetry(u, z, stencil, T);
           else applyStencilGlobal(u, z, stencil, T);
       }













        z.addMultiLevelValues2(gM,T);






           Depth Tcoarse(T);
           for (int d = 0; d < DimensionSparseGrid; d++) {
               if (restrictions[d]) {

                   Tcoarse.set(T.at(d) - 1, d);

               /*    if(list.isIncluded(Tcoarse)) {*/
                       if(depthList.isIncluded(Tcoarse)){

                       restriction1D_inverted_inplace(z,Tcoarse.at(d),d);

                       g = z;
                       z.addMultiLevelValues2(gM,Tcoarse);
                       gM.setMultiLevelValues2(g, Tcoarse);
                   }

               }
           }

           grid->WorkOnHangingNodes=false;
           /*if(list.isIncluded(Tcoarse)) {*/
           if(depthList.isIncluded(Tcoarse)){
               ConvertToPrewavelet2(z, Ax_neu, Tcoarse);
           }

       }




};


template<class Problem>
void MatrixVectorHomogen::applyStencilGlobal(const VectorSparseG &input, VectorSparseG &output, Problem &matrixProblem, Depth &T) {
    AdaptiveSparseGrid_Base *grid = input.getSparseGrid();


    #pragma omp parallel
    {
        auto iter = GetNextSmallerDepthsIteratorInner(T);
        do {
            Depth Tlocal = *iter;

            const SingleDepthHashGrid &depthGrid = grid->getMultiDepthHashGrid()->getGridForDepth(Tlocal);
            const auto &mapping = depthGrid._mapPosToGridPos;
            const auto &map = depthGrid._map;
            size_t end = mapping.size();


            if (depthGrid.getNumberOfEntries() > 0) {

        #pragma omp for schedule(runtime) nowait
                for (size_t i = 0; i < end; i++) {

                    double val;
                    IndexDimension I = map.getIndexOfTable(i);
                    val = applyStencilLocal(I, input, matrixProblem, T);
                    stencil_count++;
                    output.setValue(mapping[i], val);
                }
            }


        } while (iter.next());
    }

};

template<class Problem>
void MatrixVectorHomogen::applyStencilGlobal_symmetry(VectorSparseG &input, VectorSparseG &output, Problem &matrixProblem, Depth &T) {
    AdaptiveSparseGrid_Base *grid = input.getSparseGrid();




//#pragma omp parallel


            Depth Tlocal = T;

            ++Tlocal;


            const SingleDepthHashCellStructure &depthGrid = cellData.getGridForDepth(Tlocal);
            const auto &map = depthGrid._map;
            const auto end = depthGrid.getNumberOfEntries();

#pragma omp for schedule(runtime) nowait
        for (size_t i = 0; i < end; i++) {


                CellDimension cellDimension = map.getIndexOfTable(i);

                matrixProblem.applyStencilOnCell(cellDimension, input, output);



    }





};

template<class Problem>
void MatrixVectorHomogen::applyStencilGlobal_MPI(VectorSparseG &input, VectorSparseG &output, Problem &matrixProblem, Depth &T) {

    Depth Tlocal = T;
    ++Tlocal;
    int case_rank, case_size;
    MPI_Comm_rank(case_comm, &case_rank);
    MPI_Comm_size(case_comm, &case_size);


    const SingleDepthHashCellStructure &depthGrid = cellData.getGridForDepth(Tlocal);
    const auto &map = depthGrid._map;
    const auto end_grid = depthGrid.getNumberOfEntries();


        for (size_t i = 0; i < end_grid; i++) {


                if (i % case_size == case_rank) {

                    CellDimension cellDimension = map.getIndexOfTable(i);

                    matrixProblem.applyStencilOnCell_MPI_OMP(cellDimension, input, output);

                }

        }

#ifdef MY_MPI_ON




    MPI_Allreduce(MPI_IN_PLACE,output.getDatatableVector(),output.getSparseGrid()->getMaximalOccupiedSecondTable(),MPI_DOUBLE,MPI_SUM,case_comm);

#endif




};


template<class Problem>
double MatrixVectorHomogen::applyStencilLocal(const IndexDimension &Index, const VectorSparseG &input, Problem &matrixProblem, Depth &T) {
    double val = 0.0;
    IndexDimension NextIndex;



    for (MultiDimCompass mc; mc.goon(); ++mc) {
        NextIndex = Index.nextThree2(&mc, T.returnTiefen());
        unsigned long k;


        if(mc.goon()&&input.getSparseGrid()->occupied(k,NextIndex)) {
            double value = 0.0;



            value = matrixProblem.returnValue(const_cast<IndexDimension &>(Index), mc);

            stencil_count++;


            val = val + value * input.getValue(k);





        }


    }
    return val;

};







#endif //SGRUN_MATRIXVECTORHOMOGENH_H























/////////////// OTHER PROLONGATIONS AND RESTRICTIONS: MIGHT BE USED LATER

/*    inline void prolongation1D(VectorSparseG &coarse, VectorSparseG &fine, int &t, int &d) {
        AdaptiveSparseGrid_Base *grid = fine.getSparseGrid();
        unsigned long maxocc = grid->getMaximalOccupiedSecondTable();

        ListOfDepthOrderedSubgrids::iterator iter(list);
        iter.gotoBegin();
        do {
            Depth Tlocal = iter.getDepth();
            if (Tlocal.at(d) == t) {
                SubgridFixedDepth::iterator inneriter(*iter.getSubgrid());
                inneriter.gotobegin();
                do {
                    IndexDimension Index = inneriter.getPoint();
                    unsigned long i = inneriter.geti();
                    double value = fine.getValue(i);
                    if ((!Index.isAtRightBoundary(d)) && (!Index.isAtLeftBoundary(d)))
                        value = value + 0.5 * (fine.getValue(Index.nextRight(d)) + fine.getValue(Index.nextLeft(d)));
                    //coarse = value | Index;
                    coarse.setValue(i, value);

                } while (inneriter.next());
            }

        } while (iter.next());

*//*

        for (unsigned long i = 0; i < maxocc; i++) {
            IndexDimension Index = grid->getIndexOfTable(i);

            if (Index.getDepth(d) == t) {
                double value = fine.getValue(i);
*//*
*//*
                    if (Index.isAtLeftBoundary(d))
                        value = fine.getValue(Index);

                    if (Index.isAtRightBoundary(d))
                        value = fine.getValue(Index);
*//**//*


                if ((!Index.isAtRightBoundary(d)) && (!Index.isAtLeftBoundary(d)))
                    value = value + 0.5 *( fine.getValue(Index.nextRight(d))+fine.getValue(Index.nextLeft(d)));
                //coarse.setValue(Index, value);
                coarse = value | Index;


            }


        }
*//*


    }*/


/*    void prolongation1D_inplace_inverted(VectorSparseG &vec,const int &t,const int &d) {
        AdaptiveSparseGrid_Base *grid = vec.getSparseGrid();
        unsigned long maxocc = grid->getMaximalOccupiedSecondTable();


        ListOfDepthOrderedSubgrids::iterator iter(list);
        iter.gotoBegin();
        do {

            Depth Tlocal = iter.getDepth();
            //         Tlocal.Print();
            // cout << "Nodes: " <<endl;

            if (Tlocal.at(d) < t) {
                Depth searchDepth = Tlocal;
                searchDepth.set(t,d);
                //SingleDepthHashGrid& singleDepthHashGrid = grid->getMultiDepthHashGrid()->getGridForDepth(searchDepth);
                // Tlocal.Print();
                SubgridFixedDepth::iterator inneriter(*iter.getSubgrid());
                inneriter.gotobegin();

                // int i = 0;
                do {
                    // i++;
                    IndexDimension Index = inneriter.getPoint();
                    unsigned long i = inneriter.geti();
                    double value = vec.getValue(i) * 0.5;
                    IndexDimension rightIndex = Index.nextRight(d,t);
                    if (!rightIndex.isAtRightBoundary(d)){
                        // vec.getValue(rightIndex,value,singleDepthHashGrid)
                        vec.addToValue(rightIndex,value);
                        // value += vec.getValue(rightIndex);
                    }
                    IndexDimension leftIndex = Index.nextLeft(d,t);
                    if (!leftIndex.isAtLeftBoundary(d)){
                        vec.addToValue(leftIndex,value);
                        // value += vec.getValue(leftIndex);
                    }
                } while (inneriter.next());
                // cout << i << ", " << (1<<Tlocal.LoneNorm()-3)<< endl;
            }

            // cout << "iter" << endl;
        } while (iter.next());
        // cout << "end" << endl;


    }*/

/*    void prolongation1D_inplace_singleHash(VectorSparseG &vec,const int &t,const int &d) {
        AdaptiveSparseGrid_Base *grid = vec.getSparseGrid();
        unsigned long maxocc = grid->getMaximalOccupiedSecondTable();



        ListOfDepthOrderedSubgrids::iterator iter(list);
        iter.gotoBegin();
        do {

            Depth Tlocal = iter.getDepth();
            //         Tlocal.Print();
            // cout << "Nodes: " <<endl;

            if (Tlocal.at(d) == t) {


                vector<SingleDepthHashGrid*> fineDepthGrids = grid->getMultiDepthHashGrid()->getGridsForDepthInDirection(Tlocal,d);
                SubgridFixedDepth::iterator inneriter(*iter.getSubgrid());
                inneriter.gotobegin();
                do {
                    IndexDimension Index = inneriter.getPoint();
                    unsigned long i = inneriter.geti();
                    double value = vec.getValue(i);
                    if ((!Index.isAtRightBoundary(d)) && (!Index.isAtLeftBoundary(d))){
                        auto right = Index.nextRight(d);
                        auto left = Index.nextLeft(d);
                        // auto* gridRight = fineDepthGrids[right.getDepth(d)];
                        // auto* gridLeft = fineDepthGrids[left.getDepth(d)];
                        // auto valRight = vec.getValue(right,gridRight);
                        // auto valLeft = vec.getValue(left,gridLeft);
                        value = value + 0.5 * (vec.getValue(right,fineDepthGrids[right.getDepth(d)]) + vec.getValue(left,fineDepthGrids[left.getDepth(d)]));
                        // value = value + 0.5 * (vec.getValue(Index.nextRight(d)) + vec.getValue(Index.nextLeft(d)));
                        // auto p= vec.getValue(right,fineDepthGrids[right.getDepth(d)]);
                    }
                    //coarse = value | Index;
                    vec.setValue(i, value);
                    // cout << Depth(Index.nextRight(d)).at(d)<<", \t" <<Depth(Index.nextLeft(d)).at(d) << endl;

                    // cout << "Left: " ;
                    //     Depth(Index.nextLeft(d)).Print();
                    // cout << "Right: " ;
                    //     Depth(Index.nextRight(d)).Print();
                } while (inneriter.next());


            }

            // cout << "iter" << endl;
        } while (iter.next());
        // cout << "end" << endl;


    }*/

/*    inline void prolongation(VectorSparseG &coarse, VectorSparseG &fine, Depth &Tcoarse, Depth &Tfine) {
        fine = coarse;
        int tcoarse;
        int tfine;

        for (int d = 0; d < DimensionSparseGrid; d++) {

            tcoarse = Tcoarse.at(d) + 1;
            tfine = Tfine.at(d);
            for (int t = tcoarse; t <= tfine; ++t) {
                prolongation1D(fine, fine, t, d);
            }
        }
    }*/



/*    inline void restriction1D_inverted_inplace( const VectorSparseG &fine,const VectorSparseG &coarse,int t, int d) {


        double value=0.0;

        AdaptiveSparseGrid_Base* grid = fine.getSparseGrid();

        ListOfDepthOrderedSubgrids::iterator iter(list);
        iter.gotoBegin();
        do {
            Depth Tlocal = iter.getDepth();
            // SingleDepthHashGrid& coarseDepthGrid = grid->getMultiDepthHashGrid()->getGridForDepth(Tlocal);
            if(Tlocal.at(d)<=t){

                SubgridFixedDepth::iterator inneriter(*iter.getSubgrid());
                inneriter.gotobegin();
                // Depth fineDepth = Depth(inneriter.getPoint());
                // SingleDepthHashGrid& fineDepthGrid = grid->getMultiDepthHashGrid()->getGridForDepth(Depth(inneriter.getPoint().nextRight(d,t+1)));
                do {

                    unsigned long i = inneriter.geti();
                    IndexDimension I = inneriter.getPoint();
                    double value = fine.getValue(i);
                    unsigned long k;

                    coarse.setValue(i,value);

                } while (inneriter.next());

            }

            if (Tlocal.at(d) == t + 1 && Tlocal>0) {

                SubgridFixedDepth::iterator inneriter(*iter.getSubgrid());
                inneriter.gotobegin();
                // Depth fineDepth = Depth(inneriter.getPoint());
                SingleDepthHashGrid& fineDepthGrid = grid->getMultiDepthHashGrid()->getGridForDepth(Depth(inneriter.getPoint().nextRight(d,t+1)));
                do {

                    IndexDimension Index = inneriter.getPoint();
                    unsigned long i = inneriter.geti();
                    value = 0.5 * fine.getValue(i);

                        if (t >= 0) {

                            IndexDimension rightIndex = Index.nextRight(d);
                            if (!Index.isAtRightBoundary(d)) {
                                // vec.getValue(rightIndex,value,singleDepthHashGrid)
                                coarse.addToValue(rightIndex, value);
                                // value += vec.getValue(rightIndex);
                            }


                            IndexDimension leftIndex = Index.nextLeft(d);
                            if (!Index.isAtLeftBoundary(d)) {
                                // vec.getValue(rightIndex,value,singleDepthHashGrid)
                                coarse.addToValue(leftIndex, value);
                                // value += vec.getValue(rightIndex);
                            }
                        }

                } while (inneriter.next());
            }
        } while (iter.next());

    };*/

/*   inline void restriction1D_inverted2( const VectorSparseG &fine, VectorSparseG &coarse, int t, int d) {

       AdaptiveSparseGrid_Base *grid = fine.getSparseGrid();

       double value;
       double valueL;
       double valueR;

       ListOfDepthOrderedSubgrids::iterator iter(list);
       iter.gotoBegin();
       do {
           Depth Tlocal = iter.getDepth();
           // SingleDepthHashGrid& coarseDepthGrid = grid->getMultiDepthHashGrid()->getGridForDepth(Tlocal);
           if (Tlocal.at(d) == t + 1 && Tlocal > 0) {
               SubgridFixedDepth::iterator inneriter(*iter.getSubgrid());
               inneriter.gotobegin();
               // Depth fineDepth = Depth(inneriter.getPoint());
               // SingleDepthHashGrid& fineDepthGrid = grid->getMultiDepthHashGrid()->getGridForDepth(Depth(inneriter.getPoint().nextRight(d,t+1)));
               do {

                   IndexDimension Index = inneriter.getPoint();
                   unsigned long i = inneriter.geti();
                   value = 0.5 * fine.getValue(i);

                   if (t >= 0) {
                       IndexDimension rightIndex = Index.nextRight(d);
                       if (!rightIndex.isAtRightBoundary(d)){
                           // vec.getValue(rightIndex,value,singleDepthHashGrid)
                           coarse.addToValue(rightIndex,value);
                           // value += vec.getValue(rightIndex);
                       }

                       IndexDimension leftIndex = Index.nextLeft(d);
                       if (!leftIndex.isAtRightBoundary(d)){
                           // vec.getValue(rightIndex,value,singleDepthHashGrid)
                           coarse.addToValue(leftIndex,value);
                           // value += vec.getValue(rightIndex);
                       }
                   }
               } while (inneriter.next());
           }
       } while (iter.next());

   };*/



/*    inline void restriction1D(const VectorSparseG &fine, VectorSparseG &coarse, int t, int d) {

        AdaptiveSparseGrid_Base *grid = fine.getSparseGrid();

        double value;
        double valueL;
        double valueR;

        ListOfDepthOrderedSubgrids::iterator iter(list);
        iter.gotoBegin();
        do {
            Depth Tlocal = iter.getDepth();
            // SingleDepthHashGrid& coarseDepthGrid = grid->getMultiDepthHashGrid()->getGridForDepth(Tlocal);
            if (Tlocal.at(d) <= t && Tlocal > 0) {
                SubgridFixedDepth::iterator inneriter(*iter.getSubgrid());
                inneriter.gotobegin();
                // Depth fineDepth = Depth(inneriter.getPoint());
                SingleDepthHashGrid& fineDepthGrid = grid->getMultiDepthHashGrid()->getGridForDepth(Depth(inneriter.getPoint().nextRight(d,t+1)));
                do {

                    IndexDimension Index = inneriter.getPoint();



                    unsigned long i = inneriter.geti();
                    value = fine.getValue(i);
                    valueL = 0.0;
                    valueR = 0.0;
                    if (t >= 0) {
                        if (!(Index.isAtRightBoundary(d))) valueL = 0.5 * fine.getValue(Index.nextRight(d, t + 1));
                        if (!(Index.isAtLeftBoundary(d))) valueR = 0.5 * fine.getValue(Index.nextLeft(d, t + 1));
                    }


                    value = value + valueL + valueR;
                    //coarse.setValue(Index, value);
                    coarse.setValue(i, value);



                } while (inneriter.next());
            }
        } while (iter.next());

    };*/


/*
void prolongation_inplace(VectorSparseG &vec, const Depth &Tcoarse, const Depth &Tfine) {
    int tcoarse;
    int tfine;



    for (int d = 0; d < DimensionSparseGrid; d++) {

        tcoarse = Tcoarse.at(d) + 1;
        tfine = Tfine.at(d);
        for (int t = tcoarse; t <= tfine; ++t) {
            // if(t = tfine)
            //     prolongation1D_inplace_inverted(vec, t, d);
            // else
            prolongation1D_inplace(vec, t, d);
        }
    }
}*/
