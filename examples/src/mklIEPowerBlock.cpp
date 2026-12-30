//BCSR matrix power A^p x with MKL's inspector-executor SpMV; the block version of mklIEPower, to compare with mtxPowerBlock.
//Input must be node-ordered: node i = point rows b*i .. b*i+b-1. Flow: read point CRS -> convertToBlockNodes(b)
//-> optional RCM (-R) on the node graph -> MKL.
//GFlop/s count 2 flops per stored point entry (explicit zeros of the blocks not counted), as in mtxPowerBlock.
//Validation (-v) compares A^p x against point CRS SpMV in the original numbering (error relative to |A|^p|x|, limit 1e-10).
//Several powers in one run: -i 1,2,4 reads the matrix once.
//Environment: MTXPOWER_BLOCK_SIZE (default 3), MTXPOWER_ITERS (as mtxPower).
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <algorithm>
#include <string>
#include <omp.h>

#ifdef LIKWID_PERFMON
#include <likwid.h>
#endif
#include "parse.h"
#include "sparsemat.h"
#include "densemat.h"
#include "kernels.h"
#include "timer.h"

//x[1..power] = A^1 x[0] .. A^power x[0]
void mklPowerBlock(sparse_matrix_t* A_mkl, int power, densemat* x)
{
    for(int pow=0; pow<power; ++pow)
    {
        densemat* x_pow = x->view(pow,pow);
        mkl_ie_spmv(A_mkl, x_pow);
        delete x_pow;
    }
}

//everything that depends on the power; the matrix is not changed. pmat: point copy for the validation, or NULL
void runPower(sparsemat* mat, sparse_matrix_t* A_mkl, sparsemat* pmat, int power, parser& param)
{
    const int b = mat->block_size;
    const int NROWS = b*mat->nrows;   //point rows
    printf("power = %d\n", power);
    //with several powers (-i 1,2,4): one LIKWID region per power
    std::string region = "MKL_power";
    if(param.iter_vec.size() > 1)
    {
        region += "_p" + std::to_string(power);
    }

    densemat* xMKL = new densemat(NROWS, power+1);
    densemat* xMKL_0 = xMKL->view(0,0);
    const double initVal = 1/(double)NROWS;
    xMKL_0->setVal(initVal);

    //determine iterations (as mtxPower)
    INIT_TIMER(matPower_init);
    START_TIMER(matPower_init);
    for(int iter=0; iter<10; ++iter)
    {
        mklPowerBlock(A_mkl, power, xMKL);
    }
    STOP_TIMER(matPower_init);
    double initTime = GET_TIMER(matPower_init);
    int iterations = std::max(1, (int) (1.2*10/initTime));
    const char* fixedIters = getenv("MTXPOWER_ITERS");
    if(fixedIters && atoi(fixedIters) > 0)
    {
        iterations = atoi(fixedIters);
    }
    printf("Num iterations =  %d\n", iterations);

    INIT_TIMER(spmv);
#ifdef LIKWID_PERFMON
#pragma omp parallel
    {
        LIKWID_MARKER_START(region.c_str());
    }
#endif
    START_TIMER(spmv);
    for(int iter=0; iter<iterations; ++iter)
    {
        mklPowerBlock(A_mkl, power, xMKL);
    }
    STOP_TIMER(spmv);
#ifdef LIKWID_PERFMON
#pragma omp parallel
    {
        LIKWID_MARKER_STOP(region.c_str());
    }
#endif
    double spmvPowerTime = GET_TIMER(spmv);
    double flops = 2.0*iterations*power*(double)mat->pointNnz*1e-9;
    printf("SpMV perf. = %f GFlop/s, time = %f s\n", flops/spmvPowerTime, spmvPowerTime);

    if(pmat)
    {
        //reference: point CRS, original numbering
        densemat* xRef = new densemat(NROWS, power+1);
        xRef->view(0,0)->setVal(initVal);
        for(int pow=0; pow<power; ++pow)
        {
            plain_spmv(pmat, xRef->view(pow,pow));
        }

        //mapped back to the original numbering: with RCM, new node i holds old node finalPerm[i]
        densemat* xMapped = new densemat(NROWS, power+1);
#pragma omp parallel for schedule(static)
        for(int i=0; i<mat->nrows; ++i)
        {
            int old = mat->finalPerm ? mat->finalPerm[i] : i;
            for(int pow=0; pow<=power; ++pow)
            {
                for(int k=0; k<b; ++k)
                {
                    xMapped->val[(size_t)pow*NROWS + (size_t)b*old + k] = xMKL->val[(size_t)pow*NROWS + (size_t)b*i + k];
                }
            }
        }

        //error of every entry, relative to the size of the summed terms, |A|^p |x|:
        //many results are almost 0 (the terms cancel), so relative to the result only rounding would be found
        densemat* xAbs = new densemat(NROWS, power+1);
        xAbs->view(0,0)->setVal(initVal);
        double maxErr = 0;
        for(int pow=1; pow<=power; ++pow)
        {
            double* prev = &(xAbs->val[(size_t)(pow-1)*NROWS]);
#pragma omp parallel for schedule(static) reduction(max:maxErr)
            for(int row=0; row<NROWS; ++row)
            {
                size_t i = (size_t)pow*NROWS + row;
                double sum = 0;
                for(int idx=pmat->rowPtr[row]; idx<pmat->rowPtr[row+1]; ++idx)
                {
                    sum += fabs(pmat->val[idx])*prev[pmat->col[idx]];
                }
                xAbs->val[i] = sum;
                double dev = fabs(xRef->val[i] - xMapped->val[i]);
                if(dev > 0)
                {
                    maxErr = std::max(maxErr, dev/sum);
                }
            }
        }
        printf("Max. error relative to |A|^p|x| = %e\n", maxErr);
        bool flag = (maxErr < 1e-10);
        if(!flag)
        {
            printf("Power calculation failed\n");
        }
        else
        {
            printf("Power calculation success\n");
        }
        delete xRef;
        delete xMapped;
        delete xAbs;
    }

    delete xMKL_0;
    delete xMKL;
}

int main(const int argc, char * argv[])
{
#ifdef LIKWID_PERFMON
    LIKWID_MARKER_INIT;
#endif
    parser param;
    if(!param.parse_arg(argc, argv))
    {
        printf("Error in reading parameters\n");
    }
    int b = 3;
    const char* bsEnv = getenv("MTXPOWER_BLOCK_SIZE");
    if(bsEnv && atoi(bsEnv) > 0)
    {
        b = atoi(bsEnv);
    }
    printf("block size = %d\n", b);

    sparsemat* mat = new sparsemat;
    printf("Reading matrix file\n");
    if(!mat->readFile(param.mat_file))
    {
        printf("Error in reading sparse matrix file\n");
        return 1;
    }

    //point copy in the original numbering, for the validation only
    sparsemat* pmat = NULL;
    if(param.validate)
    {
        pmat = new sparsemat;
        pmat->basicDeepCopy(mat);
    }

    INIT_TIMER(pre_process);
    START_TIMER(pre_process);
    if(!mat->convertToBlockNodes(b))
    {
        printf("Error in BCSR conversion\n");
        return 1;
    }
    if(param.RCM_flag)
    {
        mat->doRCMPermute();   //on the node graph (block pattern)
    }
    //1000: expected number of SpMVs, only a hint for MKL
    sparse_matrix_t* A_mkl = mkl_ie_setup(mat, 1000);
    STOP_TIMER(pre_process);
    printf("Total pre-processing time = %f s\n", GET_TIMER(pre_process));

    const int NROWS = b*mat->nrows;
    INFO_PRINT("Matrix statistics");
    INFO_PRINT("Nrows = %d, NNZ = %lld, NNZR = %f (point); node rows = %d, blocks = %d\n",
               NROWS, mat->pointNnz, mat->pointNnz/((double)NROWS), mat->nrows, mat->nnz);

    //the matrix is read once, then all powers are run (-i 1,2,4)
    for(int power : param.iter_vec)
    {
        runPower(mat, A_mkl, pmat, power, param);
    }

    mkl_ie_free(A_mkl);
    delete pmat;
    delete mat;
#ifdef LIKWID_PERFMON
    LIKWID_MARKER_CLOSE;
#endif
    return 0;
}
