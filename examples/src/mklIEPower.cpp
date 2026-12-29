#include <stdio.h>
#include <stdlib.h>
#include <algorithm>
#include <string>
#include <omp.h>
#include "mmio.h"
#include "time.h"

#ifdef LIKWID_MEASURE
#include <likwid.h>
#endif
#include "parse.h"
#include "sparsemat.h"
#include "densemat.h"
#include "kernels.h"
#include "timer.h"
#ifdef GPROFNG_PROFILE
    #include "collectorAPI.h"
#endif

void capitalize(char* beg)
{
    int i = 0;
    while(beg[i])
    {
        beg[i] = toupper(beg[i]);
        ++i;
    }
}

//everything that depends on the power; the matrix is not changed
void runPower(sparsemat* mat, int power, parser& param)
{
    int NROWS = mat->nrows;
    printf("power = %d\n", power);
    //with several powers (-i 1,2,4): one LIKWID region per power
    std::string region = "MKL_power";
    if(param.iter_vec.size() > 1)
    {
        region += "_p" + std::to_string(power);
    }

    densemat *xTRAD;
    xTRAD=new densemat(NROWS,power+1);
    densemat* xTRAD_0 = xTRAD->view(0,0);

    double initVal = 1/(double)NROWS;
    xTRAD_0->setVal(initVal);

    //determine iterations
    INIT_TIMER(matPower_init);
    START_TIMER(matPower_init);
    for(int iter=0; iter<10; ++iter)
    {
        for(int pow=0; pow<power; ++pow)
        {
            mkl_spmv(mat, xTRAD);
        }
    }
    STOP_TIMER(matPower_init);
    double initTime = GET_TIMER(matPower_init);
    int iterations = std::max(1, (int) (1.2*10/initTime));
    //int iterations = 1; //for correctness checking
    //MTXPOWER_ITERS: fixed iteration count (as mtxPower), instead of ~1.2 s
    const char* fixedIters = getenv("MTXPOWER_ITERS");
    if(fixedIters && atoi(fixedIters) > 0)
    {
        iterations = atoi(fixedIters);
    }
    printf("Num iterations =  %d\n", iterations);

    sparse_matrix_t* A_mkl =mkl_ie_setup(mat, iterations*power);

    xTRAD_0->setVal(initVal);
    //xTRAD->setRand();

    INIT_TIMER(spmv);

#ifdef LIKWID_PERFMON
#pragma omp parallel
        {
            LIKWID_MARKER_START(region.c_str());
        }
#endif

#ifdef GPROFNG_PROFILE
    collector_resume();
#endif
    START_TIMER(spmv);
    for(int iter=0; iter<iterations; ++iter)
    {
        for(int pow=0; pow<power; ++pow)
        {
            densemat *x = xTRAD->view(pow,pow);
            mkl_ie_spmv(A_mkl,x);
        }
    }
    STOP_TIMER(spmv);

#ifdef GPROFNG_PROFILE
    collector_pause();
#endif
#ifdef LIKWID_PERFMON
#pragma omp parallel
        {
            LIKWID_MARKER_STOP(region.c_str());
        }
#endif

    double spmvPowerTime = GET_TIMER(spmv);
    double flops = 2.0*iterations*power*(double)mat->nnz*1e-9;

    printf("SpMV perf. = %f GFlop/s, time = %f s\n", flops/spmvPowerTime, spmvPowerTime);

    delete xTRAD;
    mkl_ie_free(A_mkl);
}

int main(const int argc, char * argv[])
{

#ifdef GPROFNG_PROFILE
    collector_pause();
#endif
#ifdef LIKWID_PERFMON
    LIKWID_MARKER_INIT;
#endif
    int err;
    parser param;
    if(!param.parse_arg(argc, argv))
    {
        printf("Error in reading parameters\n");
    }
    sparsemat* mat = new sparsemat;

    printf("Reading matrix file\n");
    if(!mat->readFile(param.mat_file))
    {
        printf("Error in reading sparse matrix file\n");
    }

    int NROWS = mat->nrows;

    INIT_TIMER(pre_process);
    START_TIMER(pre_process);
    if(param.RCM_flag)
    {
        mat->doRCMPermute(); //Permute();
    }
    STOP_TIMER(pre_process);
    double pre_process_time = GET_TIMER(pre_process);
    printf("Total pre-processing time = %f s\n", pre_process_time);


    //mat->writeFile("after_RCM.mtx");
    //mat->prepareForPower(power, param.cache_size, param.cores, param.smt, param.pin);
    //mat->numaInit();

    INFO_PRINT("Matrix statistics");
    INFO_PRINT("Nrows = %d, NNZ = %d, NNZR = %f\n", NROWS, mat->nnz, mat->nnz/((double)NROWS));

    //the matrix is read once, then all powers are run (-i 1,2,4)
    for(int power : param.iter_vec)
    {
        runPower(mat, power, param);
    }

    delete mat;
#ifdef LIKWID_PERFMON
    LIKWID_MARKER_CLOSE;
#endif

}
