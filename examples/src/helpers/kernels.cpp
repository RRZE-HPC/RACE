#include "kernels.h"
#include "config_eg.h"
#include <mkl.h>

#define SPMV_KERNEL_BODY()                                                     \
  {                                                                            \
    double tmp = 0;                                                            \
    _Pragma("nounroll")                                                        \
        _Pragma("simd vectorlength(VECTOR_LENGTH) reduction(+:tmp)") for (     \
            int idx = mat->rowPtr[row]; idx < mat->rowPtr[row + 1]; ++idx) {   \
      tmp += mat->val[idx] * x->val[mat->col[idx]];                            \
    }                                                                          \
    b->val[row] = tmp;                                                         \
  }

inline void SPMV_KERNEL(int start, int end, void *args) {
  DECODE_FROM_VOID(args);

  for (int row = start; row < end; ++row) {
    SPMV_KERNEL_BODY();
  }
}

// b=A*x
void color_spmv(densemat *b, sparsemat *mat, densemat *x) {
  if ((mat->colorType == "RACE") || (mat->colorType == "RACE_and_BLOCK")) {
    RACE::Interface *ce = mat->ce;

    ENCODE_TO_VOID(mat, b, x);

    int spmvId = ce->registerFunction(&SPMV_KERNEL, voidArg);

    ce->executeFunction(spmvId);

    DELETE_ARG();
  } else if (mat->colorType == "ABMC") {
    for (int color = 0; color < mat->ncolors; ++color) {
#pragma omp parallel for schedule(static)
      for (int part = mat->colorPtr[color]; part < mat->colorPtr[color + 1];
           ++part) {
        for (int row = mat->partPtr[part]; row < mat->partPtr[part + 1];
             ++row) {
          SPMV_KERNEL_BODY();
        }
      }
    }
  } else if (mat->colorType == "MC") {
    for (int color = 0; color < mat->ncolors; ++color) {
#pragma omp parallel for schedule(static)
      for (int row = mat->colorPtr[color]; row < mat->colorPtr[color + 1];
           ++row) {
        SPMV_KERNEL_BODY();
      }
    }
  } else {
    printf("Didn't recognize the coloring type. Available options: RACE, ABMC, "
           "MC\n");
  }
}

/*
void plain_spmv(densemat* b, sparsemat* mat, densemat* x)
{
#pragma omp parallel for schedule(static)
    for(int row=0; row<mat->nrows; ++row)
    {
        double tmp = 0;
        for(int idx=mat->rowPtr[row]; idx<mat->rowPtr[row+1]; ++idx)
        {
            tmp += mat->val[idx]*x->val[mat->col[idx]];
        }
        b->val[row] = tmp;
    }
}
*/

void plain_spmv(densemat *b, sparsemat *mat, densemat *x) {

#pragma omp parallel for schedule(static)
  for (int row = 0; row < mat->nrows; ++row) {
    double tmp = 0;
#pragma nounroll
#pragma simd vectorlength(VECTOR_LENGTH) reduction(+ : tmp)
    for (int idx = mat->rowPtr[row]; idx < mat->rowPtr[row + 1]; ++idx) {
      tmp += mat->val[idx] * x->val[mat->col[idx]];
    }
    b->val[row] = tmp;
  }
}

#define SPMTV_KERNEL_BODY()                                                    \
  {                                                                            \
    double x_row = x->val[row];                                                \
    _Pragma(                                                                   \
        "simd vectorlength(VECTOR_LENGTH)") for (int idx = mat->rowPtr[row];   \
                                                 idx < mat->rowPtr[row + 1];   \
                                                 ++idx) {                      \
      b->val[mat->col[idx]] += mat->val[idx] * x_row;                          \
    }                                                                          \
  }

inline void SPMTV_KERNEL(int start, int end, void *args) {
  DECODE_FROM_VOID(args);

  for (int row = start; row < end; ++row) {
    SPMTV_KERNEL_BODY();
  }
}

// b=A'*x
void spmtv(densemat *b, sparsemat *mat, densemat *x) {
  if ((mat->colorType == "RACE") || (mat->colorType == "RACE_and_BLOCK")) {
    RACE::Interface *ce = mat->ce;

    ENCODE_TO_VOID(mat, b, x);

    int spmtvId = ce->registerFunction(&SPMTV_KERNEL, voidArg);

    ce->executeFunction(spmtvId);

    DELETE_ARG();
  } else if (mat->colorType == "ABMC") {
    for (int color = 0; color < mat->ncolors; ++color) {
#pragma omp parallel for schedule(static)
      for (int part = mat->colorPtr[color]; part < mat->colorPtr[color + 1];
           ++part) {
        for (int row = mat->partPtr[part]; row < mat->partPtr[part + 1];
             ++row) {
          SPMTV_KERNEL_BODY();
        }
      }
    }
  } else if (mat->colorType == "MC") {
    for (int color = 0; color < mat->ncolors; ++color) {
#pragma omp parallel for schedule(static)
      for (int row = mat->colorPtr[color]; row < mat->colorPtr[color + 1];
           ++row) {
        SPMTV_KERNEL_BODY();
      }
    }
  } else {
    printf("Didn't recognize the coloring type. Available options: RACE, ABMC, "
           "MC\n");
  }
}

#define GS_KERNEL_BODY()                                                       \
  {                                                                            \
    double x_row = x->val[row];                                                \
    int diag_idx = mat->rowPtr[row];                                           \
    double tmp = b->val[row];                                                  \
    _Pragma("simd vectorlength(VECTOR_LENGTH) reduction(+:tmp)") for (         \
        int idx = mat->rowPtr[row] + 1; idx < mat->rowPtr[row + 1]; ++idx) {   \
      tmp += (-mat->val[idx]) * x->val[mat->col[idx]];                         \
    }                                                                          \
    x->val[row] = tmp / mat->val[diag_idx];                                    \
  }

inline void GS_KERNEL(int start, int end, void *args) {
  DECODE_FROM_VOID(args);
  int inc = 1;
  if (start > end) {
    inc = -1; // so it works for reverse kernel
  }
  for (int row = start; row != end; row = row + inc) {
    GS_KERNEL_BODY();
  }
}

// Solve for x : A*x=b
void gs_serial(densemat *b, sparsemat *mat, densemat *x, bool rev) {
  if (!rev) {
    for (int row = 0; row < mat->nrows; ++row) {
      GS_KERNEL_BODY();
    }
  } else {
    for (int row = mat->nrows - 1; row >= 0; --row) {
      GS_KERNEL_BODY();
    }
  }
}

// Solve for x : A*x=b
void gs(densemat *b, sparsemat *mat, densemat *x, bool rev) {
  if ((mat->colorType == "RACE") || (mat->colorType == "RACE_and_BLOCK")) {
    RACE::Interface *ce = mat->ce;

    ENCODE_TO_VOID(mat, b, x);

    int gsId = ce->registerFunction(&GS_KERNEL, voidArg);

    ce->executeFunction(gsId, rev);

    DELETE_ARG();
  } else if (mat->colorType == "ABMC") {
    int startColor = (!rev) ? 0 : mat->ncolors - 1;
    int endColor = (!rev) ? mat->ncolors : -1;
    int incColor = (!rev) ? 1 : -1;

    for (int color = startColor; color != endColor; color = color + incColor) {
      int startPart =
          (!rev) ? mat->colorPtr[color] : mat->colorPtr[color + 1] - 1;
      int endPart =
          (!rev) ? mat->colorPtr[color + 1] : mat->colorPtr[color] - 1;
      int incPart = (!rev) ? 1 : -1;

      // 2026-12-28 DL: Rewritten so gcc builds compile. Before:
      // for (int part = startPart; part != endPart; part = part + incPart)
      int nParts = (endPart - startPart) * incPart;
#pragma omp parallel for schedule(static)
      for (int i = 0; i < nParts; ++i) {
        int part = startPart + i * incPart;
        int startRow = (!rev) ? mat->partPtr[part] : mat->partPtr[part + 1] - 1;
        int endRow = (!rev) ? mat->partPtr[part + 1] : mat->partPtr[part] - 1;
        int incRow = (!rev) ? 1 : -1;
        for (int row = startRow; row != endRow; row = row + incRow) {
          GS_KERNEL_BODY();
        }
      }
    }
  } else if (mat->colorType == "MC") {
    int startColor = (!rev) ? 0 : mat->ncolors - 1;
    int endColor = (!rev) ? mat->ncolors : -1;
    int incColor = (!rev) ? 1 : -1;

    for (int color = startColor; color != endColor; color = color + incColor) {
      int startRow =
          (!rev) ? mat->colorPtr[color] : mat->colorPtr[color + 1] - 1;
      int endRow = (!rev) ? mat->colorPtr[color + 1] : mat->colorPtr[color] - 1;
      int incRow = (!rev) ? 1 : -1;

      // 2026-12-28 DL: Rewritten so gcc builds compile. Before:
      // for (int row = startRow; row != endRow; row = row + incRow)
      int nRows = (endRow - startRow) * incRow;
#pragma omp parallel for schedule(static)
      for (int i = 0; i < nRows; ++i) {
        int row = startRow + i * incRow;
        GS_KERNEL_BODY();
      }
    }
  } else {
    printf("Didn't recognize the coloring type. Available options: RACE, ABMC, "
           "MC\n");
  }
}

#define KACZ_KERNEL_BODY()                                                     \
  {                                                                            \
    double rowNorm = 0.0;                                                      \
    double scale = 0.0;                                                        \
    scale = -b->val[row];                                                      \
    for (int idx = mat->rowPtr[row]; idx < mat->rowPtr[row + 1]; ++idx) {      \
      double mval = mat->val[idx];                                             \
      scale += mval * x->val[mat->col[idx]];                                   \
      rowNorm += mval * mval;                                                  \
    }                                                                          \
    scale /= rowNorm; /*omega considered 1*/                                   \
    _Pragma(                                                                   \
        "simd vectorlength(VECTOR_LENGTH)") for (int idx = mat->rowPtr[row];   \
                                                 idx < mat->rowPtr[row + 1];   \
                                                 ++idx) {                      \
      x->val[mat->col[idx]] = x->val[mat->col[idx]] - scale * mat->val[idx];   \
    }                                                                          \
  }

inline void KACZ_KERNEL(int start, int end, void *args) {
  DECODE_FROM_VOID(args);
  int inc = 1;
  if (start > end) {
    inc = -1; // so it works for reverse kernel
  }
  for (int row = start; row != end; row = row + inc) {
    KACZ_KERNEL_BODY();
  }
}

// Solve for x : A*x=b
void kacz_serial(densemat *b, sparsemat *mat, densemat *x, bool rev) {
  if (!rev) {
    for (int row = 0; row < mat->nrows; ++row) {
      KACZ_KERNEL_BODY();
    }
  } else {
    for (int row = mat->nrows - 1; row >= 0; --row) {
      KACZ_KERNEL_BODY();
    }
  }
}

// Solve for x : A*x=b
void kacz(densemat *b, sparsemat *mat, densemat *x, bool rev) {
  if ((mat->colorType == "RACE") || (mat->colorType == "RACE_and_BLOCK")) {
    RACE::Interface *ce = mat->ce;

    ENCODE_TO_VOID(mat, b, x);

    int kaczId = ce->registerFunction(&KACZ_KERNEL, voidArg);

    ce->executeFunction(kaczId, rev);

    DELETE_ARG();
  } else if (mat->colorType == "ABMC") {

    int startColor = (!rev) ? 0 : mat->ncolors - 1;
    int endColor = (!rev) ? mat->ncolors : -1;
    int incColor = (!rev) ? 1 : -1;

    for (int color = startColor; color != endColor; color = color + incColor) {
      int startPart =
          (!rev) ? mat->colorPtr[color] : mat->colorPtr[color + 1] - 1;
      int endPart =
          (!rev) ? mat->colorPtr[color + 1] : mat->colorPtr[color] - 1;
      int incPart = (!rev) ? 1 : -1;

      // 2026-12-28 DL: Rewritten so gcc builds compile. Before:
      // for (int part = startPart; part != endPart; part = part + incPart)
      int nParts = (endPart - startPart) * incPart;
#pragma omp parallel for schedule(static)
      for (int i = 0; i < nParts; ++i) {
        int part = startPart + i * incPart;
        int startRow = (!rev) ? mat->partPtr[part] : mat->partPtr[part + 1] - 1;
        int endRow = (!rev) ? mat->partPtr[part + 1] : mat->partPtr[part] - 1;
        int incRow = (!rev) ? 1 : -1;
        for (int row = startRow; row != endRow; row = row + incRow) {
          KACZ_KERNEL_BODY();
        }
      }
    }
  } else if (mat->colorType == "MC") {
    int startColor = (!rev) ? 0 : mat->ncolors - 1;
    int endColor = (!rev) ? mat->ncolors : -1;
    int incColor = (!rev) ? 1 : -1;

    for (int color = startColor; color != endColor; color = color + incColor) {
      int startRow =
          (!rev) ? mat->colorPtr[color] : mat->colorPtr[color + 1] - 1;
      int endRow = (!rev) ? mat->colorPtr[color + 1] : mat->colorPtr[color] - 1;
      int incRow = (!rev) ? 1 : -1;

      // 2026-12-28 DL: Rewritten so gcc builds compile. Before:
      // for (int row = startRow; row != endRow; row = row + incRow)
      int nRows = (endRow - startRow) * incRow;
#pragma omp parallel for schedule(static)
      for (int i = 0; i < nRows; ++i) {
        int row = startRow + i * incRow;
        KACZ_KERNEL_BODY();
      }
    }
  } else {
    printf("Didn't recognize the coloring type. Available options: RACE, ABMC, "
           "MC\n");
  }
}

#define SYMM_SPMV_KERNEL_BODY()                                                \
  {                                                                            \
    double x_row = x->val[row];                                                \
    b->val[row] += mat->val_symm[mat->rowPtr_symm[row]] * x_row;               \
    double temp = 0;                                                           \
    _Pragma("simd reduction(+:temp)") /*Not doiing here for vector length      \
                                         because nnzr can be very small, lat   \
                                         compiler decide*/                     \
        for (int idx = mat->rowPtr_symm[row] + 1;                              \
             idx < mat->rowPtr_symm[row + 1]; ++idx) {                         \
      double mval = mat->val_symm[idx];                                        \
      int colIdx = mat->col_symm[idx];                                         \
      temp += mval * x->val[colIdx];                                           \
      b->val[colIdx] += mval * x_row;                                          \
    }                                                                          \
    b->val[row] += temp;                                                       \
  }

inline void SYMM_SPMV_KERNEL(int start, int end, void *args) {
  DECODE_FROM_VOID(args);

  for (int row = start; row < end; ++row) {
    SYMM_SPMV_KERNEL_BODY();
  }
}

// A*x=b; A is symmetric
void symm_spmv(densemat *b, sparsemat *mat, densemat *x) {
  if ((mat->colorType == "RACE") || (mat->colorType == "RACE_and_BLOCK")) {
    RACE::Interface *ce = mat->ce;

    ENCODE_TO_VOID(mat, b, x);

    int symm_spmv_Id = ce->registerFunction(&SYMM_SPMV_KERNEL, voidArg);

    ce->executeFunction(symm_spmv_Id);

    DELETE_ARG();
  } else if (mat->colorType == "ABMC") {
    for (int color = 0; color < mat->ncolors; ++color) {
#pragma omp parallel for schedule(static)
      for (int part = mat->colorPtr[color]; part < mat->colorPtr[color + 1];
           ++part) {
        for (int row = mat->partPtr[part]; row < mat->partPtr[part + 1];
             ++row) {
          SYMM_SPMV_KERNEL_BODY();
        }
      }
    }
  } else if (mat->colorType == "MC") {
    for (int color = 0; color < mat->ncolors; ++color) {
#pragma omp parallel for schedule(static)
      for (int row = mat->colorPtr[color]; row < mat->colorPtr[color + 1];
           ++row) {
        SYMM_SPMV_KERNEL_BODY();
      }
    }
  } else {
    printf("Didn't recognize the coloring type. Available options: RACE, ABMC, "
           "MC\n");
  }
}

inline void PLAIN_SPMV_KERNEL(int start, int end, int pow, void *args) {
  DECODE_FROM_VOID(args);

  int parentId = omp_get_thread_num();
// #pragma omp parallel
//     {
// int ctr = 0;
#pragma omp parallel for schedule(static)
  for (int row = start; row < end; ++row) {
    /*
    if(((sched_getcpu())/10) != parentId)
    //if(ctr<100)
    {
        printf("here inside is cpu: %d thread: %d parent: %d\n", sched_getcpu(),
    omp_get_thread_num(), parentId);
        //++ctr;
    }*/
    double tmp = 0;
    const int offset = (pow - 1) * mat->nrows;
#pragma nounroll
#pragma simd vectorlength(VECTOR_LENGTH) reduction(+ : tmp)
    for (int idx = mat->rowPtr[row]; idx < mat->rowPtr[row + 1]; ++idx) {
      tmp += mat->val[idx] * x->val[offset + mat->col[idx]];
    }
    x->val[(pow)*mat->nrows + row] = tmp;
  }
  //  }
}
void MAT_SPMV_KERNEL(int start, int end, int pow, int numa_domain, void *args);

// plain spmv
void plain_spmv(sparsemat *mat, densemat *x) {
  ENCODE_TO_VOID(mat, NULL, x);
  PLAIN_SPMV_KERNEL(0, mat->nrows, 1, voidArg);
  // MAT_SPMV_KERNEL(0, mat->nrows, 1, 0, voidArg);
  DELETE_ARG();
}

inline void PLAIN_SPMV_KERNEL_only_highest(int start, int end, int pow,
                                           void *args) {
  DECODE_FROM_VOID(args);

  int parentId = omp_get_thread_num();

// #pragma omp parallel
//     {
// int ctr = 0;
#pragma omp parallel for schedule(static)
  for (int row = start; row < end; ++row) {
    /*
    if(((sched_getcpu())/10) != parentId)
    //if(ctr<100)
    {
        printf("here inside is cpu: %d thread: %d parent: %d\n", sched_getcpu(),
    omp_get_thread_num(), parentId);
        //++ctr;
    }*/
    double tmp = 0;
    const int offset = ((pow - 1) % 2) * mat->nrows;
#pragma nounroll
#pragma simd vectorlength(VECTOR_LENGTH) reduction(+ : tmp)
    for (int idx = mat->rowPtr[row]; idx < mat->rowPtr[row + 1]; ++idx) {
      tmp += mat->val[idx] * x->val[offset + mat->col[idx]];
    }
    x->val[(pow % 2) * mat->nrows + row] = tmp;
  }
  //  }
}

// plain spmv
void plain_spmv_only_highest(sparsemat *mat, densemat *x, int pow) {
  ENCODE_TO_VOID(mat, NULL, x);
  PLAIN_SPMV_KERNEL_only_highest(0, mat->nrows, pow, voidArg);
  // MAT_SPMV_KERNEL(0, mat->nrows, 1, 0, voidArg);
  DELETE_ARG();
}

inline void PLAIN_SPMV_NUMA_KERNEL(int start, int end, int pow, void *args) {
  DECODE_FROM_VOID_NUMA(args);

  int parentId = omp_get_thread_num();
// #pragma omp parallel
//     {
// int ctr = 0;
#pragma omp parallel for schedule(static)
  for (int row_global = start; row_global < end; ++row_global) {
    int nrows = mat->mat->nrows;
    int totalThreads = omp_get_num_threads();
    int threadPerNode = totalThreads / mat->NUMAdomains;
    int tid = omp_get_thread_num();
    int numa_domain = tid / threadPerNode;

    const int row_offset = mat->splitRows[numa_domain];
    int row = row_global - row_offset;
    const int col_offset = (pow - 1) * nrows;

    double tmp = 0;
#pragma nounroll
#pragma simd vectorlength(VECTOR_LENGTH) reduction(+ : tmp)
    for (int idx = mat->rowPtr[numa_domain][row];
         idx < mat->rowPtr[numa_domain][row + 1]; ++idx) {
      tmp += mat->val[numa_domain][idx] *
             x->val[col_offset + mat->col[numa_domain][idx]];
    }
    x->val[(pow)*nrows + row_global] = tmp;
  }
  //  }
}

void plain_spmv_numa(NUMAmat *mat, densemat *x) {
  ENCODE_TO_VOID_NUMA(mat, NULL, x);
  PLAIN_SPMV_NUMA_KERNEL(0, mat->mat->nrows, 1, voidArg);
  DELETE_ARG();
}

// MKL spmv
void mkl_spmv(densemat *b, sparsemat *mat, densemat *x, bool symm) {
  int nrows = mat->nrows;
  if (!symm) {
    mkl_cspblas_dcsrgemv("N", &nrows, ((double *)mat->val),
                         ((MKL_INT *)mat->rowPtr), ((MKL_INT *)mat->col),
                         ((double *)x->val), ((double *)b->val));
  } else {
    mkl_cspblas_dcsrsymv(
        "U", &nrows, ((double *)mat->val_symm), ((MKL_INT *)mat->rowPtr_symm),
        ((MKL_INT *)mat->col_symm), ((double *)x->val), ((double *)b->val));
  }
}

void mkl_spmv(sparsemat *mat, densemat *x, bool symm) {
  int nrows = mat->nrows;
  double *x_ = x->val;
  double *b_ = &(x->val[mat->nrows]);
  if (!symm) {
    mkl_cspblas_dcsrgemv("N", &nrows, ((double *)mat->val),
                         ((MKL_INT *)mat->rowPtr), ((MKL_INT *)mat->col),
                         ((double *)x_), ((double *)b_));
  } else {
    mkl_cspblas_dcsrsymv(
        "U", &nrows, ((double *)mat->val_symm), ((MKL_INT *)mat->rowPtr_symm),
        ((MKL_INT *)mat->col_symm), ((double *)x_), ((double *)b_));
  }
}

sparse_matrix_t *mkl_ie_setup(sparsemat *mat, int niter, bool symm) {
  sparse_matrix_t *A_mkl = new sparse_matrix_t;
  int nrows = mat->nrows;
  struct matrix_descr descr;

  sparse_status_t status;
  if (!symm && mat->block_size > 1) {
    // block matrix (convertToBlockNodes): nrows and col count blocks, values
    // are row-major inside a block
    status = mkl_sparse_d_create_bsr(
        A_mkl, SPARSE_INDEX_BASE_ZERO, SPARSE_LAYOUT_ROW_MAJOR, nrows, nrows,
        mat->block_size, &(((int *)mat->rowPtr)[0]),
        &(((int *)mat->rowPtr)[1]), ((int *)mat->col), ((double *)mat->val));
    descr.type = SPARSE_MATRIX_TYPE_GENERAL;
  } else if (!symm) {
    status = mkl_sparse_d_create_csr(
        A_mkl, SPARSE_INDEX_BASE_ZERO, nrows, nrows, &(((int *)mat->rowPtr)[0]),
        &(((int *)mat->rowPtr)[1]), ((int *)mat->col), ((double *)mat->val));
    descr.type = SPARSE_MATRIX_TYPE_GENERAL;
  } else {
    mat->computeSymmData();
    status = mkl_sparse_d_create_csr(
        A_mkl, SPARSE_INDEX_BASE_ZERO, nrows, nrows,
        &(((int *)mat->rowPtr_symm)[0]), &(((int *)mat->rowPtr_symm)[1]),
        ((int *)mat->col_symm), ((double *)mat->val_symm));
    descr.type = SPARSE_MATRIX_TYPE_SYMMETRIC;
    descr.mode = SPARSE_FILL_MODE_UPPER;
    descr.diag = SPARSE_DIAG_NON_UNIT;
  }
  if (status != SPARSE_STATUS_SUCCESS) {
    printf("Error ocured in CSR creation of MKL-IE\n");
  }
  status = mkl_sparse_set_mv_hint(*A_mkl, SPARSE_OPERATION_NON_TRANSPOSE, descr,
                                  niter);
  if (status != SPARSE_STATUS_SUCCESS) {
    printf("Error ocured in setting hint of MKL-IE\n");
  }
  status = mkl_sparse_optimize(*A_mkl);
  if (status != SPARSE_STATUS_SUCCESS) {
    printf("Error ocured in optimizing phase of MKL-IE\n");
  }
  return A_mkl;
}

void mkl_ie_spmv(densemat *b, sparse_matrix_t *A, densemat *x, bool symm) {
  struct matrix_descr descr;
  if (!symm) {
    descr.type = SPARSE_MATRIX_TYPE_GENERAL;
  } else {
    descr.type = SPARSE_MATRIX_TYPE_SYMMETRIC;
    descr.mode = SPARSE_FILL_MODE_UPPER;
    descr.diag = SPARSE_DIAG_NON_UNIT;
  }

  mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE, 1, *A, descr,
                  ((double *)x->val), 0, ((double *)b->val));
}

void mkl_ie_spmv(sparse_matrix_t *A, densemat *x, bool symm) {
  double *x_ = x->val;
  double *b_ = &(x->val[x->nrows]);
  struct matrix_descr descr;
  if (!symm) {
    descr.type = SPARSE_MATRIX_TYPE_GENERAL;
  } else {
    descr.type = SPARSE_MATRIX_TYPE_SYMMETRIC;
    descr.mode = SPARSE_FILL_MODE_UPPER;
    descr.diag = SPARSE_DIAG_NON_UNIT;
  }

  mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE, 1, *A, descr, ((double *)x_),
                  0, ((double *)b_));
}

void mkl_ie_free(sparse_matrix_t *A) { delete A; }

inline void MAT_SPMV_KERNEL_only_highest(int start, int end, int pow,
                                         int numa_domain, void *args) {
  DECODE_FROM_VOID(args);

  int parentId = omp_get_thread_num();
  // #pragma omp parallel
  //     {
  // int ctr = 0;
  for (int row = start; row < end; ++row) {
    /*
    if(((sched_getcpu())/10) != parentId)
    //if(ctr<100)
    {
        printf("here inside is cpu: %d thread: %d parent: %d\n", sched_getcpu(),
    omp_get_thread_num(), parentId);
        //++ctr;
    }*/
    double tmp = 0;
    const int offset = ((pow - 1) % 2) * mat->nrows;
#pragma nounroll
#pragma simd vectorlength(VECTOR_LENGTH) reduction(+ : tmp)
    for (int idx = mat->rowPtr[row]; idx < mat->rowPtr[row + 1]; ++idx) {
      tmp += mat->val[idx] * x->val[offset + mat->col[idx]];
    }
    x->val[(pow % 2) * mat->nrows + row] = tmp;
  }
  //  }
}

void matPower_only_highest(sparsemat *A, int power, densemat *x) {
  RACE::Interface *ce = A->ce;
  ENCODE_TO_VOID(A, NULL, x);
  int race_power_id =
      ce->registerFunction(&MAT_SPMV_KERNEL_only_highest, voidArg, power);
  {
    ce->executeFunction(race_power_id);
  }
  DELETE_ARG();
}

inline void MAT_SPMV_KERNEL(int start, int end, int pow, int numa_domain,
                            void *args) {
  DECODE_FROM_VOID(args);

  int parentId = omp_get_thread_num();
  // #pragma omp parallel
  //     {
  // int ctr = 0;
  for (int row = start; row < end; ++row) {
    /*
    if(((sched_getcpu())/10) != parentId)
    //if(ctr<100)
    {
        printf("here inside is cpu: %d thread: %d parent: %d\n", sched_getcpu(),
    omp_get_thread_num(), parentId);
        //++ctr;
    }*/
    double tmp = 0;
    const int offset = (pow - 1) * mat->nrows;
#pragma nounroll
#pragma simd vectorlength(VECTOR_LENGTH) reduction(+ : tmp)
    for (int idx = mat->rowPtr[row]; idx < mat->rowPtr[row + 1]; ++idx) {
      tmp += mat->val[idx] * x->val[offset + mat->col[idx]];
    }
    x->val[(pow)*mat->nrows + row] = tmp;
  }
  //  }
}

void matPower(sparsemat *A, int power, densemat *x) {
  RACE::Interface *ce = A->ce;
  ENCODE_TO_VOID(A, NULL, x);
  int race_power_id = ce->registerFunction(&MAT_SPMV_KERNEL, voidArg, power);
  {
    ce->executeFunction(race_power_id);
  }
  DELETE_ARG();
}

inline void MAT_SPMV_NUMA_KERNEL(int start, int end, int pow, int numa_domain,
                                 void *args) {
  DECODE_FROM_VOID_NUMA(args);

  // int parentId = omp_get_thread_num();
  // #pragma omp parallel
  //     {
  // int ctr = 0;
  for (int row = start; row < end; ++row) {
    /*
    if(((sched_getcpu())/10) != parentId)
    //if(ctr<100)
    {
        printf("here inside is cpu: %d thread: %d parent: %d\n", sched_getcpu(),
    omp_get_thread_num(), parentId);
        //++ctr;
    }*/
    double tmp = 0;
    int nrows = mat->mat->nrows;
    const int col_offset = (pow - 1) * nrows;
    const int row_offset = mat->splitRows[numa_domain];
#pragma nounroll
#pragma simd vectorlength(VECTOR_LENGTH) reduction(+ : tmp)
    for (int idx = mat->rowPtr[numa_domain][row];
         idx < mat->rowPtr[numa_domain][row + 1]; ++idx) {
      tmp += mat->val[numa_domain][idx] *
             x->val[col_offset + mat->col[numa_domain][idx]];
    }
    x->val[(pow)*nrows + row + row_offset] = tmp;
  }
  //  }
}

void matPowerNuma(NUMAmat *A, int power, densemat *x) {
  RACE::Interface *ce = A->mat->ce;
  ENCODE_TO_VOID_NUMA(A, NULL, x);
  int race_power_id =
      ce->registerFunction(&MAT_SPMV_NUMA_KERNEL, voidArg, power, true);
  {
    ce->executeFunction(race_power_id);
  }
  DELETE_ARG();
}

inline void MAT_SPMV_KERNEL_BCSR_2x2(int start, int end, int pow,
                                     int numa_domain, void *args) {
  DECODE_FROM_VOID(args);

  int parentId = omp_get_thread_num();
  // int ctr = 0;
  for (int row = start; row < end; ++row) {
    /*
       if(((sched_getcpu())/10) != parentId)
    //if(ctr<100)
    {
    printf("here inside is cpu: %d thread: %d parent: %d\n", sched_getcpu(),
    omp_get_thread_num(), parentId);
    //++ctr;
    }*/
    double tmp[2];
    tmp[0] = 0;
    tmp[1] = 0;
    const int offset = (pow - 1) * mat->nrows * 2;
// #pragma nounroll
#pragma simd vectorlength(VECTOR_LENGTH)
    for (int idx = mat->rowPtr[row]; idx < mat->rowPtr[row + 1]; ++idx) {
#pragma unroll_and_jam(4)
      for (int b_x = 0; b_x < 2; ++b_x) {
        for (int b_y = 0; b_y < 2; ++b_y) {
          tmp[b_x] += mat->val[4 * idx + b_x * 2 + b_y] *
                      x->val[offset + 2 * mat->col[idx] + b_y];
        }
      }
    }
    x->val[(pow)*mat->nrows * 2 + 2 * row] = tmp[0];
    x->val[(pow)*mat->nrows * 2 + 2 * row + 1] = tmp[1];
  }
}

void matPowerBCSR(sparsemat *A, int power, densemat *x) {
  RACE::Interface *ce = A->ce;
  ENCODE_TO_VOID(A, NULL, x);
  int race_power_id =
      ce->registerFunction(&MAT_SPMV_KERNEL_BCSR_2x2, voidArg, power);
  {
    ce->executeFunction(race_power_id);
  }
  DELETE_ARG();
}

// BCSR kernels: mat->nrows = node rows, mat->col = block columns, mat->val =
// row-major B x B blocks; x holds point vectors (B*nrows values per power).
// B is a template parameter so the B row sums stay in registers.
// One running sum per row and block column, added up at the end of the row, so
// an FMA does not wait for the other columns of its block.
template <int B>
inline void BLOCK_ROWS(sparsemat *mat, const double *xin, double *xout,
                       int start, int end) {
  const size_t BB = B * B; // 64-bit: BB * idx can exceed 2^31
#ifdef __clang__ // icpx, clang: a row of 3 or 7 plus one value times zero fills whole vectors
  const int W = (B % 4 == 3) ? B + 1 : B;
#else // g++ is faster without the extra value
  const int W = B;
#endif
  for (int row = start; row < end; ++row) {
    double sum[B][W] = {};
    for (int idx = mat->rowPtr[row]; idx < mat->rowPtr[row + 1]; ++idx) {
      const double *a = mat->val + BB * idx;
      const double *x = xin + (size_t)B * mat->col[idx];
      const double *xlast = x;

      double x0[W], x1[W]; // 3x3: x0 = {x[0] x[1] x[2] 0}, x1 = {0 x[0] x[1] x[2]}
      if (W != B) {
        x0[W - 1] = 0;
        x1[0] = 0;
#pragma clang loop unroll(full)
        for (int c = 0; c < B; ++c) {
          x0[c] = x[c];
          x1[c + W - B] = x[c];
        }
        x = x0;
        xlast = x1;
      }

#pragma clang loop unroll(full)
      for (int r = 0; r < B - 1; ++r) {
#pragma omp simd
        for (int c = 0; c < W; ++c) {
          sum[r][c] += a[r * B + c] * x[c];
        }
      }
      // last row: the last W values of the block, never reads past its end
#pragma omp simd
      for (int c = 0; c < W; ++c) {
        sum[B - 1][c] += a[BB - W + c] * xlast[c];
      }
    }
    for (int r = 0; r < B; ++r) {
      double total = 0;
      for (int c = 0; c < W; ++c) {
        total += sum[r][c];
      }
      xout[B * row + r] = total;
    }
  }
}

// The old, slower kernel, kept for comparison: one running sum per row, so every
// FMA waits for the previous column of its block. Same result as BLOCK_ROWS.
template <int B>
inline void BLOCK_ROWS_OLD(sparsemat *mat, const double *xin, double *xout,
                           int start, int end) {
  const size_t BB = B * B; // 64-bit: BB * idx can exceed 2^31
  for (int row = start; row < end; ++row) {
    double tmp[B];
#pragma unroll
    for (int r = 0; r < B; ++r) {
      tmp[r] = 0;
    }
    for (int idx = mat->rowPtr[row]; idx < mat->rowPtr[row + 1]; ++idx) {
      const double *a = mat->val + BB * idx;
      const double *xb = xin + B * mat->col[idx];
#pragma unroll
      for (int r = 0; r < B; ++r) {
#pragma unroll
        for (int c = 0; c < B; ++c) {
          tmp[r] += a[r * B + c] * xb[c];
        }
      }
    }
#pragma unroll
    for (int r = 0; r < B; ++r) {
      xout[B * row + r] = tmp[r];
    }
  }
}

template <int B>
inline void MAT_SPMV_KERNEL_BLOCK(int start, int end, int pow, int numa_domain,
                                  void *args) {
  DECODE_FROM_VOID(args);
  const size_t n = (size_t)B * mat->nrows;
  BLOCK_ROWS<B>(mat, x->val + (pow - 1) * n, x->val + pow * n, start, end);
}

// plain (not RACE-blocked) block SpMV
template <int B>
inline void PLAIN_SPMV_BLOCK(sparsemat *mat, const double *xin, double *xout) {
#pragma omp parallel for schedule(static)
  for (int row = 0; row < mat->nrows; ++row) {
    BLOCK_ROWS<B>(mat, xin, xout, row, row + 1);
  }
}

// all block sizes that get their own compiled kernels; add a size here
#define BLOCK_SIZES(ENTRY)                                                     \
  ENTRY(1) ENTRY(2) ENTRY(3) ENTRY(4) ENTRY(5) ENTRY(6) ENTRY(7) ENTRY(8)

#define BLOCK_KERNEL_ENTRY(B)                                                  \
  {B, &MAT_SPMV_KERNEL_BLOCK<B>, &PLAIN_SPMV_BLOCK<B>},

const blockKernel blockKernels[] = {BLOCK_SIZES(BLOCK_KERNEL_ENTRY)};

const blockKernel *getBlockKernel(int b) {
  const int numKernels = sizeof(blockKernels) / sizeof(blockKernels[0]);
  for (int i = 0; i < numKernels; ++i) {
    if (blockKernels[i].block_size == b) {
      return &blockKernels[i];
    }
  }
  return NULL;
}

void matPowerBlock(sparsemat *A, int power, densemat *x,
                   const blockKernel *kernel) {
  RACE::Interface *ce = A->ce;
  ENCODE_TO_VOID(A, NULL, x);
  int race_power_id = ce->registerFunction(kernel->race, voidArg, power);
  {
    ce->executeFunction(race_power_id);
  }
  DELETE_ARG();
}

// x column 0 -> column 1, as plain_spmv
void plain_spmv_block(sparsemat *mat, densemat *x, const blockKernel *kernel) {
  const size_t n = (size_t)mat->block_size * mat->nrows;
  kernel->spmv(mat, x->val, x->val + n);
}
