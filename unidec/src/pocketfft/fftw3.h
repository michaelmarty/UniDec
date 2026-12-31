#pragma once
/* The single-precision FFTW functions that UniDec uses, implemented with PocketFFT in udfft.cpp.
 * Windows x64 builds use the header of the same name from Intel MKL instead. */
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif
typedef float fftwf_complex[2];
typedef struct udfft_plan *fftwf_plan;
#define FFTW_FORWARD (-1)
#define FFTW_BACKWARD (+1)
#define FFTW_MEASURE (0U)
#define FFTW_ESTIMATE (1U << 6)
void *fftwf_malloc(size_t n); void fftwf_free(void *p);
int fftwf_init_threads(void); void fftwf_cleanup_threads(void); void fftwf_plan_with_nthreads(int n);
fftwf_plan fftwf_plan_dft_r2c_1d(int n, float *in, fftwf_complex *out, unsigned f);
fftwf_plan fftwf_plan_dft_c2r_1d(int n, fftwf_complex *in, float *out, unsigned f);
fftwf_plan fftwf_plan_dft_2d(int a, int b, fftwf_complex *in, fftwf_complex *out, int sign, unsigned f);
fftwf_plan fftwf_plan_dft_r2c_2d(int a, int b, float *in, fftwf_complex *out, unsigned f);
fftwf_plan fftwf_plan_dft_c2r_2d(int a, int b, fftwf_complex *in, float *out, unsigned f);
fftwf_plan fftwf_plan_dft_r2c_3d(int a, int b, int c, float *in, fftwf_complex *out, unsigned f);
fftwf_plan fftwf_plan_dft_c2r_3d(int a, int b, int c, fftwf_complex *in, float *out, unsigned f);
fftwf_plan fftwf_plan_many_dft_r2c(int rank, const int *n, int howmany, float *in, const int *ie, int is, int id,
                                   fftwf_complex *out, const int *oe, int os, int od, unsigned f);
fftwf_plan fftwf_plan_many_dft_c2r(int rank, const int *n, int howmany, fftwf_complex *in, const int *ie, int is, int id,
                                   float *out, const int *oe, int os, int od, unsigned f);
void fftwf_execute(const fftwf_plan p); void fftwf_destroy_plan(fftwf_plan p);
#ifdef __cplusplus
}
#endif
