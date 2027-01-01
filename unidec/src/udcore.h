//
// Created by mm96978 on 7/7/2025.
//

#ifndef UDCORE_H
#define UDCORE_H


#include "udstruct.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include "udtools.h"
#ifndef UNIDEC_NO_FFTW
    #include <fftw3.h>
#endif
#include "udio.h"

#ifdef UNIDEC_BUILD_DLL
    #ifdef _WIN32
        #define UDCORE_EXPORTS EXTERN __declspec(dllexport)
    #else
        #define UDCORE_EXPORTS EXTERN __attribute__((__visibility__("default")))
    #endif
#else
    #define UDCORE_EXPORTS EXTERN
#endif

#ifndef UNIDEC_NO_FFTW
/* Plan contiguous planes in each buffer. The caller owns both returned handles. */
static inline void plan_batched_real_fft_2d(fftwf_plan *forward, fftwf_plan *backward,
                                           const int dimensions[2], const int batch_count,
                                           float *real, const int real_plane,
                                           fftwf_complex *spectrum, const int spectrum_plane,
                                           const unsigned flags)
{
    *forward = fftwf_plan_many_dft_r2c(2, dimensions, batch_count, real, NULL, 1,
                                       real_plane, spectrum, NULL, 1, spectrum_plane, flags);
    *backward = fftwf_plan_many_dft_c2r(2, dimensions, batch_count, spectrum, NULL, 1,
                                        spectrum_plane, real, NULL, 1, real_plane, flags);
}
#endif // UNIDEC_NO_FFTW

/* Read both inputs before storing so product may alias either input. */
static inline void multiply_fft_bin(float product[2], const float signal[2],
                                    const float kernel[2], const int conjugate_kernel)
{
    const float a = signal[0];
    const float b = signal[1];
    const float c = kernel[0];
    const float d = conjugate_kernel ? -kernel[1] : kernel[1];
    product[0] = a * c - b * d;
    product[1] = b * c + a * d;
}

#ifndef UNIDEC_NO_FFTW
/* The caller fills the real workspace and scales the inverse transform as needed. */
static inline void execute_real_fft_convolution(fftwf_plan forward, fftwf_plan backward,
                                                fftwf_complex *spectrum, const fftwf_complex *kernel,
                                                const int length, const int conjugate_kernel,
                                                const int omp_min_length)
{
    fftwf_execute(forward);
    #pragma omp parallel for schedule(static) if(length >= omp_min_length)
    for (int i = 0; i < length; i++) {
        multiply_fft_bin(spectrum[i], spectrum[i], kernel[i], conjugate_kernel);
    }
    fftwf_execute(backward);
}

/* The caller validates the DC component before scaling the kernel to unit sum. */
static inline void normalize_kernel_spectrum(fftwf_complex *kernel, const int length,
                                             const float kernel_sum, const int omp_min_length)
{
    const float inverse_sum = 1.0f / kernel_sum;
    #pragma omp parallel for schedule(static) if(length >= omp_min_length)
    for (int i = 0; i < length; i++) {
        kernel[i][0] *= inverse_sum;
        kernel[i][1] *= inverse_sum;
    }
}
#endif // UNIDEC_NO_FFTW


// void check_ratios(Config config, Input inp, char * barr, int numclose,
//               const int *__restrict closeind,
//               const float *__restrict blur);

// void adjust_ratios(Config config, char * barr, int numclose,
//               const int * closeind, float * blur);

void blur_it(const IntraDecon *intra, float * newblur, const float * blur);

void ApplyBlur(const Config *config, const IntraDecon *intra, float *output, const float *input);
void blur_it_mean(const IntraDecon *intra, float * newblur, const float * blur, float zerolog);
// Shared-grid setup reserves one ln+1 log buffer per active worker and maps missing neighbors to ln.
void blur_it_mean_three_batches(const IntraDecon *intra, float *output, const float *input,
                                int batch_count, float zerolog);

void blur_it_hybrid1(const IntraDecon *intra, int lengthmz, int numz, float * newblur, const float * blur,
                     float zerolog);

void blur_it_hybrid2(const IntraDecon *intra, int lengthmz, int numz, float * newblur, const float * blur,
                     float zerolog);

UDCORE_EXPORTS void blur_baseline(float *baseline, int lengthmz, const float *dataMZ, float mzsig,
                                  int mult, int filterwidth);

void midblur_baseline(float *baseline, int lengthmz, const float *dataMZ, float mzsig, int mult);

void convolve_simp(int lengthmz, int maxlength, const int *__restrict starttab,
                   const int *__restrict endtab, const float *__restrict mzdist,
                   const float *__restrict deltas, float *__restrict denom, int speedyflag,
                   int variablepw);

void sum_deltas(int lengthmz, int numz, const float *__restrict blur, const char *__restrict barr,
                float *deltas);

void apply_ratios(const int lengthmz, const int numz, const float *__restrict blur, const char *__restrict barr,
                  const float *__restrict denom, float *blur2);

void deconvolve_baseline(const int lengthmz, const float *dataMZ, const float *dataInt, float *baseline,
                         const float mzsig);

float deconvolve_iteration_speedy(const Config *config, Decon *decon, IntraDecon *intra,
                                   const float *dataMZ);

UDCORE_EXPORTS void softargmax(float *blur, const int lengthmz, const int numz, const float beta);
void softargmax_portable(float *blur, int lengthmz, int numz, float beta);
void softmax_peakwidth(const Config config, const Decon decon, float *blur, const char * barr, const float beta);

UDCORE_EXPORTS void point_smoothing(float *blur, float *scratch, float *sums, const char *barr,
                                   const int lengthmz, const int numz, const int width);
void point_smoothing_to_scratch(const float *blur, float *scratch, float *sums, const char *barr,
                                const int lengthmz, const int numz, const int width);
// Parallel over blocks of m/z rows. sums holds numz values for each block.
int point_smoothing_block_count(int lengthmz, int width);
void point_smoothing_blocks(const float *blur, float *scratch, double *sums, const char *barr,
                            int lengthmz, int numz, int width);

void highest_n_chargestates(float *blur, float *scratch, int lengthmz, int numz, int n, float zcutpercent);
void clip_minor_chargestates(float *blur, int lengthmz, int numz, float zcutoff, float zcutpercent);
void suppression_satelite(float *blur, float *scratch, int lengthmz, int numz, int n);
void suppression_harmonic(float *blur, float *scratch, int lengthmz, int numz, const int *ztab);
int setup_suppression_ztab(int *ztab, const float *zaxis, int numz);
UDCORE_EXPORTS void apply_suppressions(float *blur, float *scratch, int lengthmz, int numz,
                                      int satellite_n, int harmonic, const int *ztab, int top_n,
                                      float top_x, float suppression_percent);

float errfunspeedy(Config config, Decon decon, const float *dataInt, float *rsquared, float *fitdatnorm);

void CalcMasses(const Config *config, Input *inp);
void TestMassListWindowed(const Config config, Input *inp);
void TestMassListLimit(const Config config, Input *inp, const int *testmasspos);
void TestMass(const Config config, Input *inp);
void SetLimits(const Config config, Input *inp);
void ignorezeros(char *barr, const float *dataInt, const int lengthmz, const int numz);
void KillB(const float *I, char *B, const float intthresh, const int lengthmz, const int numz);

void MakeSparseBlur(const int numclose, char *barr, const int *closezind,
                    const int *closemind, int *closeind, const float *closeval, float *closearray, const Config config, const Input *inp);
int SetStartsEnds(const Config config, const Input *inp, int *starttab, int *endtab);
int SetUpPeakShape(Config config, Input inp, Decon *decon, const int silent, const int verbose);
int PrepareBlur(Config config, Input inp, IntraDecon *intra, int silent);
void SetUpBlur(Config config, Input inp, IntraDecon *intra, const int silent);
float Reconvolve(const Config config, Decon *decon, const char *barr);
void charge_scaling(float *blur, const int *nztab, const int lengthmz, const int numz);

void IntegrateTransform(const Config config, Decon *decon, const float *mtab, float massmax, float massmin);
void InterpolateTransform(const Config config, Decon *decon, const Input *inp);
void SmartTransform(const Config config, Decon *decon, const Input *inp);


void DoubleDecon(const Config *config, Decon *decon);
int doubledec_mass_grid(float *mass_grid, int scan_count, const float *mass_axis,
                        int mass_count, const float *kernel_x, const float *kernel_y,
                        int kernel_count);

#endif //UDCORE_H
