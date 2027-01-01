/*
 * Coupled chromatographic UniDec deconvolution for MetaUniDec HDF5 files.
 */

#ifndef UNICHROM_MAIN_H
#define UNICHROM_MAIN_H

#include <math.h>
#include "MetaUniDec_Main.h"

/*
 * config.chromsig is the chromatography peak width in scans (UCtype=0) or
 * retention-time units (UCtype=1). Time mode always uses direct convolution.
 * UClineardecon=1 uses a common linear m/z grid and FFT convolution.
 * UClineardecon=0 keeps each processed m/z axis and uses direct convolution.
 */
int run_chromatogram(int argc, char *argv[], Config config);

static inline float mz_kernel_window_UniChrom(const Config *config)
{
    return config->psmzthresh > 0 ? config->psmzthresh : 6 * fabsf(config->mzsig);
}

static inline int fit_rescale_enabled_UniChrom(const Config *config)
{
    return config->rescale_newblur != 0 && config->datanorm != 1 &&
           (config->rawflag == 0 || config->rawflag == 2);
}

void normalize_output_UniChrom(float *cube, int length, float data_max,
                               float fit_max, int datanorm);
int doubledec_UniChrom(const Config *config, float *mass_grid, int scan_count,
                      const float *mass_axis, int mass_count);

int setup_blur_UniChrom(Config config, float *mz_axis, int mz_count,
                        const char *allowed, int batch_count, IntraDecon *intra);

/* Returns zero on success or the native command's error status. */
int transform_mass_grid_UniChrom(Config config, const float *cube,
                                  const float *mz_axis, int scan_count,
                                  int mz_count, int charge_count,
                                  float mass_min, float mass_max,
                                  float *mass_axis, int mass_count,
                                  float *mass_grid);

#endif
