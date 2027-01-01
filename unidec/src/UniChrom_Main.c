/*
 * Coupled chromatographic extension of UniDec.
 *
 * The observed MetaUniDec spectra are first interpolated onto one m/z axis by
 * make_grid().  The latent [chromatography][m/z][charge] cube is then updated
 * by Richardson-Lucy iterations.  The charge-independent instrumental kernel
 * lets us sum charge before convolving in chromatography and m/z, and broadcast
 * the resulting 2-D correction back to the latent cube.
 */

#include "UniChrom_Main.h"
#include "UniChrom_Nonlinear.h"

#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef UNIDEC_USE_MKL
#include <mkl_service.h>
#endif

#define UNICHROM_OMP_MIN_LENGTH 32768
#define UNICHROM_OUTPUT_BATCH_SIZE 4

#ifdef UNICHROM_PROFILE
static double unichrom_profile_time(void)
{
#ifdef _OPENMP
    return omp_get_wtime();
#else
    struct timespec now;
    timespec_get(&now, TIME_UTC);
    return (double)now.tv_sec + (double)now.tv_nsec * 1e-9;
#endif
}
#define UNICHROM_PROFILE_START(name) const double unichrom_profile_##name = unichrom_profile_time()
#define UNICHROM_PROFILE_END(name) \
    fprintf(stderr, "UniChrom profile %-16s %.6f s\n", #name, \
            unichrom_profile_time() - unichrom_profile_##name)
#else
#define UNICHROM_PROFILE_START(name)
#define UNICHROM_PROFILE_END(name)
#endif

typedef struct {
    int mz_count;
    int scan_count;
    int scan_padding;
    int padded_scan_count;
    int mirror_padding;
    int real_length;
    int spectrum_length;
    int normalization;
    int *scan_source;
    float *real_work;
    float *cropped_work;
    fftwf_complex *spectrum_work;
    fftwf_plan forward_plan;
    fftwf_plan backward_plan;
} UniChromFFT;

static int mirrored_scan_UniChrom(int scan, const int scan_count)
{
    if (scan_count == 1) { return 0; }
    const int period = 2 * scan_count;
    scan %= period;
    if (scan < 0) { scan += period; }
    return scan < scan_count ? scan : period - scan - 1;
}


static int initialize_fft_UniChrom(UniChromFFT *context, const int size[3],
                                   const float chromsig, const int zero_padding)
{
    memset(context, 0, sizeof(*context));
    const double padding_value = ceilf(3.0f * chromsig);
    if (!(padding_value >= 0 && padding_value <= (INT_MAX - size[2]) / 2)) {
        fprintf(stderr, "UniChrom FFT grid is too large\n");
        return 0;
    }
    const int64_t padding = (int64_t)padding_value;
    const int64_t padded_scan_count = (int64_t)size[2] + 2 * padding;
    const int64_t real_length = padded_scan_count * size[0];
    const int64_t spectrum_length = padded_scan_count * (size[0] / 2 + 1);
    if (real_length <= 0 || real_length > INT_MAX ||
        spectrum_length <= 0 || spectrum_length > INT_MAX) {
        fprintf(stderr, "UniChrom FFT grid is too large\n");
        return 0;
    }
    context->mz_count = size[0];
    context->scan_count = size[2];
    context->scan_padding = (int)padding;
    context->padded_scan_count = (int)padded_scan_count;
    context->mirror_padding = !zero_padding;
    context->real_length = (int)real_length;
    context->spectrum_length = (int)spectrum_length;
    context->normalization = context->real_length;
    context->scan_source = malloc((size_t)context->padded_scan_count * sizeof(int));
    context->real_work = fftwf_malloc((size_t)context->real_length * sizeof(float));
    context->cropped_work = fftwf_malloc(
        (size_t)context->scan_count * context->mz_count * sizeof(float));
    context->spectrum_work = fftwf_malloc(
        (size_t)context->spectrum_length * sizeof(fftwf_complex));
    if (context->scan_source == NULL || context->real_work == NULL ||
        context->cropped_work == NULL || context->spectrum_work == NULL) {
        fprintf(stderr, "Unable to allocate UniChrom FFT workspace\n");
        return 0;
    }
    for (int scan = 0; scan < context->padded_scan_count; scan++) {
        const int source = scan - context->scan_padding;
        context->scan_source[scan] = source >= 0 && source < context->scan_count ? source :
            (context->mirror_padding ?
             mirrored_scan_UniChrom(source, context->scan_count) : -1);
    }
    context->forward_plan = fftwf_plan_dft_r2c_2d(
        context->padded_scan_count, size[0], context->real_work,
        context->spectrum_work, FFTW_ESTIMATE);
    context->backward_plan = fftwf_plan_dft_c2r_2d(
        context->padded_scan_count, size[0], context->spectrum_work,
        context->real_work, FFTW_ESTIMATE);
    if (context->forward_plan == NULL || context->backward_plan == NULL) {
        fprintf(stderr, "Unable to create UniChrom 2-D FFT plans\n");
        return 0;
    }
    return 1;
}


static void destroy_fft_UniChrom(UniChromFFT *context)
{
    if (context->forward_plan != NULL) { fftwf_destroy_plan(context->forward_plan); }
    if (context->backward_plan != NULL) { fftwf_destroy_plan(context->backward_plan); }
    free(context->scan_source);
    fftwf_free(context->real_work);
    fftwf_free(context->cropped_work);
    fftwf_free(context->spectrum_work);
    memset(context, 0, sizeof(*context));
}


static void extend_scans_UniChrom(UniChromFFT *context, const float *input)
{
    #pragma omp parallel for schedule(static) if(context->real_length >= UNICHROM_OMP_MIN_LENGTH)
    for (int scan = 0; scan < context->padded_scan_count; scan++) {
        float *output = context->real_work + (size_t)scan * context->mz_count;
        const int source = context->scan_source[scan];
        if (source >= 0) {
            memcpy(output, input + (size_t)source * context->mz_count,
                   (size_t)context->mz_count * sizeof(float));
        } else {
            memset(output, 0, (size_t)context->mz_count * sizeof(float));
        }
    }
}


static void center_scans_UniChrom(UniChromFFT *context, const float *input)
{
    memset(context->real_work, 0, (size_t)context->real_length * sizeof(float));
    memcpy(context->real_work + (size_t)context->scan_padding * context->mz_count,
           input, (size_t)context->scan_count * context->mz_count * sizeof(float));
}


static void crop_scans_UniChrom(UniChromFFT *context)
{
    memcpy(context->cropped_work,
           context->real_work + (size_t)context->scan_padding * context->mz_count,
           (size_t)context->scan_count * context->mz_count * sizeof(float));
}


static void fold_scans_UniChrom(UniChromFFT *context)
{
    #pragma omp parallel for schedule(static) if(context->real_length >= UNICHROM_OMP_MIN_LENGTH)
    for (int mz = 0; mz < context->mz_count; mz++) {
        for (int scan = 0; scan < context->scan_count; scan++) {
            context->cropped_work[(size_t)scan * context->mz_count + mz] = 0;
        }
        for (int scan = 0; scan < context->padded_scan_count; scan++) {
            const int source = context->scan_source[scan];
            if (source >= 0) {
                context->cropped_work[(size_t)source * context->mz_count + mz] +=
                    context->real_work[(size_t)scan * context->mz_count + mz];
            }
        }
    }
}


static void execute_convolution_UniChrom(const fftwf_complex *kernel_fft,
                                         const int conjugate_kernel,
                                         UniChromFFT *context)
{
    execute_real_fft_convolution(context->forward_plan, context->backward_plan,
                                 context->spectrum_work, kernel_fft, context->spectrum_length,
                                 conjugate_kernel, UNICHROM_OMP_MIN_LENGTH);
}

static void project_charges_UniChrom(UniChromFFT *context, const float *cube,
                                     const int charge_count, const int *allowed_offsets,
                                     const int *allowed_charges)
{
    const int length = context->scan_count * context->mz_count;
    #pragma omp parallel for schedule(static) if(length >= UNICHROM_OMP_MIN_LENGTH)
    for (int index = 0; index < length; index++) {
        const float *row = cube + (size_t)index * charge_count;
        float value = 0;
        if (allowed_offsets != NULL) {
            const int mz = index % context->mz_count;
            for (int p = allowed_offsets[mz]; p < allowed_offsets[mz + 1]; p++) {
                value += row[allowed_charges[p]];
            }
        } else {
            for (int charge = 0; charge < charge_count; charge++) {
                value += row[charge];
            }
        }
        context->cropped_work[index] = value;
    }
}


static int make_sensitivity_UniChrom(float *sensitivity,
                                     const fftwf_complex *kernel_fft,
                                     UniChromFFT *context)
{
    const int cropped_length = context->scan_count * context->mz_count;
    for (int i = 0; i < cropped_length; i++) { context->cropped_work[i] = 1; }
    center_scans_UniChrom(context, context->cropped_work);
    execute_convolution_UniChrom(kernel_fft, 1, context);
    fold_scans_UniChrom(context);
    const float scale = 1.0f / (float)context->normalization;
    for (int i = 0; i < cropped_length; i++) {
        sensitivity[i] = context->cropped_work[i] * scale;
        if (!(sensitivity[i] > 0) || !isfinite(sensitivity[i])) {
            fprintf(stderr, "Invalid UniChrom boundary sensitivity\n");
            return 0;
        }
    }
    return 1;
}


static int make_kernel_fft_UniChrom(fftwf_complex *kernel_fft,
                                    UniChromFFT *context, const int size[3],
                                    const float *mz_axis, const Config config)
{
    /* Truncate each m/z image separately before summing them. Like the
     * direct kernel, include target - source offsets in (-window, window].
     * Build the m/z row first, then copy it backwards so scan zero is last. */
    const float window = mz_kernel_window_UniChrom(&config);
    const float mz_width = fabsf(config.mzsig);
    const float mz_start = mz_axis[0];
    const float mz_end = 2 * mz_axis[size[0] - 1] - mz_axis[size[0] - 2];
    for (int mz = 0; mz < size[0]; mz++) {
        const float target = mz_axis[mz];
        float weight = 0;
        if (target - mz_start <= window) {
            weight += PeakDist(mz_start, target, 0, 0, mz_width, 0,
                               config.psfun, config.zpsfun);
        }
        if (mz_end - target < window) {
            weight += PeakDist(mz_end, target, 0, 0, mz_width, 0,
                               config.psfun, config.zpsfun);
        }
        context->real_work[mz] = weight;
    }
    for (int scan = context->padded_scan_count - 1; scan >= 0; scan--) {
        const float scan_peak = context->padded_scan_count == 1 ? 1.0f :
            mzpeakshape(0, (float)scan, config.chromsig, config.psfun) +
            mzpeakshape((float)context->padded_scan_count, (float)scan,
                        config.chromsig, config.psfun);
        for (int mz = 0; mz < size[0]; mz++) {
            context->real_work[(size_t)scan * size[0] + mz] =
                scan_peak * context->real_work[mz];
        }
    }
    fftwf_execute(context->forward_plan);
    memcpy(kernel_fft, context->spectrum_work,
           (size_t)context->spectrum_length * sizeof(fftwf_complex));
    if (kernel_fft[0][0] == 0 || !isfinite(kernel_fft[0][0])) {
        fprintf(stderr, "Invalid UniChrom peak-shape kernel\n");
        return 0;
    }
    return 1;
}


static void make_allowed_grid_UniChrom(const Config config,
                                       const float *mz_axis, const float *mz_support,
                                       const int mz_count, char *allowed)
{
    for (int mz = 0; mz < mz_count; mz++) {
        for (int charge_index = 0; charge_index < config.numz; charge_index++) {
            const int charge = config.startz + charge_index;
            const float mass = calcmass(mz_axis[mz], charge, config.adductmass);
            const float native_limit = nativecharge(mass, 0);
            allowed[index2D(config.numz, mz, charge_index)] =
                mz_support[mz] > config.intthresh &&
                mass > config.masslb && mass < config.massub &&
                (float)charge < native_limit + config.nativezub &&
                (float)charge > native_limit + config.nativezlb;
        }
    }
}


static void clear_disallowed_UniChrom(float *cube, const char *allowed,
                                      const int scan_count, const int scan_length)
{
    #pragma omp parallel for schedule(static) if((int64_t)scan_count * scan_length >= UNICHROM_OMP_MIN_LENGTH)
    for (int scan = 0; scan < scan_count; scan++) {
        float *scan_data = cube + (size_t)scan * scan_length;
        for (int i = 0; i < scan_length; i++) {
            if (!allowed[i] || !isfinite(scan_data[i]) || scan_data[i] < 0) {
                scan_data[i] = 0;
            }
        }
    }
}


static void clear_missing_samples_UniChrom(float *cube, const float *observed,
                                            const int point_count, const int charge_count,
                                            const float threshold)
{
    #pragma omp parallel for schedule(static) if(point_count >= UNICHROM_OMP_MIN_LENGTH)
    for (int point = 0; point < point_count; point++) {
        if (!(observed[point] > threshold)) {
            memset(cube + (size_t)point * charge_count, 0, (size_t)charge_count * sizeof(float));
        }
    }
}


void normalize_output_UniChrom(float *cube, const int length, const float data_max,
                               const float fit_max, const int datanorm)
{
    const float reference_max = datanorm == 1 ? Max(cube, length) : fit_max;
    if (reference_max > 0 && data_max > 0) {
        const float divisor = reference_max / data_max;
        if (divisor > 0 && isfinite(divisor) && divisor != 1) {
            Normalize(length, cube, divisor);
        }
    }
}


static void scale_merged_sum_UniChrom(float *sum, const int sum_length,
                                      const float *grid, const int grid_length,
                                      const int datanorm)
{
    if (datanorm == 1) {
        norm1d(sum, sum_length);
        return;
    }
    const float grid_max = Max(grid, grid_length);
    const float sum_max = Max(sum, sum_length);
    if (sum_max > 0) { Normalize(sum_length, sum, sum_max / grid_max); }
}


static int find_mass_axis_UniChrom(const Config config, const float *cube,
                                    const char *allowed, const float *mz_axis,
                                    const int size[3], float *mass_min,
                                    float *mass_max)
{
    if (config.fixedmassaxis) {
        *mass_min = config.masslb;
        *mass_max = config.massub;
        return 1;
    }
    if (cube == NULL) {
        *mass_min = floorf(config.masslb / config.massbins) * config.massbins;
        *mass_max = ceilf(config.massub / config.massbins) * config.massbins;
        return 1;
    }
    const float cube_max = Max(cube, size[2] * size[0] * size[1]);
    const float cutoff = cube_max * 0.000001f;
    const int scan_length = size[0] * size[1];
    unsigned char *above_cutoff = calloc((size_t)scan_length, sizeof(*above_cutoff));
    if (above_cutoff == NULL) {
        fprintf(stderr, "Unable to allocate UniChrom mass axis workspace\n");
        return 0;
    }
    /* Test contiguous cells together so each scan's cache lines are read once. */
    const int block_size = 4096;
    const int block_count = 1 + (scan_length - 1) / block_size;
    #pragma omp parallel for schedule(static) if(block_count > 1)
    for (int block = 0; block < block_count; block++) {
        const int first = block * block_size;
        const int count = scan_length - first < block_size ? scan_length - first : block_size;
        unsigned char *active = above_cutoff + first;
        for (int scan = 0; scan < size[2]; scan++) {
            const float *row = cube + (size_t)scan * scan_length + first;
            for (int i = 0; i < count; i++) {
                active[i] |= row[i] > cutoff;
            }
        }
    }
    *mass_min = config.massub;
    *mass_max = config.masslb;
    for (int mz = 0; mz < size[0]; mz++) {
        for (int charge_index = 0; charge_index < size[1]; charge_index++) {
            const int grid_index = index2D(size[1], mz, charge_index);
            if (allowed[grid_index] && (above_cutoff[grid_index] || cutoff < 0)) {
                const int charge = config.startz + charge_index;
                const float mass = calcmass(mz_axis[mz], charge, config.adductmass);
                const float low = mass - config.psmzthresh * (float)charge;
                const float high = mass + config.psmzthresh * (float)charge + config.massbins;
                if (low < *mass_min) { *mass_min = low; }
                if (high > *mass_max) { *mass_max = high; }
            }
        }
    }
    free(above_cutoff);
    if (*mass_max <= *mass_min) {
        *mass_min = config.masslb;
        *mass_max = config.massub;
    }
    *mass_min = floorf(*mass_min / config.massbins) * config.massbins;
    *mass_max = ceilf(*mass_max / config.massbins) * config.massbins;
    return 1;
}


int transform_mass_grid_UniChrom(Config config, const float *cube,
                                  const float *mz_axis, const int scan_count,
                                  const int mz_count, const int charge_count,
                                  const float mass_min, const float mass_max,
                                  float *mass_axis, const int mass_count,
                                  float *mass_grid)
{
    if (config.poolflag < 0 || config.poolflag > 2) {
        fprintf(stderr, "Invalid UniChrom poolflag %d\n", config.poolflag);
        return 1987;
    }
    const int scan_length = mz_count * charge_count;
    int *charges = malloc((size_t)charge_count * sizeof(int));
    float *masses = config.poolflag == 0 ?
        malloc((size_t)scan_length * sizeof(float)) : NULL;
    if (charges == NULL || (config.poolflag == 0 && masses == NULL)) {
        fprintf(stderr, "Unable to allocate UniChrom mass transform indexes\n");
        free(charges);
        free(masses);
        return 11;
    }
    for (int charge_index = 0; charge_index < charge_count; charge_index++) {
        charges[charge_index] = config.startz + charge_index;
    }
    if (masses != NULL) {
        for (int mz = 0; mz < mz_count; mz++) {
            for (int charge_index = 0; charge_index < charge_count; charge_index++) {
                masses[index2D(charge_count, mz, charge_index)] =
                    calcmass(mz_axis[mz], charges[charge_index], config.adductmass);
            }
        }
    }
    config.lengthmz = mz_count;
    #pragma omp parallel for schedule(static) if(scan_count > 1)
    for (int scan = 0; scan < scan_count; scan++) {
        const float *scan_cube = cube + (size_t)scan * scan_length;
        float *scan_mass = mass_grid + (size_t)scan * mass_count;
        Decon decon = {0};
        Input input = {0};
        decon.blur = (float *)scan_cube;
        decon.newblur = (float *)scan_cube;
        decon.massaxis = mass_axis;
        decon.massaxisval = scan_mass;
        decon.mlen = mass_count;
        input.dataMZ = (float *)mz_axis;
        input.nztab = charges;
        if (config.poolflag == 0) {
            IntegrateTransform(config, &decon, masses, mass_max, mass_min);
        } else if (config.poolflag == 1) {
            InterpolateTransform(config, &decon, &input);
        } else {
            SmartTransform(config, &decon, &input);
        }
    }
    free(charges);
    free(masses);
    return 0;
}


int doubledec_UniChrom(const Config *config, float *mass_grid, const int scan_count,
                      const float *mass_axis, const int mass_count)
{
    if (!config->doubledec) { return 0; }

    char path[] = "/config/doubledec_kernel";
    if (!check_group_noexit(config->file_id, path, 1)) {
        fprintf(stderr, "UniChrom DoubleDec requires an embedded kernel in %s\n", path);
        return 12;
    }
    const int length = mh5getfilelength(config->file_id, path);
    if (length == 0) {
        fprintf(stderr, "UniChrom DoubleDec kernel %s is empty\n", path);
        return 12;
    }
    float *axis = calloc((size_t)length, sizeof(float));
    float *weights = calloc((size_t)length, sizeof(float));
    if (!axis || !weights) {
        fprintf(stderr, "Unable to allocate UniChrom DoubleDec kernel\n");
        free(axis);
        free(weights);
        return 11;
    }
    mh5readfile2d(config->file_id, path, length, axis, weights);
    const int success = doubledec_mass_grid(mass_grid, scan_count, mass_axis, mass_count,
                                            axis, weights, length);
    free(axis);
    free(weights);
    if (!success) {
        fprintf(stderr, "UniChrom DoubleDec could not use %s or reconstruct the mass grid. "
                        "Use a strictly increasing mass axis and finite, nonnegative intensities "
                        "with at least one positive intensity in the kernel.\n", path);
        return 12;
    }
    return 0;
}


static int write_outputs_UniChrom(const Config config, const float *cube,
                                   const char *allowed, const int *allowed_offsets,
                                   const int *allowed_charges, const float *mz_axis,
                                   const int size[3])
{
    UNICHROM_PROFILE_START(output_mz);
    const int scan_count = size[2];
    const int mz_count = size[0];
    const int charge_count = size[1];
    const int scan_length = mz_count * charge_count;
    int result = 11;
    float *mass_axis = NULL, *mass_grid = NULL, *mass_sum = NULL;
    float *mz_grid = calloc((size_t)scan_count * mz_count, sizeof(float));
    float *mz_sum = calloc((size_t)mz_count, sizeof(float));
    if (mz_grid == NULL || mz_sum == NULL) {
        fprintf(stderr, "Unable to allocate UniChrom m/z outputs\n");
        goto cleanup;
    }
    // A NULL cube represents a collection with no signal in any scan.
    if (cube != NULL) {
        #pragma omp parallel for schedule(static) if(scan_count > 1)
        for (int scan = 0; scan < scan_count; scan++) {
            const float *scan_cube = cube + (size_t)scan * scan_length;
            for (int mz = 0; mz < mz_count; mz++) {
                float value = 0;
                if (allowed_offsets != NULL) {
                    for (int p = allowed_offsets[mz]; p < allowed_offsets[mz + 1]; p++) {
                        value += scan_cube[index2D(charge_count, mz, allowed_charges[p])];
                    }
                } else {
                    for (int charge = 0; charge < charge_count; charge++) {
                        const int index = index2D(charge_count, mz, charge);
                        if (allowed[index]) { value += scan_cube[index]; }
                    }
                }
                mz_grid[(size_t)scan * mz_count + mz] = value;
            }
        }
        for (int scan = 0; scan < scan_count; scan++) {
            for (int mz = 0; mz < mz_count; mz++) {
                mz_sum[mz] += mz_grid[(size_t)scan * mz_count + mz];
            }
        }
        scale_merged_sum_UniChrom(mz_sum, mz_count, mz_grid,
                                  scan_count * mz_count, config.datanorm);
    }
    UNICHROM_PROFILE_END(output_mz);

    UNICHROM_PROFILE_START(output_mass);
    float mass_min = 0;
    float mass_max = 0;
    if (!(config.massbins > 0) || !isfinite(config.massbins)) {
        fprintf(stderr, "Invalid UniChrom mass bin size\n");
        goto cleanup;
    }
    if (!find_mass_axis_UniChrom(config, cube, allowed, mz_axis, size,
                                 &mass_min, &mass_max)) {
        goto cleanup;
    }
    const float mass_steps = (mass_max - mass_min) / config.massbins;
    // Per-scan mass_data stores two floats per mass bin.
    if (!(mass_steps >= 0 && (double)mass_steps < INT_MAX / 2) ||
        (int64_t)scan_count * (1 + (int)mass_steps) > INT_MAX) {
        fprintf(stderr, "Invalid or oversized UniChrom mass output grid\n");
        goto cleanup;
    }
    const int mass_count = 1 + (int)mass_steps;
    mass_axis = calloc((size_t)mass_count, sizeof(float));
    mass_grid = calloc((size_t)scan_count * mass_count, sizeof(float));
    mass_sum = calloc((size_t)mass_count, sizeof(float));
    if (mass_axis == NULL || mass_grid == NULL || mass_sum == NULL) {
        fprintf(stderr, "Unable to allocate UniChrom mass outputs (%d bins)\n", mass_count);
        goto cleanup;
    }
    for (int mass = 0; mass < mass_count; mass++) {
        mass_axis[mass] = mass_min + (float)mass * config.massbins;
    }
    if (cube != NULL) {
        result = transform_mass_grid_UniChrom(config, cube, mz_axis, scan_count, mz_count,
                                              charge_count, mass_min, mass_max, mass_axis,
                                              mass_count, mass_grid);
        if (result != 0) { goto cleanup; }
    }
    result = doubledec_UniChrom(&config, mass_grid, scan_count, mass_axis, mass_count);
    if (result != 0) { goto cleanup; }
    for (int scan = 0; scan < scan_count; scan++) {
        for (int mass = 0; mass < mass_count; mass++) {
            mass_sum[mass] += mass_grid[(size_t)scan * mass_count + mass];
        }
    }
    scale_merged_sum_UniChrom(mass_sum, mass_count, mass_grid,
                              scan_count * mass_count, config.datanorm);
    UNICHROM_PROFILE_END(output_mass);

    UNICHROM_PROFILE_START(output_hdf5);
    if (!mh5writefile1d(config.file_id, "/ms_dataset/mz_grid", scan_count * mz_count, mz_grid) ||
        ! mh5writefile1d(config.file_id, "/ms_dataset/mz_axis", mz_count, mz_axis) ||
        ! mh5writefile1d(config.file_id, "/ms_dataset/mz_sum", mz_count, mz_sum) ||
        ! mh5writefile1d(config.file_id, "/ms_dataset/mass_grid", scan_count * mass_count, mass_grid) ||
        ! mh5writefile1d(config.file_id, "/ms_dataset/mass_axis", mass_count, mass_axis) ||
        ! mh5writefile1d(config.file_id, "/ms_dataset/mass_sum", mass_count, mass_sum)) {
        result = 1;
        goto cleanup;
    }

    for (int scan = 0; scan < scan_count; scan++) {
        char group[1024];
        char path[1024];
        snprintf(group, sizeof(group), "/ms_dataset/%d", scan);
        snprintf(path, sizeof(path), "/ms_dataset/%d/mass_data", scan);
        if (!mh5writefile2d(config.file_id, path, mass_count, mass_axis, mass_grid + (size_t)scan * mass_count) ||
            ! write_attr_int(config.file_id, group, "length_mz", mz_count) ||
            ! write_attr_int(config.file_id, group, "length_mass", mass_count) ||
            ! write_attr_float(config.file_id, group, "mzsig", config.mzsig) ||
            ! write_attr_float(config.file_id, group, "chromsig", config.chromsig)) {
            result = 1;
            goto cleanup;
        }
    }
    if (!set_got_grids(config.file_id)) {
        result = 1;
        goto cleanup;
    }
    UNICHROM_PROFILE_END(output_hdf5);
    printf("UniChrom outputs: %d x %d m/z grid; %d x %d mass grid\n",
           scan_count, mz_count, scan_count, mass_count);
cleanup:
    free(mz_grid); free(mz_sum);
    free(mass_axis); free(mass_grid); free(mass_sum);
    return result;
}


int setup_blur_UniChrom(Config config, float *mz_axis, const int mz_count,
                        const char *allowed, const int batch_count, IntraDecon *intra)
{
    if (mz_count == 0 || (config.zsig == 0 && config.msig == 0)) { return 1; }

    config.lengthmz = mz_count;
    intra->ln = mz_count * config.numz;
    intra->barr = malloc((size_t)intra->ln * sizeof(char));
    int *charges = malloc((size_t)config.numz * sizeof(int));
    float *masses = malloc((size_t)intra->ln * sizeof(float));
    int success = 0;
    if (intra->barr != NULL && charges != NULL && masses != NULL) {
        memcpy(intra->barr, allowed, (size_t)intra->ln * sizeof(char));
        for (int zi = 0; zi < config.numz; zi++) { charges[zi] = config.startz + zi; }
        for (int mz = 0; mz < mz_count; mz++) {
            for (int zi = 0; zi < config.numz; zi++) {
                masses[index2D(config.numz, mz, zi)] =
                    calcmass(mz_axis[mz], charges[zi], config.adductmass);
            }
        }
        Input input = {0};
        input.dataMZ = mz_axis;
        input.nztab = charges;
        input.mtab = masses;
        // Keep the coupled solver's support mask, including isolated cells.
        config.manualflag = 1;
        success = PrepareBlur(config, input, intra, 1);
        if (success && intra->numclose > 1 && config.zsig >= 0 && config.msig >= 0) {
            int buffers = batch_count;
            size_t stride = (size_t)intra->ln;
            if (intra->numclose == 3 && batch_count > 1) {
                buffers = 1;
#ifdef _OPENMP
                buffers = omp_get_max_threads();
                if (buffers > batch_count) { buffers = batch_count; }
#endif
                // Missing indices and zero weights both select the same log sentinel.
                stride++;
                for (int i = 0; i < intra->ln * intra->numclose; i++) {
                    if (intra->closeind[i] == -1 || intra->closearray[i] == -INFINITY) {
                        intra->closeind[i] = intra->ln;
                    }
                }
            }
            intra->log_blur = malloc((size_t)buffers * stride * sizeof(float));
            success = intra->log_blur != NULL;
        }
    }
    free(charges);
    free(masses);
    return success;
}

int run_chromatogram(int argc, char *argv[], Config config)
{
    if (config.UCtype != 0 && config.UCtype != 1) {
        fprintf(stderr, "UCtype must be 0 (scans) or 1 (time)\n");
        return 2;
    }
    if (config.UCtype == 1 || config.UClineardecon == 0) {
        return run_chromatogram_nonlinear(argc, argv, config);
    }
    if (config.UClineardecon != 1) {
        fprintf(stderr, "UClineardecon must be 0 or 1\n");
        return 2;
    }
    const clock_t starttime = clock();
    UNICHROM_PROFILE_START(total);
    int result = 1;
    UniChromFFT fft_context;
    memset(&fft_context, 0, sizeof(fft_context));
#ifdef UNIDEC_USE_MKL
    int previous_mkl_threads = 0;
    int mkl_threads_configured = 0;
#endif
#ifdef UNIDEC_USE_FFTW_THREADS
    int fftw_threads_initialized = 0;
#endif
    config.file_id = H5Fopen(argv[1], H5F_ACC_RDWR, H5P_DEFAULT);
    if (config.file_id < 0) {
        fprintf(stderr, "Unable to open UniChrom HDF5 file: %s\n", argv[1]);
        return 2;
    }
    const int zero_padding = int_attr(config.file_id, "/config",
                                      "unichromzeropad", 0);
    const int scan_count = int_attr(config.file_id, "/ms_dataset", "num", 0);
    if (scan_count < 1 || config.numz < 1 ||
        !(config.chromsig > 0) || !isfinite(config.chromsig)) {
        fprintf(stderr, "Invalid UniChrom scan, charge, or chromsig configuration\n");
        H5Fclose(config.file_id);
        return 2;
    }
    if (config.baselineflag != 0) {
        printf("UniChrom note: coupled baseline fitting is not yet implemented; "
               "use subbuff for preprocessing if needed.\n");
    }
    if (config.manualflag != 0 || config.mflag != 0) {
        printf("UniChrom note: manual assignments and mass-list constraints are not yet applied.\n");
    }

    /* Refresh every processed spectrum, then use the established MetaUniDec
     * merger to create one explicitly linear m/z axis. */
    UNICHROM_PROFILE_START(preprocess);
    printf("UniChrom: processing and linearizing %d spectra\n", scan_count);
    for (int scan = 0; scan < scan_count; scan++) {
        config.active_index = scan;
        config.silent = 1;
        if (!process_data(argc, argv, config)) { goto cleanup_file_UniChrom; }
    }
    UNICHROM_PROFILE_END(preprocess);
    UNICHROM_PROFILE_START(grid_io);
    if (!make_grid(argc, argv, config, "/processed_data", "/mz_grid", "/mz_axis", "/mz_sum")) {
        goto cleanup_file_UniChrom;
    }
    UNICHROM_PROFILE_END(grid_io);
    UNICHROM_PROFILE_START(setup);

    const int mz_count = mh5getfilelength(config.file_id, "/ms_dataset/mz_axis");
    const int observed_length = mh5getfilelength(config.file_id, "/ms_dataset/mz_grid");
    if (mz_count < 2 || observed_length != (int64_t)scan_count * mz_count ||
        (int64_t)observed_length * config.numz > INT_MAX) {
        fprintf(stderr, "Invalid linearized UniChrom m/z grid dimensions\n");
        goto cleanup_file_UniChrom;
    }
    const int size[3] = {mz_count, config.numz, scan_count};
    const int scan_length = mz_count * config.numz;
    const int cube_length = scan_length * scan_count;
    float *mz_axis = calloc((size_t)mz_count, sizeof(float));
    float *mz_support = calloc((size_t)mz_count, sizeof(float));
    float *observed = fftwf_malloc((size_t)observed_length * sizeof(float));
    float *charge_axis = calloc((size_t)config.numz, sizeof(float));
    char *allowed = calloc((size_t)scan_length, sizeof(char));
    int *allowed_offsets = NULL;
    int *allowed_charges = NULL;
    if (mz_axis == NULL || mz_support == NULL || observed == NULL ||
        charge_axis == NULL || allowed == NULL) {
        fprintf(stderr, "Unable to allocate UniChrom input arrays\n");
        goto cleanup_inputs_UniChrom;
    }
    mh5readfile1d(config.file_id, "/ms_dataset/mz_axis", mz_count, mz_axis);
    mh5readfile1d(config.file_id, "/ms_dataset/mz_grid", observed_length, observed);
    const int charge_smoothing_requested = config.zsig != 0 && config.numit != 0;
    if (charge_smoothing_requested && config.intthresh != 0) {
        // Keep a shared neighborhood entry whenever any scan meets the threshold.
        memcpy(mz_support, observed, (size_t)mz_count * sizeof(float));
        for (int scan = 1; scan < scan_count; scan++) {
            const float *scan_observed = observed + (size_t)scan * mz_count;
            for (int mz = 0; mz < mz_count; mz++) {
                mz_support[mz] = fmaxf(mz_support[mz], scan_observed[mz]);
            }
        }
    } else {
        mh5readfile1d(config.file_id, "/ms_dataset/mz_sum", mz_count, mz_support);
    }
    for (int charge = 0; charge < config.numz; charge++) {
        charge_axis[charge] = (float)(config.startz + charge);
    }
    make_allowed_grid_UniChrom(config, mz_axis, mz_support, mz_count, allowed);

    int allowed_count = 0;
    for (int i = 0; i < scan_length; i++) { allowed_count += allowed[i] != 0; }
    if (allowed_count == 0) {
        if (IsAllZero(observed, observed_length)) {
            result = write_outputs_UniChrom(config, NULL, allowed, NULL, NULL, mz_axis, size);
            goto cleanup_inputs_UniChrom;
        }
        fprintf(stderr, "UniChrom mass/charge constraints exclude the full grid\n");
        goto cleanup_inputs_UniChrom;
    }
    /* For genuinely sparse charge masks, cache the allowed charge indices per
     * m/z row.  Dense masks keep the simple contiguous loop. */
    if ((int64_t)allowed_count * 4 < (int64_t)scan_length * 3) {
        allowed_offsets = calloc((size_t)mz_count + 1, sizeof(int));
        allowed_charges = calloc((size_t)allowed_count, sizeof(int));
        if (allowed_offsets != NULL && allowed_charges != NULL) {
            int offset = 0;
            for (int mz = 0; mz < mz_count; mz++) {
                allowed_offsets[mz] = offset;
                for (int charge = 0; charge < config.numz; charge++) {
                    if (allowed[index2D(config.numz, mz, charge)]) {
                        allowed_charges[offset++] = charge;
                    }
                }
            }
            allowed_offsets[mz_count] = offset;
            printf("UniChrom sparse charge rows: %d/%d cells\n", allowed_count, scan_length);
        } else {
            free(allowed_offsets); free(allowed_charges);
            allowed_offsets = NULL; allowed_charges = NULL;
        }
    }
    printf("UniChrom dimensions: %d chromatography x %d m/z x %d charge (%d cells)\n",
           scan_count, mz_count, config.numz, cube_length);
    printf("UniChrom peak widths: chromatography %g scans, m/z %g (internal sigma units)\n",
           config.chromsig, config.mzsig);

    float *blur = fftwf_malloc((size_t)cube_length * sizeof(float));
    float *scratch = fftwf_malloc((size_t)cube_length * sizeof(float));
    float *oldblur = fftwf_malloc((size_t)cube_length * sizeof(float));
    float *sensitivity = fftwf_malloc((size_t)observed_length * sizeof(float));
    IntraDecon unidec_blur = InitIntraDecon();
    fftwf_complex *kernel_fft = NULL;
    const int need_charges = config.suppression_harmonic > 0 || config.orbimode == 1;
    int *nztab = need_charges ?
        calloc((size_t)config.numz, sizeof(int)) : NULL;
    float *smoothing_sums = config.psig >= 1 ?
        calloc((size_t)scan_count * config.numz, sizeof(float)) : NULL;
    if (blur == NULL || scratch == NULL || oldblur == NULL || sensitivity == NULL ||
        (need_charges && nztab == NULL) ||
        (config.psig >= 1 && smoothing_sums == NULL)) {
        fprintf(stderr, "Unable to allocate UniChrom iteration arrays\n");
        goto cleanup_processing_UniChrom;
    }
    memset(blur, 0, (size_t)cube_length * sizeof(float));
    const float initial_divisor = (float)(config.numz + 2);
    for (int scan = 0; scan < scan_count; scan++) {
        for (int mz = 0; mz < mz_count; mz++) {
            const float value = observed[(size_t)scan * mz_count + mz] / initial_divisor;
            for (int charge = 0; charge < config.numz; charge++) {
                const int scan_index = index2D(config.numz, mz, charge);
                if (allowed[scan_index]) {
                    blur[(size_t)scan * scan_length + scan_index] = value;
                }
            }
        }
    }
    memcpy(oldblur, blur, (size_t)cube_length * sizeof(float));

    if (nztab != NULL) {
        for (int charge = 0; charge < config.numz; charge++) {
            nztab[charge] = config.startz + charge;
        }
    }
    if (!setup_blur_UniChrom(config, mz_axis, mz_count, allowed, scan_count, &unidec_blur)) {
        fprintf(stderr, "Unable to prepare UniChrom blur neighborhood\n");
        goto cleanup_processing_UniChrom;
    }
    const int batched_mean_blur = unidec_blur.numclose == 3 &&
                                  unidec_blur.log_blur != NULL && scan_count > 1;
    const int mask_charge_smoothing = charge_smoothing_requested && unidec_blur.numclose > 1;

#ifdef _OPENMP
    const int fft_thread_count = omp_get_max_threads();
#else
    const int fft_thread_count = 1;
#endif
#ifdef UNICHROM_PROFILE
    fprintf(stderr, "UniChrom profile workers             %d\n", fft_thread_count);
#endif
#ifdef UNIDEC_USE_MKL
    previous_mkl_threads = mkl_set_num_threads_local(fft_thread_count);
    mkl_threads_configured = 1;
#endif
#ifdef UNIDEC_USE_FFTW_THREADS
    fftw_threads_initialized = fftwf_init_threads();
    if (fftw_threads_initialized) {
        fftwf_plan_with_nthreads(fft_thread_count);
    }
#endif
    if (!initialize_fft_UniChrom(&fft_context, size, config.chromsig,
                                 zero_padding)) {
        goto cleanup_processing_UniChrom;
    }
    printf("UniChrom scan boundary: %s padding, %d scans per side\n",
           fft_context.mirror_padding ? "mirrored" : "zero",
           fft_context.scan_padding);
    kernel_fft = fftwf_malloc(
        (size_t)fft_context.spectrum_length * sizeof(fftwf_complex));
    if (kernel_fft == NULL ||
        !make_kernel_fft_UniChrom(kernel_fft, &fft_context, size,
                                  mz_axis, config) ||
        !make_sensitivity_UniChrom(sensitivity, kernel_fft, &fft_context)) {
        goto cleanup_processing_UniChrom;
    }
    UNICHROM_PROFILE_END(setup);

    const float data_max = Max(observed, observed_length);
    const float beta_factor = data_max > 1 ? data_max : 1;
    double convergence = 0;
    int convergence_seen = 0;
#ifdef UNICHROM_PROFILE
    int iterations_executed = 0;
    double profile_regularizers = 0, profile_projection = 0;
    double profile_beta = 0, profile_point = 0, profile_suppression = 0;
    double profile_blur = 0;
    double profile_forward = 0, profile_ratio = 0, profile_adjoint = 0;
    double profile_update = 0, profile_convergence = 0;
#endif
    UNICHROM_PROFILE_START(solve);
    printf("UniChrom: iterating with charge-summed 2-D FFTs.");
    for (int iteration = 0; iteration < abs(config.numit); iteration++) {
#ifdef UNICHROM_PROFILE
        double profile_tick = unichrom_profile_time();
        iterations_executed = iteration + 1;
#endif
        if (config.beta > 0 && iteration > 0) {
            #pragma omp parallel for schedule(static) if(scan_count > 1)
            for (int scan = 0; scan < scan_count; scan++) {
                softargmax(blur + (size_t)scan * scan_length,
                           mz_count, config.numz, config.beta / beta_factor);
            }
        }
#ifdef UNICHROM_PROFILE
        profile_beta += unichrom_profile_time() - profile_tick;
        double regularizer_tick = unichrom_profile_time();
#endif
        if (config.psig >= 1 && iteration > 0) {
            #pragma omp parallel for schedule(static) if(scan_count > 1)
            for (int scan = 0; scan < scan_count; scan++) {
                point_smoothing_to_scratch(blur + (size_t)scan * scan_length,
                                scratch + (size_t)scan * scan_length,
                                smoothing_sums + (size_t)scan * config.numz,
                                allowed, mz_count, config.numz,
                                abs((int)config.psig));
            }
            float *swap = blur;
            blur = scratch;
            scratch = swap;
        }
#ifdef UNICHROM_PROFILE
        profile_point += unichrom_profile_time() - regularizer_tick;
        regularizer_tick = unichrom_profile_time();
#endif
        if (iteration > config.suppression_startit &&
            (config.suppression_satellite > 0 || config.suppression_harmonic > 0 ||
             config.suppression_topn > 0 || config.suppression_topx > 0)) {
            apply_suppressions(blur, scratch, scan_count * mz_count, config.numz,
                               config.suppression_satellite, config.suppression_harmonic,
                               nztab, config.suppression_topn, config.suppression_topx,
                               config.suppression_percent);
        }
#ifdef UNICHROM_PROFILE
        profile_suppression += unichrom_profile_time() - regularizer_tick;
        regularizer_tick = unichrom_profile_time();
#endif
        if (unidec_blur.numclose > 1) {
            // The neighborhood indexes are shared across scans. Zero-valued inputs
            // give missing neighbors the same treatment as the ragged scan mask.
            if (mask_charge_smoothing) {
                clear_missing_samples_UniChrom(blur, observed, observed_length,
                                               config.numz, config.intthresh);
            }
            if (batched_mean_blur) {
                blur_it_mean_three_batches(&unidec_blur, scratch, blur, scan_count, config.zerolog);
            } else {
                #pragma omp parallel for schedule(static) if(scan_count > 1)
                for (int scan = 0; scan < scan_count; scan++) {
                    const size_t offset = (size_t)scan * scan_length;
                    IntraDecon scan_blur = unidec_blur;
                    if (scan_blur.log_blur != NULL) { scan_blur.log_blur += offset; }
                    ApplyBlur(&config, &scan_blur, scratch + offset, blur + offset);
                }
            }
            float *swap = blur; blur = scratch; scratch = swap;
            if (mask_charge_smoothing) {
                clear_missing_samples_UniChrom(blur, observed, observed_length,
                                               config.numz, config.intthresh);
            }
        }
#ifdef UNICHROM_PROFILE
        profile_blur += unichrom_profile_time() - regularizer_tick;
        profile_regularizers += unichrom_profile_time() - profile_tick;
        profile_tick = unichrom_profile_time();
#endif
        /* The batched mean blur already masks and sanitizes its output. */
        if (!batched_mean_blur) {
            clear_disallowed_UniChrom(blur, allowed, scan_count, scan_length);
        }
        /* S(H x) = H(S x): convolution is identical for every charge. */
        const float fft_scale = 1.0f / (float)fft_context.normalization;
        project_charges_UniChrom(&fft_context, blur, config.numz, allowed_offsets, allowed_charges);
        extend_scans_UniChrom(&fft_context, fft_context.cropped_work);
#ifdef UNICHROM_PROFILE
        profile_projection += unichrom_profile_time() - profile_tick;
        profile_tick = unichrom_profile_time();
#endif
        execute_convolution_UniChrom(kernel_fft, 0, &fft_context);
        crop_scans_UniChrom(&fft_context);
#ifdef UNICHROM_PROFILE
        profile_forward += unichrom_profile_time() - profile_tick;
        profile_tick = unichrom_profile_time();
#endif
        #pragma omp parallel for schedule(static) if(observed_length >= UNICHROM_OMP_MIN_LENGTH)
        for (int index = 0; index < observed_length; index++) {
            const float denominator = fft_context.cropped_work[index] * fft_scale;
            fft_context.cropped_work[index] =
                denominator > 0 ? observed[index] / denominator : 0;
        }
        center_scans_UniChrom(&fft_context, fft_context.cropped_work);
#ifdef UNICHROM_PROFILE
        profile_ratio += unichrom_profile_time() - profile_tick;
        profile_tick = unichrom_profile_time();
#endif
        execute_convolution_UniChrom(kernel_fft, 1, &fft_context);
        fold_scans_UniChrom(&fft_context);
#ifdef UNICHROM_PROFILE
        profile_adjoint += unichrom_profile_time() - profile_tick;
        profile_tick = unichrom_profile_time();
#endif
        /* H^T(B r) = B(H^T r): share one correction across the charge row. */
        #pragma omp parallel for schedule(static) if(cube_length >= UNICHROM_OMP_MIN_LENGTH)
        for (int index = 0; index < observed_length; index++) {
            const float correction = fft_context.cropped_work[index] * fft_scale *
                                     kernel_fft[0][0] / sensitivity[index];
            float *row = blur + (size_t)index * config.numz;
            if (allowed_offsets != NULL) {
                const int mz = index % mz_count;
                for (int p = allowed_offsets[mz]; p < allowed_offsets[mz + 1]; p++) {
                    const int charge = allowed_charges[p];
                    const float value = row[charge] * correction;
                    row[charge] = isfinite(value) && value >= 0 ? value : 0;
                }
            } else {
                const char *allowed_row = allowed + (size_t)(index % mz_count) * config.numz;
                for (int charge = 0; charge < config.numz; charge++) {
                    const float value = row[charge] * correction;
                    row[charge] = allowed_row[charge] && isfinite(value) && value >= 0 ? value : 0;
                }
            }
        }
#ifdef UNICHROM_PROFILE
        profile_update += unichrom_profile_time() - profile_tick;
        profile_tick = unichrom_profile_time();
#endif

        if (abs(config.numit) < 10 || iteration == 1 || iteration % 10 == 0 ||
            iteration >= 9 * abs(config.numit) / 10) {
            double difference = 0;
            double total = 0;
            #pragma omp parallel for reduction(+:difference,total) schedule(static) if(cube_length >= UNICHROM_OMP_MIN_LENGTH)
            for (int i = 0; i < cube_length; i++) {
                const double delta = (double)blur[i] - oldblur[i];
                difference += delta * delta;
                total += blur[i];
            }
            convergence = total > 0 ? difference / total : INFINITY;
            if (convergence < 0.000001) {
                if (convergence_seen && config.numit > 0) {
                    printf(" converged in %d iterations", iteration + 1);
                    break;
                }
                convergence_seen = 1;
            } else {
                convergence_seen = 0;
            }
            memcpy(oldblur, blur, (size_t)cube_length * sizeof(float));
        }
#ifdef UNICHROM_PROFILE
        profile_convergence += unichrom_profile_time() - profile_tick;
#endif
    }
    printf(" done (metric %.6g)\n", convergence);
#ifdef UNICHROM_PROFILE
    fprintf(stderr, "UniChrom profile iterations          %d\n", iterations_executed);
    fprintf(stderr, "UniChrom profile solve.regularizers %.6f s\n", profile_regularizers);
    fprintf(stderr, "UniChrom profile regularizer.beta   %.6f s\n", profile_beta);
    fprintf(stderr, "UniChrom profile regularizer.point  %.6f s\n", profile_point);
    fprintf(stderr, "UniChrom profile regularizer.suppress %.6f s\n", profile_suppression);
    fprintf(stderr, "UniChrom profile regularizer.blur %.6f s\n", profile_blur);
    fprintf(stderr, "UniChrom profile solve.projection   %.6f s\n", profile_projection);
    fprintf(stderr, "UniChrom profile solve.forward      %.6f s\n", profile_forward);
    fprintf(stderr, "UniChrom profile solve.ratio        %.6f s\n", profile_ratio);
    fprintf(stderr, "UniChrom profile solve.adjoint      %.6f s\n", profile_adjoint);
    fprintf(stderr, "UniChrom profile solve.update       %.6f s\n", profile_update);
    fprintf(stderr, "UniChrom profile solve.convergence  %.6f s\n", profile_convergence);
#endif
    UNICHROM_PROFILE_END(solve);

    float fit_max = 0;
    if (fit_rescale_enabled_UniChrom(&config)) {
        project_charges_UniChrom(&fft_context, blur, config.numz, allowed_offsets, allowed_charges);
        extend_scans_UniChrom(&fft_context, fft_context.cropped_work);
        execute_convolution_UniChrom(kernel_fft, 0, &fft_context);
        crop_scans_UniChrom(&fft_context);
        /* Use the same kernel normalization as the reconvolved output. */
        fit_max = Max(fft_context.cropped_work, observed_length) /
                  (float)fft_context.normalization / kernel_fft[0][0];
    }
    if (config.orbimode == 1) {
        charge_scaling(blur, nztab, scan_count * mz_count, config.numz);
    }
    float *output_cube = blur;
    if (config.rawflag == 0 || config.rawflag == 2) {
        UNICHROM_PROFILE_START(output_fft);
#ifdef UNICHROM_PROFILE
        double profile_output_plan = 0, profile_output_gather = 0;
        double profile_output_transform = 0, profile_output_scatter = 0;
        double profile_output_tick = unichrom_profile_time();
#endif
        normalize_kernel_spectrum(kernel_fft, fft_context.spectrum_length,
                                  kernel_fft[0][0], UNICHROM_OMP_MIN_LENGTH);
        const float scale = 1.0f / (float)fft_context.normalization;
        /* Mass output needs each charge plane, with the mask applied after
         * convolution. Batch contiguous planes so FFTW can transform them in
         * one plan without the cache-unfriendly interleaved stride. */
        const int dimensions[2] = {fft_context.padded_scan_count, mz_count};
        const int spectrum_plane = fft_context.spectrum_length;
        const int real_plane = fft_context.real_length;
        const int batch_size = config.numz < UNICHROM_OUTPUT_BATCH_SIZE ?
            config.numz : UNICHROM_OUTPUT_BATCH_SIZE;
        float *batch_real = fftwf_malloc(
            (size_t)batch_size * real_plane * sizeof(float));
        fftwf_complex *batch_spectrum = fftwf_malloc(
            (size_t)batch_size * spectrum_plane * sizeof(fftwf_complex));
        fftwf_plan batch_forward = NULL;
        fftwf_plan batch_backward = NULL;
        if (batch_real != NULL && batch_spectrum != NULL) {
            plan_batched_real_fft_2d(&batch_forward, &batch_backward, dimensions, batch_size,
                                     batch_real, real_plane, batch_spectrum, spectrum_plane,
                                     FFTW_ESTIMATE);
        }
#ifdef UNICHROM_PROFILE
        profile_output_plan += unichrom_profile_time() - profile_output_tick;
#endif
        if (batch_forward != NULL && batch_backward != NULL) {
            for (int charge_start = 0; charge_start < config.numz; charge_start += batch_size) {
                const int active_charges = config.numz - charge_start < batch_size ?
                    config.numz - charge_start : batch_size;
#ifdef UNICHROM_PROFILE
                profile_output_tick = unichrom_profile_time();
#endif
                #pragma omp parallel for schedule(static) if((int64_t)batch_size * real_plane >= UNICHROM_OMP_MIN_LENGTH)
                for (int slot = 0; slot < batch_size; slot++) {
                    const int charge = charge_start + slot;
                    float *plane = batch_real + (size_t)slot * real_plane;
                    for (int scan = 0; scan < fft_context.padded_scan_count; scan++) {
                        const int source = fft_context.scan_source[scan];
                        for (int mz = 0; mz < mz_count; mz++) {
                            plane[(size_t)scan * mz_count + mz] =
                                charge < config.numz && source >= 0 ?
                                blur[((size_t)source * mz_count + mz) * config.numz + charge] : 0;
                        }
                    }
                }
#ifdef UNICHROM_PROFILE
                profile_output_gather += unichrom_profile_time() - profile_output_tick;
                profile_output_tick = unichrom_profile_time();
#endif
                fftwf_execute(batch_forward);
                #pragma omp parallel for schedule(static) if((int64_t)batch_size * spectrum_plane >= UNICHROM_OMP_MIN_LENGTH)
                for (int slot = 0; slot < batch_size; slot++) {
                    fftwf_complex *plane = batch_spectrum + (size_t)slot * spectrum_plane;
                    for (int i = 0; i < spectrum_plane; i++) {
                        multiply_fft_bin(plane[i], plane[i], kernel_fft[i], 0);
                    }
                }
                fftwf_execute(batch_backward);
#ifdef UNICHROM_PROFILE
                profile_output_transform += unichrom_profile_time() - profile_output_tick;
                profile_output_tick = unichrom_profile_time();
#endif
                /* Give each worker different m/z rows to keep charge writes
                 * together and avoid sharing output cache lines. */
                const int block_size = 1024;
                const int block_count = 1 + (observed_length - 1) / block_size;
                const float *planes = batch_real + (size_t)fft_context.scan_padding * mz_count;
                #pragma omp parallel for schedule(static) if((int64_t)active_charges * observed_length >= UNICHROM_OMP_MIN_LENGTH)
                for (int block = 0; block < block_count; block++) {
                    const int first = block * block_size;
                    const int count = observed_length - first < block_size ?
                        observed_length - first : block_size;
                    for (int i = 0; i < count; i++) {
                        const int index = first + i;
                        float *row = scratch + (size_t)index * config.numz + charge_start;
                        for (int slot = 0; slot < active_charges; slot++) {
                            row[slot] = planes[(size_t)slot * real_plane + index] * scale;
                        }
                    }
                }
#ifdef UNICHROM_PROFILE
                profile_output_scatter += unichrom_profile_time() - profile_output_tick;
#endif
            }
        } else {
            for (int charge = 0; charge < config.numz; charge++) {
#ifdef UNICHROM_PROFILE
                profile_output_tick = unichrom_profile_time();
#endif
                #pragma omp parallel for schedule(static) if(observed_length >= UNICHROM_OMP_MIN_LENGTH)
                for (int index = 0; index < observed_length; index++) {
                    fft_context.cropped_work[index] =
                        blur[(size_t)index * config.numz + charge];
                }
                extend_scans_UniChrom(&fft_context, fft_context.cropped_work);
#ifdef UNICHROM_PROFILE
                profile_output_gather += unichrom_profile_time() - profile_output_tick;
                profile_output_tick = unichrom_profile_time();
#endif
                execute_convolution_UniChrom(kernel_fft, 0, &fft_context);
                crop_scans_UniChrom(&fft_context);
#ifdef UNICHROM_PROFILE
                profile_output_transform += unichrom_profile_time() - profile_output_tick;
                profile_output_tick = unichrom_profile_time();
#endif
                #pragma omp parallel for schedule(static) if(observed_length >= UNICHROM_OMP_MIN_LENGTH)
                for (int index = 0; index < observed_length; index++) {
                    scratch[(size_t)index * config.numz + charge] =
                        fft_context.cropped_work[index] * scale;
                }
#ifdef UNICHROM_PROFILE
                profile_output_scatter += unichrom_profile_time() - profile_output_tick;
#endif
            }
        }
        if (batch_forward != NULL) { fftwf_destroy_plan(batch_forward); }
        if (batch_backward != NULL) { fftwf_destroy_plan(batch_backward); }
        fftwf_free(batch_real);
        fftwf_free(batch_spectrum);
        clear_disallowed_UniChrom(scratch, allowed, scan_count, scan_length);
        if (mask_charge_smoothing) {
            clear_missing_samples_UniChrom(scratch, observed, observed_length,
                                           config.numz, config.intthresh);
        }
        output_cube = scratch;
#ifdef UNICHROM_PROFILE
        fprintf(stderr, "UniChrom profile output.plan       %.6f s\n", profile_output_plan);
        fprintf(stderr, "UniChrom profile output.gather     %.6f s\n", profile_output_gather);
        fprintf(stderr, "UniChrom profile output.transform  %.6f s\n", profile_output_transform);
        fprintf(stderr, "UniChrom profile output.scatter    %.6f s\n", profile_output_scatter);
#endif
        UNICHROM_PROFILE_END(output_fft);
    }
    UNICHROM_PROFILE_START(output_normalize);
    #pragma omp parallel for schedule(static) if(cube_length >= UNICHROM_OMP_MIN_LENGTH)
    for (int scan = 0; scan < scan_count; scan++) {
        if (IsAllZero(observed + (size_t)scan * mz_count, mz_count)) {
            memset(output_cube + (size_t)scan * scan_length, 0, (size_t)scan_length * sizeof(float));
        }
    }
    normalize_output_UniChrom(output_cube, cube_length, data_max, fit_max, config.datanorm);
    ApplyCutoff(output_cube, 0, cube_length);
    UNICHROM_PROFILE_END(output_normalize);
    result = write_outputs_UniChrom(config, output_cube, allowed, allowed_offsets,
                                    allowed_charges, mz_axis, size);

cleanup_processing_UniChrom:
    fftwf_free(kernel_fft);
    FreeIntraDecon(unidec_blur);
    destroy_fft_UniChrom(&fft_context);
#ifdef UNIDEC_USE_FFTW_THREADS
    if (fftw_threads_initialized) { fftwf_cleanup_threads(); }
#endif
#ifdef UNIDEC_USE_MKL
    if (mkl_threads_configured) { mkl_set_num_threads_local(previous_mkl_threads); }
#endif
    fftwf_free(blur); fftwf_free(scratch); fftwf_free(oldblur);
    fftwf_free(sensitivity);
    free(nztab); free(smoothing_sums);
cleanup_inputs_UniChrom:
    free(mz_axis); free(mz_support); fftwf_free(observed);
    free(charge_axis); free(allowed);
    free(allowed_offsets); free(allowed_charges);
cleanup_file_UniChrom:
    if (!mh5closefile(config.file_id) && result == 0) { result = 1; }
    printf("UniChrom finished in %.3f s\n",
           (float)(clock() - starttime) / CLOCKS_PER_SEC);
    UNICHROM_PROFILE_END(total);
    return result;
}
