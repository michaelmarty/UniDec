//
// Created by mm96978 on 7/10/2025.
//

#include "UniDecIM_Main.h"
#include "udcore.h"
#include <limits.h>

typedef struct {
    fftwf_complex *work;
    fftwf_complex *spectrum;
    fftwf_complex *kernel_spectrum;
    fftwf_plan forward;
    fftwf_plan backward;
    int length;
} IMFFTContext;

static void destroy_fft_IM(IMFFTContext *fft)
{
    if (fft->forward != NULL) { fftwf_destroy_plan(fft->forward); }
    if (fft->backward != NULL) { fftwf_destroy_plan(fft->backward); }
    fftwf_free(fft->work);
    fftwf_free(fft->spectrum);
    fftwf_free(fft->kernel_spectrum);
}

static int initialize_fft_IM(IMFFTContext *fft, const int size[2], const float *kernel)
{
    fft->length = size[0] * size[1];
    const size_t bytes = (size_t)fft->length * sizeof(fftwf_complex);
    fft->work = fftwf_malloc(bytes);
    fft->spectrum = fftwf_malloc(bytes);
    fft->kernel_spectrum = fftwf_malloc(bytes);
    if (fft->work == NULL || fft->spectrum == NULL || fft->kernel_spectrum == NULL) { return 0; }

    fft->forward = fftwf_plan_dft_2d(size[0], size[1], fft->work, fft->spectrum, FFTW_FORWARD, FFTW_ESTIMATE);
    fft->backward = fftwf_plan_dft_2d(size[0], size[1], fft->work, fft->spectrum, FFTW_BACKWARD, FFTW_ESTIMATE);
    if (fft->forward == NULL || fft->backward == NULL) { return 0; }

    for (int i = 0; i < fft->length; i++) {
        fft->work[i][0] = kernel[i];
        fft->work[i][1] = 0;
    }
    fftwf_execute(fft->forward);
    memcpy(fft->kernel_spectrum, fft->spectrum, bytes);
    return 1;
}

/* The same plans serve contiguous images and strided charge slices. */
static void convolve_IM(IMFFTContext *fft, float *out, const float *in, const int stride)
{
    const int length = fft->length;
    #pragma omp parallel for schedule(static) if(length >= 32768)
    for (int i = 0; i < length; i++) {
        fft->work[i][0] = in[(size_t)i * stride];
        fft->work[i][1] = 0;
    }
    fftwf_execute(fft->forward);
    #pragma omp parallel for schedule(static) if(length >= 32768)
    for (int i = 0; i < length; i++) {
        multiply_fft_bin(fft->work[i], fft->spectrum[i], fft->kernel_spectrum[i], 0);
    }
    fftwf_execute(fft->backward);
    #pragma omp parallel for schedule(static) if(length >= 32768)
    for (int i = 0; i < length; i++) {
        out[(size_t)i * stride] = fft->spectrum[i][0] / (float)length;
    }
}

static void point_smoothing_IM(const int *size, const float *blur, float *scratch,
                               const int *barr, const int width) {
    const int lengthmz = size[0];
    const int numdt = size[1];
    const int numz = size[2];
    const int initial_high = width + 1 < lengthmz ? width + 1 : lengthmz;
    const float denominator = 1.0f + 2.0f * (float)width;

    #pragma omp parallel for collapse(2) schedule(static)
    for (int dt = 0; dt < numdt; dt++) {
        for (int z = 0; z < numz; z++) {
            // Roundoff from the rolling sum can change the sign of near-zero
            // values and send them down different branches of the log blur.
            double sum = 0;
            for (int mz = 0; mz < initial_high; mz++) {
                sum += blur[index3D(numdt, numz, mz, dt, z)];
            }
            for (int mz = 0; mz < lengthmz; mz++) {
                const int index = index3D(numdt, numz, mz, dt, z);
                scratch[index] = barr[index] == 1 ? (float)(sum / denominator) : blur[index];

                const int remove_index = mz - width;
                if (remove_index >= 0) {
                    sum -= blur[index3D(numdt, numz, remove_index, dt, z)];
                }
                const int add_index = mz + width + 1;
                if (add_index < lengthmz) {
                    sum += blur[index3D(numdt, numz, add_index, dt, z)];
                }
            }
        }
    }
}

int run_unidec_IM(int argc, char *argv[], Config config) {
    const time_t starttime = time(NULL);
    int result = 1;
    IMFFTContext fft = {0};

    printf("Opening File: %s\n", config.infile);
    const int lines = getfilelengthbin(config.infile, sizeof(float), 3);

    printf("config.length of data: %d\n", lines);
    if (lines <= 0 || lines > INT_MAX / 3) {
        fprintf(stderr, "Invalid IM input size: %d points\n", lines);
        return 1;
    }

    int *ztab = NULL, *closemind = NULL,
            *closezind = NULL,
            *closecind = NULL,
            *barr = NULL, *closetab = NULL;
    int size[4] = {0, 0, 0, 0};

    float *mzdat = NULL,
            *dtdat = NULL,
            *dataInt = NULL,
            *mzext = NULL,
            *dtext = NULL,
            *masstab = NULL,
            *ccstab = NULL,
            *blur = NULL,
            *newblur = NULL,
            *peakshape = NULL,
            *denom = NULL,
            *deltas = NULL,
            *testmasses = NULL,
            *testmassvals = NULL,
            *testmassCCSavg = NULL,
            *testmassCCSstd = NULL,
            *testmassZavg = NULL,
            *testmassZstd = NULL;
    float *massaxis = NULL, *massvals = NULL, *ccsaxis = NULL, *ccsvals = NULL, *newgrid = NULL;
    float *massccsgrid = NULL, *masszgrid = NULL, *ccszgrid = NULL;

    //Mass Limit File
    int tmlen = 0;
    if (config.mflag == 1) {
        tmlen = getfilelength(config.mfile);
        if (tmlen <= 0) {
            fprintf(stderr, "IM mass list is empty\n");
            goto cleanup;
        }
        testmasses = calloc(tmlen, sizeof(float));
        testmassvals = calloc(tmlen, sizeof(float));
        testmassCCSavg = calloc(tmlen, sizeof(float));
        testmassCCSstd = calloc(tmlen, sizeof(float));
        testmassZavg = calloc(tmlen, sizeof(float));
        testmassZstd = calloc(tmlen, sizeof(float));
        if (testmasses == NULL || testmassvals == NULL || testmassCCSavg == NULL ||
            testmassCCSstd == NULL || testmassZavg == NULL || testmassZstd == NULL) {
            fprintf(stderr, "Error allocating IM mass list arrays\n");
            goto cleanup;
        }
        readmfile(config.mfile, tmlen, testmasses);
        printf("Read mass file of length: %d\n", tmlen);
    }

    //CCS Constants
    float tempo = 273.15f;
    float ccsconst = 0;
    int ccsconsttype = 0;
    config.temp = config.temp + tempo;
    if (config.press == 0 || config.volt == 0 || config.temp == 0) {
        printf("Either pressure, voltage, or temp is 0. Assuming length is beta (Agilent style)\n");
        if (config.len != 0) {
            ccsconst = 1.0f / config.len;
            ccsconsttype = 1;
        } else {
            fprintf(stderr, "Need length parameter to be set to beta\n");
            goto cleanup;
        }
    } else {
        double pi = 3.14159265359f;
        float po = 760.f;
        double n = 2.6867774E25;
        double kb = 1.3806488E-23;
        double e = 1.60217657E-19;
		// I know this looks weird, but I had issues with single point floads on the b term.
    	// Switched all to double for consistency and precision.
        float a = (po / config.press) * (config.temp / tempo) * (config.volt / powf(config.len, 2));
        double b = e / sqrt(kb * (double) config.temp) / n;
        double c = sqrt(18 * pi) / 16;
        double d = c * b * (double) a * 1E20;
        ccsconst = (float) d; // Convert back to float for consistency
        printf("CCS Const: %.10e\n", ccsconst);
    }

    if (config.twaveflag > 0) { printf("Ridin' the T-Wave!\n"); }
    if (config.twaveflag < 0 || config.twaveflag > 5) {
        fprintf(stderr, "Error: Undefined twaveflag. Value was %d. Aborting.\n", config.twaveflag);
        result = 20;
        goto cleanup;
    }

    //Reading In Data
    mzdat = calloc(lines, sizeof(float));
    dtdat = calloc(lines, sizeof(float));
    dataInt = calloc(lines, sizeof(float));
    if (mzdat == NULL || dtdat == NULL || dataInt == NULL) {
        fprintf(stderr, "Error allocating IM input arrays\n");
        goto cleanup;
    }
    readfile3bin(config.infile, lines, mzdat, dtdat, dataInt);
    if (!ValidateRectangularGrid(mzdat, dtdat, lines, size)) {
        fprintf(stderr, "Invalid IM grid: expected finite, increasing m/z and drift-time axes with identical drift times in every m/z block\n");
        goto cleanup;
    }
    const float data_max = Max(dataInt, lines);
    const int no_signal = data_max == 0 && IsAllZero(dataInt, lines);
    const float beta_factor = data_max > 1 ? data_max : 1;

    //Charge States
    const long long charge_count = (long long)config.endz - config.startz + 1;
    if (charge_count <= 0 || charge_count > INT_MAX / lines) {
        fprintf(stderr, "Invalid IM charge range or grid size\n");
        goto cleanup;
    }
    const int numz = (int)charge_count;
    ztab = calloc(numz, sizeof(int));
    if (ztab == NULL) {
        fprintf(stderr, "Error allocating IM charge states\n");
        goto cleanup;
    }
    for (int i = 0; i < numz; i++) {
        ztab[i] = config.startz + i;
    }

    size[2] = numz;
    const int totlen = lines * numz;
    printf("Dimensions of data: %d mz by %d dt by %d z: %d lines: %d total\n", size[0], size[1], size[2],
           lines, totlen);
    if (totlen > 155E6) { printf("Warning: May exceed system memory capacity\n"); }
    //Extracting mz and dt ranges
    mzext = calloc(size[0], sizeof(float));
    dtext = calloc(size[1], sizeof(float));
    if (mzext == NULL || dtext == NULL) {
        fprintf(stderr, "Error allocating IM grid axes\n");
        goto cleanup;
    }
    PullXY(mzext, dtext, mzdat, dtdat, size);
    float mzranges[4] = {0, 0, 0, 0};
    mzranges[0] = mzext[0];
    mzranges[1] = mzext[size[0] - 1];
    mzranges[2] = dtext[0];
    mzranges[3] = dtext[size[1] - 1];
    printf("MZ Range: %f to %f\n", mzranges[0], mzranges[1]);
    printf("DT Range: %f to %f\n", mzranges[2], mzranges[3]);

    if (!no_signal) {
        peakshape = calloc(lines, sizeof(float));
        if (peakshape == NULL) {
            fprintf(stderr, "Error allocating IM peak shape\n");
            goto cleanup;
        }
        MakeKernel2D(peakshape, size, mzext, dtext, config.mzsig, config.dtsig, config.psfun, 0);
        if (!initialize_fft_IM(&fft, size, peakshape)) {
            fprintf(stderr, "Error creating IM FFT workspace or plans\n");
            goto cleanup;
        }
        free(peakshape);
        peakshape = NULL;
    }
    printf("Peak Shape Set\n");

    //Filling the mass table
    ccstab = calloc(totlen, sizeof(float));
    int l = size[0] * size[2];
    masstab = calloc(l, sizeof(float));
    barr = calloc(totlen, sizeof(int));
    if (ccstab == NULL || masstab == NULL || barr == NULL) {
        fprintf(stderr, "Error allocating IM mass and CCS tables\n");
        goto cleanup;
    }
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < size[0]; i++) {
        for (int j = 0; j < size[2]; j++) {
            masstab[index2D(size[2], i, j)] = calcmass(mzext[i], ztab[j], config.adductmass);
        }
    }
    //Fill CCS table and simultaneously set limit array


#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < size[0]; i++) {
        for (int j = 0; j < size[1]; j++) {
            for (int k = 0; k < size[2]; k++) {
                float tempmass = masstab[index2D(size[2], i, k)];
                float tempccs = 0;
                if (config.twaveflag == 0) {
                    tempccs = calcCCS(masstab[index2D(size[2], i, k)], ztab[k], dtext[j], ccsconst, config.hmass,
                                      config.tnaught, ccsconsttype);
                } else if (config.twaveflag == 1) {
                    tempccs = calcCCSTwaveLog(masstab[index2D(size[2], i, k)], ztab[k], dtext[j], config.tcal1,
                                              config.tcal2, config.hmass, config.edc);
                } else if (config.twaveflag == 2) {
                    tempccs = calcCCSTwaveLinear(masstab[index2D(size[2], i, k)], ztab[k], dtext[j], config.tcal1,
                                                 config.tcal2, config.hmass, config.edc);
                } else if (config.twaveflag == 3) {
                    tempccs = calcCCSTwavePower(masstab[index2D(size[2], i, k)], ztab[k], dtext[j], config.tcal1,
                                                config.tcal2, config.hmass, config.edc);
                } else if (config.twaveflag == 4) {
                    tempccs = calcCCSSLIMpoly2(masstab[index2D(size[2], i, k)], ztab[k], dtext[j], config.tcal1,
                                               config.tcal2, config.tcal3, config.hmass, config.edc);
                } else if (config.twaveflag == 5) {
                    tempccs = calcCCSSLIMpoly3(masstab[index2D(size[2], i, k)], ztab[k], dtext[j], config.tcal1,
                                               config.tcal2, config.tcal3, config.tcal4, config.hmass, config.edc);
                }
                ccstab[index3D(size[1], size[2], i, j, k)] = tempccs;
                float zlimit = nativecharge(tempmass, 0);
                float climit = nativeCCS(tempmass, 0, config.hmass);
                if (tempmass < config.massub && tempmass > config.masslb && tempccs < config.ccsub && tempccs > config.
                    ccslb && (float) ztab[k] < zlimit + config.nativezub && (float) ztab[k] > zlimit + config.nativezlb
                    && tempccs < climit + config.nativeccsub && tempccs > climit + config.nativeccslb) {
                    if (config.mflag == 1) {
                        float testmassclose = nearfastval(testmasses, tempmass, tmlen);
                        if (fabsf(testmassclose - tempmass) <= config.mtabsig) {
                            barr[index3D(size[1], size[2], i, j, k)] = 1;
                        } else { barr[index3D(size[1], size[2], i, j, k)] = 0; }
                    } else {
                        barr[index3D(size[1], size[2], i, j, k)] = 1;
                    }
                } else {
                    barr[index3D(size[1], size[2], i, j, k)] = 0;
                }
            }
        }
    }

    if (config.manualflag == 1) {
        ManualAssign_IM(config.manualfile, size, mzdat, dtdat, ztab, barr);
    }


    //Working out the Blur
    const double max_width = (INT_MAX - 1) / 2;
    if (!(config.msig > -1 && config.msig <= max_width &&
          config.zsig > -1 && config.zsig <= max_width &&
          config.csig >= (double)INT_MIN && config.csig <= max_width)) {
        fprintf(stderr, "Invalid IM blur widths\n");
        goto cleanup;
    }
    const int mlength = 2 * (int)config.msig + 1;
    const int zlength = 2 * (int)config.zsig + 1;
    const int clength = config.csig < 0 ? 1 : 2 * (int)config.csig + 1;
    const int max_neighbors = INT_MAX / totlen;
    if (mlength > max_neighbors / zlength / clength) {
        fprintf(stderr, "IM blur grid exceeds the supported size\n");
        goto cleanup;
    }
    const int numclose = mlength * zlength * clength;
    size[3] = numclose;
    closemind = calloc(numclose, sizeof(int));
    closezind = calloc(numclose, sizeof(int));
    closecind = calloc(numclose, sizeof(int));
    closetab = calloc(numclose * totlen, sizeof(int));
    if (closemind == NULL || closezind == NULL || closecind == NULL || closetab == NULL) {
        fprintf(stderr, "Error allocating IM blur neighbors\n");
        goto cleanup;
    }

#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < mlength; i++) {
        for (int j = 0; j < zlength; j++) {
            for (int k = 0; k < clength; k++) {
                int index = index3D(zlength, clength, i, j, k);
                closemind[index] = (int) config.msig - i;
                closezind[index] = (int) config.zsig - j;
                closecind[index] = (int) config.csig - k;
                //printf("m z c: %d %d %d %d\n",index,config.msig-i,config.zsig-j,config.csig-k);
            }
        }
    }


    printf("Number of Blurs: %d\n", numclose);


#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < size[0]; i++) {
        for (int j = 0; j < size[1]; j++) {
            for (int k = 0; k < size[2]; k++) {
                for (int n = 0; n < size[3]; n++) {
                    float ccspt = ccstab[index3D(size[1], size[2], i, j, k)];
                    ccspt = ccspt + (float) closecind[n] * config.ccsbins;
                    int indz = k + closezind[n];
                    int indm = 0;
                    int indc = 0;
                    int badflag = 0;
                    if (indz < 0 || indz >= numz) { badflag = 1; } else {
                        float point = calcmz(masstab[index2D(size[2], i, k)] + (float) closemind[n] * config.molig,
                                             ztab[k] + closezind[n], config.adductmass);
                        if (point < mzranges[0] || point > mzranges[1]) { badflag = 1; } else {
                            float point2 = 0;
                            indm = nearfast(mzext, point, size[0]);
                            if (config.twaveflag ==
                                0) {
                                point2 =
                                        calcDt(point, ztab[k] + closezind[n], ccspt, ccsconst, config.hmass, config.tnaught,
                                               ccsconsttype);
                            } else if (config.twaveflag ==
                                       1) {
                                point2 =
                                        calcDtTwaveLog(point, ztab[k] + closezind[n], ccspt, config.tcal1, config.tcal2,
                                                       config.hmass, config.edc);
                            } else if (config.twaveflag ==
                                       2) {
                                point2 =
                                        calcDtTwaveLinear(point, ztab[k] + closezind[n], ccspt, config.tcal1,
                                                          config.tcal2, config.hmass, config.edc);
                            } else if (config.twaveflag ==
                                       3) {
                                point2 =
                                        calcDtTwavePower(point, ztab[k] + closezind[n], ccspt, config.tcal1,
                                                         config.tcal2, config.hmass, config.edc);
                            } else if (config.twaveflag == 4) {
                                point2 = calcDtSLIMpoly2(point, ztab[k] + closezind[n], ccspt, config.tcal1,
                                                         config.tcal2, config.tcal3, config.hmass, config.edc);
                            } else if (config.twaveflag == 5) {
                                point2 = calcDtSLIMpoly3(point, ztab[k] + closezind[n], ccspt, config.tcal1,
                                                         config.tcal2, config.tcal3, config.tcal4, config.hmass,
                                                         config.edc);
                            }
                            if ((point2 < mzranges[2] || point2 > mzranges[3]) && config.csig >=
                                0) { badflag = 1; } else {
                                // printf("Point2: %f\n", point2);
                                if (point2 > 0) { indc = nearfast(dtext, point2, size[1]); } else { badflag = 1; }
                            }
                        }
                    }
                    int index;
                    if (badflag == 1) { index = -1; } else { index = index3D(size[1], size[2], indm, indc, indz); }
                    int index2 = index4D(size, i, j, k, n);
                    closetab[index2] = index;
                }
            }
        }
    }
    printf("Finished Blur\n");


    //Setting Up the Iteration
    blur = calloc(totlen, sizeof(float));
    newblur = calloc(totlen, sizeof(float));
    denom = calloc(lines, sizeof(float));
    deltas = calloc(lines, sizeof(float));
    if (blur == NULL || newblur == NULL || denom == NULL || deltas == NULL) {
        fprintf(stderr, "Error allocating IM iteration arrays\n");
        goto cleanup;
    }
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < size[0]; i++) {
        for (int j = 0; j < size[1]; j++) {
            for (int k = 0; k < size[2]; k++) {
                blur[index3D(size[1], size[2], i, j, k)] = dataInt[index2D(size[1], i, j)];
            }
        }
    }

    if (config.intthresh > 0) { KillB_IM(dataInt, barr, size, config.intthresh); }

    printf("Iterating: \n");

    //Iterating
    for (int m = 0; !no_signal && m < config.numit; m++) {
        if (config.beta > 0 && m > 0) {
            softargmax(blur, size[0] * size[1], size[2], config.beta / beta_factor);
        }
        if (config.psig >= 1 && m > 0) {
            point_smoothing_IM(size, blur, newblur, barr, abs((int)config.psig));
            float *swap = blur;
            blur = newblur;
            newblur = swap;
        }
        if (m > config.suppression_startit &&
            (config.suppression_satellite > 0 || config.suppression_harmonic > 0 ||
             config.suppression_topn > 0 || config.suppression_topx > 0)) {
            apply_suppressions(blur, newblur, size[0] * size[1], size[2],
                               config.suppression_satellite, config.suppression_harmonic, ztab,
                               config.suppression_topn, config.suppression_topx,
                               config.suppression_percent);
        }
        blur_it_IM(size, blur, newblur, closetab, barr, config.csig);

        sumdeltas(size, deltas, newblur);
        convolve_IM(&fft, denom, deltas, 1);
        bayes(size, denom, blur, newblur, dataInt, barr);
        if (config.numit < 10) { printf("Iteration: %d\n", m); } else {
            if (m % (config.numit / 10) == 0) { printf("Iteration: %d\n", m); }
        }
        //printf("Iteration: %d\n",m);
    }

    //Writing outputs

    float error = NAN;
    if (!no_signal) {
        sumdeltas(size, deltas, blur);
        convolve_IM(&fft, denom, deltas, 1);
        const float denommax = Max(denom, lines);
        if (data_max != 0) { Normalize(lines, dataInt, data_max); }
        if (denommax != 0) { Normalize(lines, denom, denommax); }
        ApplyCutoff(denom, 0, lines);
        error = errfun(lines, dataInt, denom);

        printf("Convolving...");
        for (int charge = 0; charge < numz; charge++) {
            convolve_IM(&fft, newblur + charge, blur + charge, numz);
        }
        printf("Done\n");
    }

    //Get Max and Min mass and ccs values
    float ranges[4] = {0, 0, 0, 0};
    ranges[0] = config.masslb;
    ranges[1] = config.massub;
    ranges[2] = config.ccslb;
    ranges[3] = config.ccsub;
    if (config.fixedmassaxis == 0) {
        if (no_signal) {
            // An adaptive axis has no measured bounds when there is no signal.
            ranges[1] = ranges[0];
            ranges[3] = ranges[2];
        } else {
            getranges(size, newblur, masstab, ccstab, ranges, barr);
        }
    }
    printf("Mass Range: %f to %f  Mass Bins: %f Da\n", ranges[0], ranges[1], config.massbins);
    printf("CCS Range: %f to %f CCS Bins: %f\n", ranges[2], ranges[3], config.ccsbins);

    const float mass_steps = (ranges[1] - ranges[0]) / config.massbins;
    const float ccs_steps = (ranges[3] - ranges[2]) / config.ccsbins;
    if (!(isfinite(config.massbins) && config.massbins > 0 &&
          isfinite(config.ccsbins) && config.ccsbins > 0 &&
          mass_steps >= 0 && (double)mass_steps < INT_MAX &&
          ccs_steps >= 0 && (double)ccs_steps < INT_MAX)) {
        fprintf(stderr, "Invalid IM mass or CCS output axis\n");
        goto cleanup;
    }
    const int maaxle = 1 + (int)mass_steps;
    const int ccaxle = 1 + (int)ccs_steps;
    if (maaxle > INT_MAX / numz / ccaxle) {
        fprintf(stderr, "IM output grid exceeds the supported size\n");
        goto cleanup;
    }
    const int newsize[3] = {maaxle, ccaxle, numz};
    const int lnew = maaxle * ccaxle * numz;
    printf("Dimensions of Output: %d m by %d ccs by %d z: %d total\n", newsize[0], newsize[1], newsize[2],
           lnew);
    if ((size_t)lnew > 2000000 / sizeof(float)) {
        printf("Warning: May exceed system memory capacity");
    }

    massaxis = calloc(maaxle, sizeof(float));
    massvals = calloc(maaxle, sizeof(float));
    ccsaxis = calloc(ccaxle, sizeof(float));
    ccsvals = calloc(ccaxle, sizeof(float));
    newgrid = calloc(lnew, sizeof(float));
    if (massaxis == NULL || massvals == NULL || ccsaxis == NULL || ccsvals == NULL || newgrid == NULL) {
        fprintf(stderr, "Error allocating IM output axes and grid\n");
        goto cleanup;
    }
    const int l1 = maaxle * ccaxle;
    const int l2 = maaxle * numz;
    const int l3 = ccaxle * numz;
    massccsgrid = calloc(l1, sizeof(float));
    masszgrid = calloc(l2, sizeof(float));
    ccszgrid = calloc(l3, sizeof(float));
    if (massccsgrid == NULL || masszgrid == NULL || ccszgrid == NULL) {
        fprintf(stderr, "Error allocating IM output projections\n");
        goto cleanup;
    }
    if (!write1D(config.outfile, "fitdat", denom, lines)) { goto cleanup; }
    makeaxis(massaxis, maaxle, ranges[0], config.massbins);
    makeaxis(ccsaxis, ccaxle, ranges[2], config.ccsbins);

    //Transform the Grid config.to Mass CCS space
    // There is no interpolation neighborhood along a singleton input axis.
    const int integrate = config.poolflag == 0 || size[0] == 1 || size[1] == 1;
    if (!no_signal && integrate) {
        //#pragma omp parallel for private (i,j,k,tempmass,tempccs,indm,indc), schedule(dynamic)
        for (int i = 0; i < size[0]; i++) {
            for (int j = 0; j < size[1]; j++) {
                for (int k = 0; k < size[2]; k++) {
                    float tempmass = masstab[index2D(size[2], i, k)];
                    float tempccs = ccstab[index3D(size[1], size[2], i, j, k)];
                    if (tempmass > massaxis[0] && tempmass < massaxis[newsize[0] - 1] && tempccs > ccsaxis[0] && tempccs
                        < ccsaxis[newsize[1] - 1]) {
                        int indm = nearfast(massaxis, tempmass, newsize[0]);
                        int indc = nearfast(ccsaxis, tempccs, newsize[1]);

                        float val;
                        if (config.rawflag == 0) {
                            val = newblur[index3D(size[1], size[2], i, j, k)];
                        } else { val = blur[index3D(size[1], size[2], i, j, k)]; }

                        int indm2;
                        int indc2;
                        if (massaxis[indm] < tempmass) { indm2 = indm + 1; } else { indm2 = indm - 1; }
                        if (ccsaxis[indc] < tempccs) { indc2 = indc + 1; } else { indc2 = indc - 1; }
                        if (indm2 >= 0 && indm2 < maaxle && indc2 >= 0 && indc2 < ccaxle) {
                            float interposm = LinearInterpolatePosition(massaxis[indm], massaxis[indm2], tempmass);
                            float interposc = LinearInterpolatePosition(ccsaxis[indc], ccsaxis[indc2], tempccs);
                            float val1 = (1 - interposm) * (1 - interposc) * val;
                            float val2 = (1 - interposm) * (interposc) * val;
                            float val3 = (interposm) * (1 - interposc) * val;
                            float val4 = (interposm) * (interposc) * val;
                            newgrid[index3D(newsize[1], newsize[2], indm, indc, k)] += val1;
                            newgrid[index3D(newsize[1], newsize[2], indm, indc2, k)] += val2;
                            newgrid[index3D(newsize[1], newsize[2], indm2, indc, k)] += val3;
                            newgrid[index3D(newsize[1], newsize[2], indm2, indc2, k)] += val4;
                        }
                    }
                }
            }
        }
        printf("Tranformed m/z and dt to mass and ccs by Integration\n");
    } else if (!no_signal) {
        // #pragma omp parallel for private (i,j,k,tempmass,tempccs,indm,indc), schedule(dynamic)
        for (int i = 0; i < newsize[0]; i++) {
            for (int j = 0; j < newsize[1]; j++) {
                for (int k = 0; k < newsize[2]; k++) {
                    float tempmass = massaxis[i];
                    float tempmz = calcmz(tempmass, ztab[k], config.adductmass);
                    float tempccs = ccsaxis[j];
                    float tempdt = 0, endval = 0;

                    if (config.twaveflag ==
                        0) {
                        tempdt = calcDt(tempmass, ztab[k], tempccs, ccsconst, config.hmass, config.tnaught, ccsconsttype);
                    } else if (config.twaveflag ==
                               1) {
                        tempdt =
                                calcDtTwaveLog(tempmass, ztab[k], tempccs, config.tcal1, config.tcal2, config.hmass,
                                               config.edc);
                    } else if (config.twaveflag ==
                               2) {
                        tempdt =
                                calcDtTwaveLinear(tempmass, ztab[k], tempccs, config.tcal1, config.tcal2, config.hmass,
                                                  config.edc);
                    } else if (config.twaveflag ==
                               3) {
                        tempdt = calcDtTwavePower(tempmass, ztab[k], tempccs, config.tcal1, config.tcal2, config.hmass,
                                                  config.edc);
                    } else if (config.twaveflag == 4) {
                        tempdt = calcDtSLIMpoly2(tempmass, ztab[k], tempccs, config.tcal1, config.tcal2, config.tcal3,
                                                 config.hmass, config.edc);
                    } else if (config.twaveflag == 5) {
                        tempdt = calcDtSLIMpoly3(tempmass, ztab[k], tempccs, config.tcal1, config.tcal2, config.tcal3,
                                                 config.tcal4, config.hmass, config.edc);
                    }

                    if (tempmz > mzext[1] && tempmz < mzext[size[0] - 2] && tempdt > dtext[1] && tempdt < dtext[
                            size[1] - 2]) {
                        int indm = nearfast(mzext, tempmz, size[0]);
                        int indc = nearfast(dtext, tempdt, size[1]);
                        // printf("indm: %d indc: %d k: %d tempmass: %f tempmz: %f\n", indm, indc, k, tempmass, tempmz);
                        endval = bicubicinterpolation(size, indm, indc, k, mzext, dtext, tempmz, tempdt, config.rawflag,
                                                      newblur, blur); //bicubic interpolation
                        //endval=bilinearinterpolation(size,indm,indc,k,mzext,dtext,tempmz,tempdt,config.rawflag,newblur,blur);//bilinear interpolation
                        //endval=newblur[index3D(size[1],size[2],indm,indc,k)]; //(Nearest Neighbor)
                    }
                    newgrid[index3D(newsize[1], newsize[2], i, j, k)] = endval;
                }
            }
        }
        printf("Transformed m/z and dt to mass and ccs by Interpolation\n");
    }
    //Sum all config.to mass axis
    Sum1D(newsize, massvals, newgrid, 0);
    Sum1D(newsize, ccsvals, newgrid, 1);
    char *suffixmass = "mass";
    if (!write2D(config.outfile, suffixmass, massaxis, massvals, maaxle)) { goto cleanup; }
    char *suffixccs = "ccs";
    if (!write2D(config.outfile, suffixccs, ccsaxis, ccsvals, ccaxle)) { goto cleanup; }

    //Sum across charge and CCS
    Sum2D(newsize, massccsgrid, newgrid, 2);
    Sum2D(newsize, masszgrid, newgrid, 1);
    Sum2D(newsize, ccszgrid, newgrid, 0);
    char *suffix3 = "massccs";
    if (!write1D(config.outfile, suffix3, massccsgrid, l1)) { goto cleanup; }
    char *suffix4 = "massgrid";
    if (!write1D(config.outfile, suffix4, masszgrid, l2)) { goto cleanup; }
    char *suffix6 = "ccsz";
    if (!write1D(config.outfile, suffix6, ccszgrid, l3)) { goto cleanup; }

    if (config.mflag == 1) {
        if (!no_signal) {
            MFileInt(tmlen, massaxis, massvals, testmasses, testmassvals, maaxle);
            MFileCCS(tmlen, massaxis, ccsaxis, massccsgrid, testmasses, testmassCCSavg, testmassCCSstd, maaxle, ccaxle);
            MFileZ(tmlen, massaxis, ztab, masszgrid, testmasses, testmassZavg, testmassZstd, maaxle, numz);
        }
        char *suffixmfileint = "mfileresults";
        if (!writemfileres(config.outfile, suffixmfileint, testmasses, testmassvals, testmassCCSavg, testmassCCSstd,
                      testmassZavg, testmassZstd, tmlen)) { goto cleanup; }
    }

    //Write out specific charge slices
    char *suffix5 = "zout";
    if (config.zout > 0) {
        if (!writezslice(newsize, config.outfile, suffix5, ztab, newgrid, nearint(ztab, config.zout, numz))) { goto cleanup; }
    }
    if (config.zout < 0) {
        for (int k = 0; k < numz; k++) {
            if (!writezslice(newsize, config.outfile, suffix5, ztab, newgrid, k)) { goto cleanup; }
        }
    }
    char *suffixgrid = "mzgrid";
    if (!write1D(config.outfile, suffixgrid, newblur, totlen)) { goto cleanup; }

    char outstring[510];
    char *suffixerr = "error";
    sprintf(outstring, "%s%s%s.txt", config.outfile, output_suffix(config.outfile, "_"), suffixerr);
    FILE *out_ptrIM = fopen(outstring, "w");
    if (out_ptrIM == NULL) {
        fprintf(stderr, "Error Opening %s\n", outstring);
        goto cleanup;
    }
    const int write_failed = (isnan(error) ? fputs("error nan\n", out_ptrIM) :
                              fprintf(out_ptrIM, "error %f\n", error)) < 0;
    if (!finish_output_file(out_ptrIM, outstring, write_failed)) { goto cleanup; }
    printf("File written to: %s\n", outstring);


    printf("\nR Squared: %f\n", error);
    result = no_signal ? UNIDEC_EXIT_NO_SIGNAL : 0;
    if (no_signal) {
        fprintf(stderr, "Input intensities are all zero. Wrote blank spectrum outputs.\n");
    }

cleanup:
    destroy_fft_IM(&fft);
    free(massaxis);
    free(massvals);
    free(ccsaxis);
    free(ccsvals);
    free(newgrid);
    free(barr);
    free(mzdat);
    free(dtdat);
    free(dataInt);
    free(ccstab);
    free(ztab);
    free(masstab);
    free(blur);
    free(newblur);
    free(peakshape);
    free(denom);
    free(deltas);
    free(mzext);
    free(dtext);
    free(closemind);
    free(closezind);
    free(closecind);
    free(closetab);
    free(testmasses);
    free(testmassvals);
    free(testmassCCSavg);
    free(testmassCCSstd);
    free(testmassZavg);
    free(testmassZstd);
    free(massccsgrid);
    free(masszgrid);
    free(ccszgrid);
    if (result == 0 || result == UNIDEC_EXIT_NO_SIGNAL) {
        printf("\nDone in %ds!\n", (int) difftime(time(NULL), starttime));
    }
    return result;
}
