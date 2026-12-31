//
// Created by mm96978 on 7/7/2025.
//

#include "udcore.h"
#include "udfastmath.h"

#include <float.h>
#include <limits.h>
#ifdef _OPENMP
#include <omp.h>
#endif


//..........
//
// Blur Functions
//
//............

// Unused. Commented out in case it is needed again.
// void check_ratios(const Config config, const Input inp, char * barr, const int numclose,
//               const int *__restrict closeind,
//               const float *__restrict blur) {
//     const int lengthmz = config.lengthmz;
//     const int numz = config.numz;
//     const float minratio = config.minratio;
//     if (minratio <= 0) { return; }
//
//     #pragma omp parallel for schedule(auto)
//     for (int i = 0; i < lengthmz * numz; i++) {
//         if (barr[i] == 1) {
//             int goodsigfound=0;
//             const float mzsig = inp.fwhmlist[i%lengthmz];
//             const float siglb = mzsig * minratio;
//             const float sigub = mzsig / minratio;
//             for (int k = 0; k < numclose; k++) {
//                 const int newindex = closeind[index2D(numclose, i, k)];
//                 if (newindex != -1 && newindex != i) {
//                     const float tempsig = inp.fwhmlist[newindex % lengthmz];
//                     if (tempsig >= siglb && tempsig <= sigub) {
//                         goodsigfound = 1;
//                         break;
//                     }
//                 }
//             }
//             if (goodsigfound == 0) {
//                 barr[i] = 0;
//             }
//         }
//     }
// }

// Unused. Commented out in case it is needed again.
// void adjust_ratios(const Config config, char * barr, const int numclose,
//               const int * closeind,
//               float * blur) {
//     const int lengthmz = config.lengthmz;
//     const int numz = config.numz;
//     const float minratio = config.minratio;
//     if (minratio <= 0) { return; }
//
//     // Later cells use the adjusted values of earlier neighbors.
//     for (int i = 0; i < lengthmz * numz; i++) {
//         if (barr[i] == 1) {
//             const float peak = blur[i];
//             const float lowerbound = peak * minratio;
//             const float upperbound = peak / minratio;
//             int goodfound = 0;
//             if (peak == 0) {
//                 barr[i] = 0;
//                 continue;
//             }
//             for (int k = 0; k < numclose; k++) {
//                 const int newindex = closeind[index2D(numclose, i, k)];
//                 if (newindex != -1 && newindex != i) {
//                     const float temp = blur[newindex];
//                     if (temp >= lowerbound && temp <= upperbound) {
//                         goodfound = 1;
//                         break;
//                     }
//                 }
//             }
//             if (goodfound == 0) {
//                 blur[i] *= minratio;
//             }
//         }
//     }
// }


void ApplyBlur(const Config *config, const IntraDecon *intra, float *output, const float *input) {
	if (config->zsig >= 0 && config->msig >= 0) {
		blur_it_mean(intra, output, input, config->zerolog);
	}
	else if (config->zsig > 0 && config->msig < 0)
	{
		blur_it_hybrid1(intra, intra->ln / config->numz, config->numz, output, input, config->zerolog);
	}
	else if (config->zsig < 0 && config->msig > 0)
	{
		blur_it_hybrid2(intra, intra->ln / config->numz, config->numz, output, input, config->zerolog);
	}
	else {
		blur_it(intra, output, input);
	}
}

//Convolution of neighborhood function with gaussian filter.
void blur_it(const IntraDecon *intra, float * newblur, const float * blur) {
    if (intra->numclose == 1) {
        const size_t len = (size_t) intra->ln * sizeof(float);
        memcpy(newblur, blur, len);
    } else {
        #pragma omp parallel for schedule(auto)
        for (int i = 0; i < intra->ln; i++) {
            float temp = 0;
            if (intra->barr[i] == 1) {
                const size_t row_start = (size_t) i * intra->numclose;
                const int *indices = intra->closeind + row_start;
                const float *weights = intra->closearray + row_start;
                for (int k = 0; k < intra->numclose; k++) {
                    const int neighbor = indices[k];
                    if (neighbor != -1) {
                        temp += weights[k] * blur[neighbor];
                    }
                }
            }
            newblur[i] = temp;
        }
    }
}

// The mean of the logs does not depend on their base, so the mean blur works in base 2.
enum { MEAN_BLUR_BLOCK = 256 };

static void mean_blur_logs(float *logs, const float *blur, const int length) {
    int any = 0;
    for (int i = 0; i < length; i++) { any |= blur[i] > 0; }
    if (!any) {
        for (int i = 0; i < length; i++) { logs[i] = -INFINITY; }
        return;
    }
    #pragma omp simd
    for (int i = 0; i < length; i++) { logs[i] = ud_log2(blur[i]); }
}

// PrepareBlur() gives missing neighbors a -INFINITY weight, so a missing
// neighbor and a zero intensity both select the floor value.
static void mean_blur_cells(const IntraDecon *intra, float *output, const float *logs,
                            const int first, const int length, const float floor_log2) {
    const int numclose = intra->numclose;
    const float scale = 1.0f / (float) numclose;
    const char *mask = intra->barr + first;
    float means[MEAN_BLUR_BLOCK];

    if (memchr(mask, 1, (size_t) length) == NULL) {
        memset(output, 0, (size_t) length * sizeof(float));
        return;
    }
    for (int i = 0; i < length; i++) {
        if (mask[i] != 1) {
            means[i] = -INFINITY;
            continue;
        }
        const size_t row = (size_t) (first + i) * numclose;
        const int *indices = intra->closeind + row;
        const float *weights = intra->closearray + row;
        float sum = 0;
        for (int k = 0; k < numclose; k++) {
            const float term = logs[indices[k]] + weights[k];
            sum += term > -INFINITY ? term : floor_log2;
        }
        means[i] = sum * scale;
    }
    #pragma omp simd
    for (int i = 0; i < length; i++) { output[i] = ud_exp2(means[i]); }
}

//Charge state smooth using a mean filter of the log
void blur_it_mean(const IntraDecon *intra, float * newblur, const float * blur, const float zerolog) {
    if (intra->numclose == 1) {
        const size_t len = (size_t) intra->ln * sizeof(float);
        memcpy(newblur, blur, len);
    } else {
        const float floor_log2 = zerolog * UD_LOG2E;
        const int ln = intra->ln;
        #pragma omp parallel for schedule(auto)
        for (int first = 0; first < ln; first += MEAN_BLUR_BLOCK) {
            const int length = ln - first < MEAN_BLUR_BLOCK ? ln - first : MEAN_BLUR_BLOCK;
            mean_blur_logs(intra->log_blur + first, blur + first, length);
        }
        #pragma omp parallel for schedule(auto)
        for (int first = 0; first < ln; first += MEAN_BLUR_BLOCK) {
            const int length = ln - first < MEAN_BLUR_BLOCK ? ln - first : MEAN_BLUR_BLOCK;
            mean_blur_cells(intra, newblur + first, intra->log_blur, first, length, floor_log2);
        }
    }
}

// Shared-grid mean blur for several scans, using the same cell operations as blur_it_mean.
void blur_it_mean_three_batches(const IntraDecon *intra, float *output, const float *input,
                                const int batch_count, const float zerolog)
{
    const float floor_log2 = zerolog * UD_LOG2E;
    const int ln = intra->ln;

    // Each worker completes a scan before reusing its private log buffer.
    #pragma omp parallel for schedule(static)
    for (int batch = 0; batch < batch_count; batch++) {
        const size_t offset = (size_t)batch * ln;
        int worker = 0;
#ifdef _OPENMP
        worker = omp_get_thread_num();
#endif
        float *logs = intra->log_blur + (size_t)worker * (ln + 1);
        logs[ln] = -INFINITY;
        mean_blur_logs(logs, input + offset, ln);
        for (int first = 0; first < ln; first += MEAN_BLUR_BLOCK) {
            const int length = ln - first < MEAN_BLUR_BLOCK ? ln - first : MEAN_BLUR_BLOCK;
            mean_blur_cells(intra, output + offset + first, logs, first, length, floor_log2);
        }
    }
}


//Convolution of neighborhood function with gaussian filter.
void blur_it_hybrid1(const IntraDecon *intra, const int lengthmz, const int numz, float * newblur, const float * blur,
                     const float zerolog) {
    if (intra->numclose == 1) {
        const size_t len = (size_t) lengthmz * numz * sizeof(float);
        memcpy(newblur, blur, len);
    } else {
        const float floor_log2 = zerolog * UD_LOG2E;
        #pragma omp parallel for schedule(auto)
        for (int i = 0; i < lengthmz; i++) {
            for (int j = 0; j < numz; j++) {
                const int grid_index = index2D(numz, i, j);
                float temp = 0;
                if (intra->barr[grid_index] == 1) {
                    const size_t row_start = (size_t) grid_index * intra->numclose;
                    const int *indices = intra->closeind + row_start;
                    const float *weights = intra->closearray + row_start;
                    for (int n = 0; n < intra->mlength; n++) {
                        float temp2 = 0;
                        for (int k = 0; k < intra->zlength; k++) {
                            const int neighbor_offset = k * intra->mlength + n;
                            const int neighbor = indices[neighbor_offset];
                            float temp3 = 0;
                            if (neighbor != -1) {
                                temp3 = blur[neighbor] * weights[neighbor_offset];
                            }
                            const float term = ud_log2(temp3);
                            temp2 += term > -INFINITY ? term : floor_log2;
                        }
                        temp += ud_exp2(temp2 / (float) intra->zlength) * intra->mdist[n];
                    }
                }
                newblur[grid_index] = temp;
            }
        }
    }
}


//Convolution of neighborhood function with gaussian filter.
void blur_it_hybrid2(const IntraDecon *intra, const int lengthmz, const int numz, float * newblur, const float * blur,
                     const float zerolog) {

    if (intra->numclose == 1) {
        const size_t len = (size_t) lengthmz * numz * sizeof(float);
        memcpy(newblur, blur, len);
    } else {
        const float floor_log2 = zerolog * UD_LOG2E;
        #pragma omp parallel for schedule(auto)
        for (int i = 0; i < lengthmz; i++) {
            for (int j = 0; j < numz; j++) {
                const int grid_index = index2D(numz, i, j);
                float temp = 0;
                if (intra->barr[grid_index] == 1) {
                    const size_t row_start = (size_t) grid_index * intra->numclose;
                    const int *indices = intra->closeind + row_start;
                    const float *weights = intra->closearray + row_start;
                    for (int n = 0; n < intra->mlength; n++) {
                        float temp2 = 0;
                        for (int k = 0; k < intra->zlength; k++) {
                            const int neighbor_offset = k * intra->mlength + n;
                            const int neighbor = indices[neighbor_offset];
                            if (neighbor != -1) {
                                temp2 += blur[neighbor] * intra->zdist[k] * weights[neighbor_offset];
                            }
                        }
                        const float term = ud_log2(temp2);
                        temp += term > -INFINITY ? term : floor_log2;
                    }
                    temp = ud_exp2(temp / (float) intra->mlength);
                }
                newblur[grid_index] = temp;
            }
        }
    }
}



void blur_baseline(float *baseline, const int lengthmz, const float *dataMZ, const float mzsig, const int mult,
                   const int filterwidth) {
    if (lengthmz <= 1) { return; }
    const size_t size = (size_t) lengthmz * sizeof(float);
    float *temp = malloc(size);
    if (temp == NULL || baseline == NULL || dataMZ == NULL) {
        UD_EPRINTF("Error allocating memory for temp in blur_baseline.\n");
        UD_EXIT(11);
    }
    memcpy(temp, baseline, size);

    const long long period = 2LL * lengthmz;
    #pragma omp parallel
    {
        int stride = mult < 0 ? 1 : mult;
        #pragma omp for schedule(static)
        for (int i = 0; i < lengthmz; i++) {
            if (mult == 0) {
                int pos = i > 0 ? i : 1;
                float mzdiff = dataMZ[pos] - dataMZ[pos - 1];
                // Seed each chunk with the stride that the serial scan would carry in.
                if (stride == 0) {
                    while (pos > 1 && !(mzdiff > 0)) {
                        --pos;
                        mzdiff = dataMZ[pos] - dataMZ[pos - 1];
                    }
                    stride = 1;
                }
                if (mzdiff > 0) {
                    const float steps = 2 * mzsig / mzdiff;
                    stride = steps >= (float) INT_MAX ? INT_MAX : steps > 1 ? (int) steps : 1;
                }
            }

            float val = 0;
            for (int j = -filterwidth; j < filterwidth; j++) {
                long long k = i + j * (long long) stride;
                if (k < 0) { k = -k; }
                if (k >= lengthmz) {
                    k %= period;
                    if (k > lengthmz) { k = period - k; }
                    if (k == lengthmz) { --k; }
                }
                val += temp[k];
            }
            baseline[i] = val / ((float) filterwidth * 2 + 1);
        }
    }
    free(temp);
}


void midblur_baseline(float *baseline, const int lengthmz, const float *dataMZ, const float mzsig, int mult) {
    if (lengthmz <= 1) {
        return;
    }
    if (mult == 0) {
        mult = lengthmz / 400;
    }
    const long long period = 2LL * (lengthmz - 1);
    float *temp = NULL;
    temp = (float *) calloc(lengthmz, sizeof(float));
    if (temp) {
        memcpy(temp, baseline, sizeof(float) * lengthmz);
        #pragma omp parallel for schedule(auto)
        for (int i = 0; i < lengthmz; i++) {
            const int window = 25;
            const int len = window * 2;
            float *med = NULL;
            med = (float *) calloc(len, sizeof(float));
            if (med) {
                int index = 0;
                for (int j = -window; j < window; j++) {
                    long long k = i + j * (long long) mult;
                    if (k < 0 || k >= lengthmz) {
                        // Short spectra can cross both ends of the array in one step.
                        k %= period;
                        if (k < 0) { k += period; }
                        if (k >= lengthmz) { k = period - k; }
                    }
                    med[index] = temp[k];
                    index++;
                }
                qsort(med, len, sizeof(float), compare_function);
                index = 0;
                float val = 0;
                for (int j = 0; j < window; j++) {
                    val += med[j];
                    index++;
                }
                if (index != 0) {
                    baseline[i] = val / ((float) index);
                } else { baseline[i] = 0; }
                free(med);
            }
        }
        free(temp);
    }
}


//...............
//
// Convolution Functions and Richardson Lucy Functions
//
//...............


static inline void convolution_source_bounds(const int target, const int lengthmz,
                                             const int maxlength, const int variablepw,
                                             int *start, int *end) {
    if (!variablepw) { return; }

    // A wider source row can reach this target even when the target's own
    // window misses that source. Keep existing reflected boundary samples.
    const int radius = maxlength - 1;
    if (*start > 0) { *start = target > radius ? target - radius : 0; }
    if (*end < lengthmz - 1) {
        *end = radius < lengthmz - 1 - target ? target + radius : lengthmz - 1;
    }
}


void convolve_simp(const int lengthmz, const int maxlength, const int *__restrict starttab,
                   const int *__restrict endtab, const float *__restrict mzdist,
                   const float *__restrict deltas, float *__restrict denom, const int speedyflag,
                   const int variablepw) {
    // Keep float products and use extra precision for the sums so SIMD
    // reduction order has less effect on the float result.
    if (speedyflag == 0 && variablepw == 0) {
        // Each kernel row holds the weights for one target in source order.
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < lengthmz; i++) {
            double cv = 0;
            const int start = starttab[i];
            const int count = endtab[i] - start + 1;
            const float *weights = mzdist + (size_t) i * maxlength;
            if (start >= 0 && endtab[i] < lengthmz) {
                const float *sources = deltas + start;
                #pragma omp simd reduction(+:cv)
                for (int k = 0; k < count; k++) {
                    cv += sources[k] * weights[k];
                }
            } else {
                for (int k = 0; k < count; k++) {
                    cv += deltas[fixk(start + k, lengthmz)] * weights[k];
                }
            }
            denom[i] = (float)cv;
        }
    } else if (speedyflag == 0) {
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < lengthmz; i++) {
            double cv = 0;
            int start = starttab[i], end = endtab[i];
            convolution_source_bounds(i, lengthmz, maxlength, variablepw, &start, &end);
            #pragma omp simd reduction(+:cv)
            for (int k = start; k <= end; k++) {
                const int k2 = fixk(k, lengthmz);
                const int offset = i - starttab[k2];
                if (offset >= 0 && offset < maxlength) {
                    cv += deltas[k2] * mzdist[index2D(maxlength, k2, offset)];
                }
            }
            denom[i] = (float)cv;
        }
    } else {
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < lengthmz; i++) {
            double cv = 0;
            const int start = starttab[i];
            const int end = endtab[i];
            const int unwrapped_end = end < i ? end : i;

            #pragma omp simd reduction(+:cv)
            for (int k = start; k <= unwrapped_end; k++) {
                cv += deltas[k] * mzdist[i - k];
            }

            const int wrapped_start = start > i + 1 ? start : i + 1;
            #pragma omp simd reduction(+:cv)
            for (int k = wrapped_start; k <= end; k++) {
                cv += deltas[k] * mzdist[lengthmz + i - k];
            }
            denom[i] = (float)cv;
        }
    }
}


void sum_deltas(const int lengthmz, const int numz, const float *__restrict blur, const char *__restrict barr,
                float *deltas) {

        //Collapse the grid into a 1D array of delta function values
        #pragma omp parallel for schedule(auto)
        for (int i = 0; i < lengthmz; i++) {
            float temp = 0;
            for (int j = 0; j < numz; j++) {
                if (barr[index2D(numz, i, j)] == 1) {
                    temp += blur[index2D(numz, i, j)];
                }
            }
            deltas[i] = temp;
        }
}

void apply_ratios(const int lengthmz, const int numz, const float *__restrict blur, const char *__restrict barr,
                  const float *__restrict denom, float *blur2) {

    #pragma omp parallel for schedule(auto)
    for (int i = 0; i < lengthmz; i++) {
        for (int j = 0; j < numz; j++) {
            if (barr[index2D(numz, i, j)] == 1) {
                blur2[index2D(numz, i, j)] = denom[i] * blur[index2D(numz, i, j)];
            } else {
                blur2[index2D(numz, i, j)] = 0;
            }
        }
    }
}

//...............
//
// Larger Deconvolution Functions
//
//...............


void deconvolve_baseline(const int lengthmz, const float *dataMZ, const float *dataInt, float *baseline,
                         const float mzsig) {
    float *denom = NULL;
    denom = (float *) calloc(lengthmz, sizeof(float));
    if (denom) {
        midblur_baseline(baseline, lengthmz, dataMZ, mzsig, 0);
        midblur_baseline(baseline, lengthmz, dataMZ, mzsig, 5);

        memcpy(denom, baseline, sizeof(float) * lengthmz);
        #pragma omp parallel for schedule(auto)
        for (int i = 0; i < lengthmz; i++) {
            if (denom[i] != 0 && dataInt[i] >= 0) { denom[i] = dataInt[i] / denom[i]; }
        }

        midblur_baseline(denom, lengthmz, dataMZ, mzsig, 0);
        midblur_baseline(denom, lengthmz, dataMZ, mzsig, 5);
        #pragma omp parallel for schedule(auto)
        for (int i = 0; i < lengthmz; i++) {
            baseline[i] = baseline[i] * (denom[i]);
        }
        free(denom);
    }
}


float deconvolve_iteration_speedy(const Config *config, Decon *decon, IntraDecon *intra,
                                  const float *dataMZ) {

    const int lengthmz = config->lengthmz;
    const int numz = config->numz;
    const float psig = config->psig;
    const int filterwidth = config->filterwidth;
    const float mzsig = config->mzsig;
    const int maxlength = decon->maxlength;
    const int aggressiveflag = config->aggressiveflag;
    const int speedyflag = config->speedyflag;

    float *deltas = intra->rl_deltas;
    float *denom = intra->rl_denom;

    if (aggressiveflag == 1 && mzsig != 0) {
        blur_baseline(decon->baseline, lengthmz, dataMZ, fabsf(mzsig), 0, filterwidth);
    }
    //printf("1\n");
    //Sum deltas
    sum_deltas(lengthmz, numz, decon->newblur, intra->barr, deltas);
    //printf("2\n");
    if (mzsig != 0 && psig >= 0) {
        //Convolve with peak shape
        convolve_simp(lengthmz, maxlength, decon->starttab, decon->endtab, decon->mzdist, deltas, denom, speedyflag,
                      config->variablepw);
    } else {
        memcpy(denom, deltas, sizeof(float) * lengthmz);
    }
    //printf("3\n");
    if (aggressiveflag == 1) {
        #pragma omp parallel for schedule(auto)
        for (int i = 0; i < lengthmz; i++) {
            denom[i] += decon->baseline[i]; // +noise[i]);
        }
    }
    //printf("4\n");
    //Calculate Ratio
#pragma omp parallel for schedule(auto)
    for (int i = 0; i < lengthmz; i++) {
        if (denom[i] != 0 && intra->dataInt2[i] >= 0) { denom[i] = intra->dataInt2[i] / denom[i]; }
    }
    //printf("5\n");
    if (mzsig < 0) {
        //Real Richardson-Lucy Second Convolution
        convolve_simp(lengthmz, maxlength, decon->starttab, decon->endtab, decon->rmzdist, denom, deltas, speedyflag,
                      config->variablepw);
        memcpy(denom, deltas, sizeof(float) * lengthmz);
        /*
        for (i = 0; i<lengthmz; i++)
        {
            deltas[lengthmz - 1 - i] = denom[i];
        }
        convolve_simp(lengthmz, maxlength, starttab, endtab, mzdist, deltas, denom, speedyflag, config->variablepw);
        for (i = 0; i<lengthmz; i++)
        {
            deltas[lengthmz - 1 - i] = denom[i];
        }
        memcpy(denom, deltas, sizeof(float)*lengthmz);*/
    }

    //printf("6\n");
    //Multiply Ratio by prior
    apply_ratios(lengthmz, numz, decon->newblur, intra->barr, denom, decon->blur);

    //printf("7\n");
    if (aggressiveflag == 1) {
        //memcpy(deltas, denom, sizeof(float)*lengthmz);
        blur_baseline(denom, lengthmz, dataMZ, fabsf(mzsig), 0, filterwidth);
        #pragma omp parallel for schedule(auto)
        for (int i = 0; i < lengthmz; i++) {
            decon->baseline[i] = decon->baseline[i] * (denom[i]);
            //noise[i] = noise[i]*(deltas[i]);
        }
    }
    //printf("8\n");
    return 0;
}


void softargmax(float *blur, const int lengthmz, const int numz, const float beta) {
    #pragma omp parallel for schedule(auto)
    for (int i = 0; i < lengthmz; i++) {
            float sum2 = 0;
            float sum1 = 0;
            float factor = 0;
            float min2 = 1.0f;

            for (int j = 0; j < numz; j++) {
                const float d = blur[index2D(numz, i, j)];
                sum1 += d;

                const float e = expf(beta * d);

                if (e < min2) { min2 = e; }

                blur[index2D(numz, i, j)] = e;
                sum2 += e;
            }

            const float denom = (sum2 - min2 * (float) numz);
            if (denom != 0) { factor = sum1 / denom; };

            if (factor > 0) {
                for (int j = 0; j < numz; j++) {
                    blur[index2D(numz, i, j)] -= min2;
                    blur[index2D(numz, i, j)] *= factor;
                }
            } else {
                for (int j = 0; j < numz; j++) {
                    blur[index2D(numz, i, j)] = 0;
                }
            }
    }
}

// softargmax() with the exponential that is identical on every platform.
void softargmax_portable(float *blur, const int lengthmz, const int numz, const float beta) {
    const float beta_log2 = beta * UD_LOG2E;
    #pragma omp parallel for schedule(auto)
    for (int i = 0; i < lengthmz; i++) {
        float *row = blur + (size_t) i * numz;
        float total = 0;
        for (int j = 0; j < numz; j++) { total += row[j]; }

        #pragma omp simd
        for (int j = 0; j < numz; j++) { row[j] = ud_exp2(beta_log2 * row[j]); }

        float exp_sum = 0;
        float exp_min = 1.0f;
        for (int j = 0; j < numz; j++) {
            exp_sum += row[j];
            if (row[j] < exp_min) { exp_min = row[j]; }
        }

        const float denom = exp_sum - exp_min * (float) numz;
        const float factor = denom != 0 ? total / denom : 0;
        if (factor > 0) {
            for (int j = 0; j < numz; j++) { row[j] = (row[j] - exp_min) * factor; }
        } else {
            memset(row, 0, (size_t) numz * sizeof(float));
        }
    }
}

void softmax_peakwidth(const Config config, const Decon decon, float *blur, const char * barr, const float beta) {
    const int lengthmz = config.lengthmz;
    const int numz = config.numz;

    float *exps = (float *) calloc(lengthmz, sizeof(float));
    float *deltas = (float *) calloc(lengthmz, sizeof(float));
    float *localsums = (float *) calloc(lengthmz, sizeof(float));
    float *convdeltas = (float *) calloc(lengthmz, sizeof(float));
    if (exps == NULL || deltas == NULL || localsums == NULL || convdeltas == NULL) {
        UD_EPRINTF("Error allocating memory for softmax_peakwidth.\n");
        UD_EXIT(11);
    }

    sum_deltas(lengthmz, numz, blur, barr, deltas);

    const float min = 1.0f;

    # pragma omp parallel for schedule(auto)
    for (int i = 0; i < lengthmz; i++) {
        float e = expf(beta * deltas[i]);
        if (e < min) { e = min; }
        exps[i] = e;
    }

    convolve_simp(lengthmz, decon.maxlength, decon.starttab, decon.endtab, decon.mzdist, exps, localsums,
                  config.speedyflag, config.variablepw);
    convolve_simp(lengthmz, decon.maxlength, decon.starttab, decon.endtab, decon.mzdist, deltas, convdeltas,
                  config.speedyflag, config.variablepw);

    # pragma omp parallel for schedule(auto)
    for (int i = 0; i < lengthmz; i++) {
        const float factor = convdeltas[i] / localsums[i];
        for (int j = 0; j < numz; j++) {
            blur[index2D(numz, i, j)] *= factor;// expf(blur[index2D(numz, i, j)]) * factor;
        }
    }

    free(exps);
    free(deltas);
    free(localsums);
    free(convdeltas);
}


static void fused_satellite_row(float *output, const float *input, const int numz, const int n) {
    for (int j = n; j < numz - n - 1; j++) {
        float maxval = 0;
        const int window_start = j - n;
        const int window_end = j + n;
        for (int index = window_start; index <= window_end; index++) {
            if (input[index] > maxval) { maxval = input[index]; }
        }
        for (int index = window_start; index <= window_end; index++) {
            if (input[index] < maxval) { output[index] = 0; }
        }
    }
}


static void fused_harmonic_row(float *output, const float *input, const int end, const int zmin) {
    for (int j = 0; j < end; j++) {
        const int j2 = 2 * j + zmin;
        const float val = input[j];
        const float val2 = input[j2];
        if (val < val2) { output[j] = 0; }
        if (val > val2) { output[j2] = 0; }
    }
}


static float fused_top_n_threshold(const float *row, float *scratch, const int numz, const int n) {
    if (n == 1) {
        float largest = row[0];
        for (int j = 1; j < numz; j++) {
            if (row[j] > largest) { largest = row[j]; }
        }
        return largest;
    }
    if (n == 2) {
        float largest = -INFINITY;
        float second_largest = -INFINITY;
        for (int j = 0; j < numz; j++) {
            const float value = row[j];
            if (value > largest) {
                second_largest = largest;
                largest = value;
            }
            else if (value > second_largest) {
                second_largest = value;
            }
        }
        return second_largest;
    }

    memcpy(scratch, row, (size_t) numz * sizeof(float));
    for (int a = 0; a < n; a++) {
        int maxidx = a;
        for (int b = a + 1; b < numz; b++) {
            if (scratch[b] > scratch[maxidx]) { maxidx = b; }
        }
        const float value = scratch[a];
        scratch[a] = scratch[maxidx];
        scratch[maxidx] = value;
    }
    return scratch[n - 1];
}


static void fused_top_x_row(float *row, const int numz, const float cutoff, const float suppression_percent) {
    float maxval = 0.0f;
    for (int j = 0; j < numz; j++) {
        if (row[j] > maxval) { maxval = row[j]; }
    }
    const float threshold = cutoff * maxval;
    for (int j = 0; j < numz; j++) {
        if (row[j] < threshold) { row[j] *= suppression_percent; }
    }
}


int setup_suppression_ztab(int *ztab, const float *zaxis, const int numz) {
    int valid = 1;
    for (int i = 0; i < numz; i++) {
        ztab[i] = (int)roundf(zaxis[i]);
        if (fabsf(zaxis[i] - (float)ztab[i]) > 0.001f || ztab[i] == 0 ||
            (i > 0 && ztab[i] != ztab[i - 1] + 1)) {
            valid = 0;
        }
    }
    return valid;
}


void apply_suppressions(float *blur, float *scratch, const int lengthmz, const int numz,
                        const int satellite_n, const int harmonic, const int *ztab, const int top_n,
                        const float top_x, const float suppression_percent) {
    const int use_satellite = satellite_n > 0 && satellite_n < numz / 2;
    const int use_harmonic = harmonic > 0;
    const int use_top_n = top_n > 0 && top_n < numz;
    const int use_top_x = top_x > 0.0f && top_x < 1.0f;

    if (satellite_n > 0 && !use_satellite) {
        UD_PRINTF("Invalid value for n in suppression_satelite: %d. Must be between 1 and %d.\n",
               satellite_n, numz / 2 - 1);
    }
    if (top_n > 0 && !use_top_n) {
        UD_PRINTF("Invalid value for n in highest_n_chargestates: %d. Must be between 1 and %d.\n",
               top_n, numz - 1);
    }
    if (top_x > 0.0f && !use_top_x) {
        UD_PRINTF("Invalid value for zcutoff in clip_minor_chargestates: %f. Must be between 0 and 1.\n", top_x);
    }
    if (!use_satellite && !use_harmonic && !use_top_n && !use_top_x) { return; }

    const size_t row_size = (size_t) numz * sizeof(float);
    if (use_satellite || use_harmonic) {
        memcpy(scratch, blur, (size_t) lengthmz * row_size);
    }
    const int zmin = use_harmonic ? ztab[0] : 0;
    const int harmonic_end = use_harmonic ? (ztab[numz - 1] / 2) - zmin : 0;

    #pragma omp parallel for schedule(static)
    for (int i = 0; i < lengthmz; i++) {
        float *row = blur + (size_t) i * numz;
        float *temporary_row = scratch + (size_t) i * numz;

        if (use_satellite) {
            fused_satellite_row(row, temporary_row, numz, satellite_n);
        }
        if (use_harmonic) {
            if (use_satellite) { memcpy(temporary_row, row, row_size); }
            fused_harmonic_row(row, temporary_row, harmonic_end, zmin);
        }
        if (use_top_n) {
            const float threshold = fused_top_n_threshold(row, temporary_row, numz, top_n);
            for (int j = 0; j < numz; j++) {
                if (row[j] < threshold) { row[j] *= suppression_percent; }
            }
        }
        if (use_top_x) {
            fused_top_x_row(row, numz, top_x, suppression_percent);
        }
    }
}


void suppression_harmonic(float *blur, float *scratch, const int lengthmz, const int numz, const int *ztab)
{
    const size_t len = (size_t) lengthmz * (size_t) numz;
    memcpy(scratch, blur, len * sizeof(float));

    const int zmax = ztab[numz - 1];
    const int zmin = ztab[0];
    const int end = (zmax / 2) - zmin;

    #pragma omp parallel for schedule(static)
    for (int i = 0; i < lengthmz; i++)
    {
        for (int j = 0; j < end; j++)
        {
                const int j2 = 2 * j + zmin;
                const float val = scratch[index2D(numz, i, j)];
                const float val2 = scratch[index2D(numz, i, j2)];
            if (val < val2) {
                blur[index2D(numz, i, j)] = 0;
            }
            if (val > val2) {
                blur[index2D(numz, i, j2)] = 0;
            }
        }
    }
}



void suppression_satelite(float *blur, float *scratch, const int lengthmz, const int numz, const int n) {
    // remove charge states +/- n from local maxes
    if (n<=0 || n>= numz/2) {
        UD_PRINTF("Invalid value for n in suppression_satelite: %d. Must be between 1 and %d.\n", n, numz/2 - 1);
        return;
    }

    const size_t len = (size_t) lengthmz * (size_t) numz;
    memcpy(scratch, blur, len * sizeof(float));
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < lengthmz; i++)
    {
        for (int j = n; j < numz - n -1; j++) {
            float maxval = 0;
            for (int k = 0; k < 2*n+1; k++) {
                const int index = j - n + k;
                if (index < 0 || index >= numz) {continue;}
                if (scratch[index2D(numz, i, index)] > maxval) {
                    maxval = scratch[index2D(numz, i, index)];
                }
            }

            for (int k=0; k < 2*n+1; k++) {
                const int index = j - n + k;
                if (index < 0 || index >= numz) {continue;}
                if (scratch[index2D(numz, i, index)] < maxval) {
                    blur[index2D(numz, i, index)] = 0;
                }
            }
        }
    }
}


void highest_n_chargestates(float *blur, float *scratch, const int lengthmz, const int numz, const int n,
                            const float zcutpercent) {
    if (n <= 0 || n >= numz) {
        UD_PRINTF("Invalid value for n in highest_n_chargestates: %d. Must be between 1 and %d.\n", n, numz - 1);
        return;
    }
    // printf("Keeping only the highest %d charge states. Smashing with %f percent.\n", n, zcutpercent);

    const size_t grid_size = (size_t) lengthmz * numz * sizeof(float);
    memcpy(scratch, blur, grid_size);

    #pragma omp parallel for schedule(static)
    for (int i = 0; i < lengthmz; i++) {
        float *tmp = scratch + (size_t) i * numz;

        // Partial insertion sort: find the nth largest value as threshold
        // (only sort the first n elements fully — O(n*numz) which is fine for small numz)
        for (int a = 0; a < n; a++) {
            int maxidx = a;
            for (int b = a + 1; b < numz; b++) {
                if (tmp[b] > tmp[maxidx]) { maxidx = b; }
            }
            const float t = tmp[a]; tmp[a] = tmp[maxidx]; tmp[maxidx] = t;
        }
        const float threshold = tmp[n - 1]; // nth largest value

        // Zero out any charge state below the threshold
        for (int j = 0; j < numz; j++) {
            if (blur[index2D(numz, i, j)] < threshold) {
                blur[index2D(numz, i, j)] = blur[index2D(numz, i, j)] * zcutpercent;
            }
        }
    }
}


void clip_minor_chargestates(float *blur, const int lengthmz, const int numz, const float zcutoff, const float zcutpercent) {
    if (zcutoff <= 0.0f || zcutoff >= 1.0f) {
        UD_PRINTF("Invalid value for zcutoff in clip_minor_chargestates: %f. Must be between 0 and 1.\n", zcutoff);
        return;
    }
    // printf("Clipping charge states below %f. Smashing with %f percent.\n", zcutoff, zcutpercent);

    #pragma omp parallel for schedule(static)
    for (int i = 0; i < lengthmz; i++) {
        // Find the maximum charge state intensity for this mz point
        float maxval = 0.0f;
        for (int j = 0; j < numz; j++) {
            const float v = blur[index2D(numz, i, j)];
            if (v > maxval) { maxval = v; }
        }

        // Zero out any charge state below zcutoff * max
        const float threshold = zcutoff * maxval;
        for (int j = 0; j < numz; j++) {
            if (blur[index2D(numz, i, j)] < threshold) {
                blur[index2D(numz, i, j)] = blur[index2D(numz, i, j)] * zcutpercent;
            }
        }
    }
}


// Smooth every row for one range of charges.
static void smooth_charges(float *output, const float *source, float *sums, const char *barr,
                           const int lengthmz, const int numz, const int width,
                           const int charge_start, const int charge_end) {
    const float window = 1.0f + 2.0f * (float) width;
    for (int j = charge_start; j < charge_end; j++) { sums[j] = 0; }

    const int last = width < lengthmz - 1 ? width : lengthmz - 1;
    for (int k = 0; k <= last; k++) {
        const float *source_row = source + (size_t) k * numz;
        #pragma omp simd
        for (int j = charge_start; j < charge_end; j++) {
            sums[j] += source_row[j];
        }
    }

    for (int i = 0; i < lengthmz; i++) {
        float *output_row = output + (size_t) i * numz;
        const float *source_row = source + (size_t) i * numz;
        const char *mask_row = barr + (size_t) i * numz;
        const int remove_index = i - width;
        const int add_index = i + width + 1;
        const float *remove_row = remove_index >= 0 ? source + (size_t) remove_index * numz : NULL;
        const float *add_row = add_index < lengthmz ? source + (size_t) add_index * numz : NULL;

        // Write the current average before advancing each rolling sum.
        #pragma omp simd
        for (int j = charge_start; j < charge_end; j++) {
            float sum = sums[j];
            output_row[j] = mask_row[j] == 1 ? sum / window : source_row[j];
            if (remove_row) { sum -= remove_row[j]; }
            if (add_row) { sum += add_row[j]; }
            sums[j] = sum;
        }
    }
}

void point_smoothing(float *blur, float *scratch, float *sums, const char *barr, const int lengthmz,
                     const int numz, const int width) {
    if (!blur || !scratch || !sums) { return; }
    memcpy(scratch, blur, (size_t) lengthmz * numz * sizeof(float));
    // Each worker walks adjacent charges in every m/z row with independent sums.
    const int charge_block = 4;
    #pragma omp parallel for schedule(static)
    for (int start = 0; start < numz; start += charge_block) {
        const int end = numz - start < charge_block ? numz : start + charge_block;
        smooth_charges(blur, scratch, sums, barr, lengthmz, numz, width, start, end);
    }
}

void point_smoothing_to_scratch(const float *blur, float *scratch, float *sums, const char *barr,
                                const int lengthmz, const int numz, const int width) {
    if (!blur || !scratch || !sums) { return; }
    smooth_charges(scratch, blur, sums, barr, lengthmz, numz, width, 0, numz);
}

// The block size depends only on the smoothing width, so the results do not
// change with the number of threads. Wide windows use longer blocks to keep the
// cost of starting each rolling sum small.
static int smoothing_block_rows(const int width) {
    return width <= 128 ? 1024 : width < INT_MAX / 8 ? 8 * width : INT_MAX;
}

int point_smoothing_block_count(const int lengthmz, const int width) {
    return (lengthmz - 1) / smoothing_block_rows(width) + 1;
}

// Smooth rows row_start to row_end - 1. The sums start from a full window at
// row_start, so blocks are independent. They are double because the rounding
// left behind by float sums is amplified by the mean blur and shifts minor peaks.
static void smooth_row_block(float *output, const float *source, double *sums, const char *barr,
                             const int lengthmz, const int numz, const int width,
                             const int row_start, const int row_end) {
    const float window = 1.0f + 2.0f * (float) width;
    for (int j = 0; j < numz; j++) { sums[j] = 0; }

    const int first = row_start > width ? row_start - width : 0;
    const int last = width < lengthmz - 1 - row_start ? row_start + width : lengthmz - 1;
    for (int k = first; k <= last; k++) {
        const float *source_row = source + (size_t) k * numz;
        #pragma omp simd
        for (int j = 0; j < numz; j++) { sums[j] += source_row[j]; }
    }

    for (int i = row_start; i < row_end; i++) {
        float *output_row = output + (size_t) i * numz;
        const float *source_row = source + (size_t) i * numz;
        const char *mask_row = barr + (size_t) i * numz;
        const float *remove_row = i >= width ? source + (size_t) (i - width) * numz : NULL;
        const float *add_row = width < lengthmz - 1 - i ? source + (size_t) (i + width + 1) * numz : NULL;

        // Write the current average before advancing each rolling sum.
        #pragma omp simd
        for (int j = 0; j < numz; j++) {
            double sum = sums[j];
            output_row[j] = mask_row[j] == 1 ? (float) sum / window : source_row[j];
            if (remove_row) { sum -= remove_row[j]; }
            if (add_row) { sum += add_row[j]; }
            sums[j] = sum;
        }
    }
}

void point_smoothing_blocks(const float *blur, float *scratch, double *sums, const char *barr,
                            const int lengthmz, const int numz, const int width) {
    const int block_rows = smoothing_block_rows(width);
    const int block_count = point_smoothing_block_count(lengthmz, width);
    #pragma omp parallel for schedule(static)
    for (int block = 0; block < block_count; block++) {
        const int start = block * block_rows;
        const int end = lengthmz - start < block_rows ? lengthmz : start + block_rows;
        smooth_row_block(scratch, blur, sums + (size_t) block * numz, barr, lengthmz, numz, width,
                         start, end);
    }
}



static float getfitdatspeedy(float *fitdat, const float *blur, const int lengthmz, const int numz,
                      const int maxlength, const float maxint,
                      const int *starttab,
                      const int *endtab, const float *mzdist, const int speedyflag, const int variablepw) {

    float *deltas = NULL;
    deltas = (float *) calloc(lengthmz, sizeof(float));
    if (deltas == NULL) {
        UD_EPRINTF("Error allocating memory for deltas in getfitdatspeedy.\n");
        UD_EXIT(11);
    }

    #pragma omp parallel for schedule(auto)
    for (int i = 0; i < lengthmz; i++) //Collapse the grid into a 1D array of delta function values
    {
        float temp = 0;
        for (int j = 0; j < numz; j++) {
            temp += blur[index2D(numz, i, j)];
        }
        deltas[i] = temp;
    }

    if (maxlength != 0) {
        convolve_simp(lengthmz, maxlength, starttab, endtab, mzdist, deltas, fitdat, speedyflag, variablepw);
    } else {
        memcpy(fitdat, deltas, sizeof(float) * lengthmz);
    }

    free(deltas);
    float fitmax = 0;
    //#pragma omp parallel for private (i), schedule(auto)
    for (int i = 0; i < lengthmz; i++) {
        if (fitdat[i] > fitmax) { fitmax = fitdat[i]; }
    }
    //#pragma omp parallel for private (i), schedule(auto)
    if (fitmax != 0) {
        for (int i = 0; i < lengthmz; i++) {
            if (fitdat[i] < 0) { fitdat[i] = 0; } else { fitdat[i] = fitdat[i] * maxint / fitmax; }
        }
    }
    return fitmax;
}

float errfunspeedy(Config config, Decon decon, const float *dataInt, float *rsquared, float *fitdatnorm) {
    //Get max intensity
    float maxint = 0;
    for (int i = 0; i < config.lengthmz; i++) {
        if (dataInt[i] > maxint) { maxint = dataInt[i]; }
    }

    const float fitmax = getfitdatspeedy(decon.fitdat, decon.blur, config.lengthmz, config.numz, decon.maxlength,
                                         maxint, decon.starttab, decon.endtab, decon.mzdist,
                                         config.speedyflag, config.variablepw);
    *fitdatnorm = fitmax != 0 ? maxint / fitmax : 1;

    if (config.baselineflag == 1) {
        #pragma omp parallel for schedule(auto)
        for (int i = 0; i < config.lengthmz; i++) {
            decon.fitdat[i] += decon.baseline[i]; // +decon.noise[i];
            //decon.fitdat[i] = decon.noise[i]+0.1;
        }
    }
    ApplyCutoff(decon.fitdat, 0, config.lengthmz);

    const float fitmean = Average(config.lengthmz, dataInt);

    float error = 0;
    float sstot = 0;
    for (int i = 0; i < config.lengthmz; i++) {
        error += powf((decon.fitdat[i] - dataInt[i]), 2.f);
        sstot += powf((dataInt[i] - fitmean), 2.f);
    }

    //Calculate R-squared
    if (sstot != 0) { *rsquared = 1 - (error / sstot); }

    return error;
}

// ...................
//
// Test Mass Functions
//
// ....................


void CalcMasses(const Config *config, Input *inp) {
    //Fills mtab by multiplying each mz by each z
    const int ln = config->lengthmz * config->numz;
    inp->mtab = (float *) calloc(ln, sizeof(float));
    #pragma omp parallel for schedule(auto)
    for (int i = 0; i < config->lengthmz; i++) {
        for (int j = 0; j < config->numz; j++) {
            inp->mtab[index2D(config->numz, i, j)] = calcmass(inp->dataMZ[i], inp->nztab[j], config->adductmass);
        }
    }
}

void TestMassListWindowed(const Config config, Input *inp) {
#pragma omp parallel for schedule(auto)
    for (int i = 0; i < config.lengthmz; i++) {
        for (int j = 0; j < config.numz; j++) {
            inp->barr[index2D(config.numz, i, j)] = 0;
            const float testmass = inp->mtab[index2D(config.numz, i, j)];
            const float nativelimit = nativecharge(testmass, 0);
            if (testmass < config.massub && testmass > config.masslb && (float) inp->nztab[j] < nativelimit + config.nativezub && (float) inp->nztab[j] > nativelimit +
                config.nativezlb) {
                if (neartest(inp->testmasses, testmass, config.mfilelen, config.mtabsig) == 1) {
                    inp->barr[index2D(config.numz, i, j)] = 1;
                }
            }
        }
    }
}

void TestMassListLimit(const Config config, Input *inp, const int *testmasspos) {

    #pragma omp parallel for schedule(auto)
    for (int i = 0; i < config.lengthmz; i++) {
        for (int j = 0; j < config.numz; j++) {
            inp->barr[index2D(config.numz, i, j)] = 0;
            const float testmass = inp->mtab[index2D(config.numz, i, j)];
            const float nativelimit = nativecharge(testmass, 0);
            if (testmass < config.massub && testmass > config.masslb && (float) inp->nztab[j] < nativelimit + config.nativezub && (float) inp->nztab[j] > nativelimit +
                config.nativezlb) {
                for (int k = 0; k < config.mfilelen; k++) {
                    if (testmasspos[index2D(config.numz, k, j)] == i) {
                        inp->barr[index2D(config.numz, i, j)] = 1;
                    }
                }
            }
        }
    }
}

void TestMass(const Config config, Input *inp) {
    #pragma omp parallel for schedule(auto)
    for (int i = 0; i < config.lengthmz; i++) {
        for (int j = 0; j < config.numz; j++) {
            const float testmass = inp->mtab[index2D(config.numz, i, j)];
            const float nativelimit = nativecharge(testmass, 0);
            if (testmass < config.massub && testmass > config.masslb && (float) inp->nztab[j] < nativelimit + config.nativezub && (float) inp->nztab[j] > nativelimit +
                config.nativezlb) {
                inp->barr[index2D(config.numz, i, j)] = 1;
            } else {
                inp->barr[index2D(config.numz, i, j)] = 0;
            }
        }
    }
}


void SetLimits(const Config config, Input *inp) {
    //If there is a mass file read, it will only allow masses close to those masses within some config.mtabsig window.
    if (config.mflag == 1 && config.limitflag == 0) {
        TestMassListWindowed(config, inp);
    }
    //If there is a mass file read and the mass table window (config.mtabsig) is 0, it will only write intensities at the m/z values closest to the m/z values read in from the mfile.
    else if (config.mflag == 1 && config.limitflag == 1) {
        //Determines the indexes of each test mass from mfile in m/z space
        int *testmasspos = malloc(sizeof(int) * config.mfilelen * config.numz);
        if (testmasspos) {
            // Each end point also covers the half spacing beyond it. Masses past that are outside the data.
            const int last = config.lengthmz - 1;
            const float mzlow = last > 0 ? inp->dataMZ[0] - (inp->dataMZ[1] - inp->dataMZ[0]) / 2 : inp->dataMZ[0];
            const float mzhigh = last > 0 ? inp->dataMZ[last] + (inp->dataMZ[last] - inp->dataMZ[last - 1]) / 2 : inp->dataMZ[last];
            for (int i = 0; i < config.mfilelen; i++) {
                for (int j = 0; j < config.numz; j++) {
                    const float mztest = calcmz(inp->testmasses[i], inp->nztab[j], config.adductmass);
                       // (inp->testmasses[i] + config.adductmass * inp->nztab[j]) / (float) inp->nztab[j];
                    testmasspos[index2D(config.numz, i, j)] = mztest >= mzlow && mztest <= mzhigh
                        ? nearfast(inp->dataMZ, mztest, config.lengthmz) : -1;
                }
            }
            TestMassListLimit(config, inp, testmasspos);
        }
        free(testmasspos);
    }
    //Normally, write the intensity values if the values fall within the mass upperbound and lower bound
    else {
        TestMass(config, inp);
    }
}

void ignorezeros(char *barr, const float *dataInt, const int lengthmz, const int numz) {
    #pragma omp parallel for schedule(auto)
    for (int i = 0; i < lengthmz; i++) {
        float val = dataInt[i];
        if (val == 0) {
            for (int j = 0; j < numz; j++) {
                barr[index2D(numz, i, j)] = 0;
            }
        }
    }
}


void KillB(const float *I, char *B, const float intthresh, const int lengthmz, const int numz) {
    for (int i = 0; i < lengthmz; i++) {
        for (int j = 0; j < numz; j++) {
            if (I[i] <= intthresh) { B[index2D(numz, i, j)] = 0; }
        }
    }
}

// .......................
//
// Peak Shape Functions
//
// .......................


// Same shapes as mzpeakshape(), with an exponential that is identical on every platform.
static float core_peakshape(const float x, const float y, const float sig, const int psfun) {
    if (sig == 0 || psfun < 0 || psfun > 2) { return mzpeakshape(x, y, sig, psfun); }
    const float square = (x - y) * (x - y);
    if (psfun == 0 || (psfun == 2 && y < x)) {
        const float variance = psfun == 0 ? sig * sig : sig * sig * 0.180337f;
        return ud_exp2(-UD_LOG2E * (square / (2.0f * variance)));
    }
    const float half_width = (sig / 2.0f) * (sig / 2.0f);
    return half_width / (square + half_width);
}


// Return the same index as nearfast(), starting from the previous lower bracket.
// Neighbor targets increase with m/z, so the bracket usually moves a few points.
static inline int nearfast_from_hint(const float *axis, const float point, const int length, int *hint) {
    const int last = length - 2;
    int lower = *hint;
    if (lower >= 0) {
        for (int step = 0; step < 16; step++) {
            if (lower < last && point >= axis[lower + 1]) { lower++; }
            else if (lower > 0 && point < axis[lower]) { lower--; }
            else {
                *hint = lower;
                return fabsf(point - axis[lower]) >= fabsf(point - axis[lower + 1]) ? lower + 1 : lower;
            }
        }
    }
    const int nearest = nearfast(axis, point, length);
    *hint = nearest < last ? nearest : last;
    return nearest;
}


void MakeSparseBlur(const int numclose, char *barr, const int *closezind,
                    const int *closemind, int *closeind, const float *closeval, float *closearray, const Config config, const Input *inp) {
    int lengthmz = config.lengthmz;
    int numz = config.numz;
    float molig = config.molig;

    int workers = 1;
#ifdef _OPENMP
    workers = omp_get_max_threads();
#endif
    // Each worker keeps one search position per charge and neighbor.
    const size_t hint_count = (size_t) numz * numclose;
    int *hints = malloc((size_t) workers * hint_count * sizeof(int));
    if (hints == NULL) {
        UD_EPRINTF("Error allocating memory for neighbor search in MakeSparseBlur.\n");
        UD_EXIT(11);
        return;
    }
    for (size_t h = 0; h < (size_t) workers * hint_count; h++) { hints[h] = -1; }

    #pragma omp parallel for schedule(auto)
    for (int i = 0; i < lengthmz; i++) {
        int *worker_hints = hints;
#ifdef _OPENMP
        worker_hints += (size_t) omp_get_thread_num() * hint_count;
#endif
        for (int j = 0; j < numz; j++) {
            if (barr[index2D(numz, i, j)] == 1) {
                //Reset the threshold if it is zero
                float mzsig = config.mzsig;
                if (mzsig == 0) {
                    int i1 = i - 1;
                    int i2 = i + 1;
                    if (i >= lengthmz - 1) { i2 = i; }
                    if (i == 0) { i1 = i; }
                    mzsig = 2.0f * fabsf(inp->dataMZ[i2] - inp->dataMZ[i1]);
                    if (mzsig > config.massbins || mzsig == 0) { mzsig = config.massbins * 2; }
                }
                float newthreshold = mzsig * 2;

                for (int k = 0; k < numclose; k++) {
                    //Find the z index and test if it is within the charge range
                    int indz = (int) (j + closezind[k]);
                    if (indz < 0 || indz >= numz || (inp->nztab[j] + closezind[k]) == 0) {
                        closeind[index3D(numz, numclose, i, j, k)] = -1;
                        closearray[index3D(numz, numclose, i, j, k)] = 0;
                    } else {
                        //Find the nearest m/z value and test if it is close enough to the predicted one and within appropriate ranges
                        float point = calcmz(inp->mtab[index2D(numz, i, j)] + (float) closemind[k] * molig, inp->nztab[j] + closezind[k], config.adductmass);
                        if (point < inp->dataMZ[0] - newthreshold || point > inp->dataMZ[lengthmz - 1] + newthreshold) {
                            closeind[index3D(numz, numclose, i, j, k)] = -1;
                            closearray[index3D(numz, numclose, i, j, k)] = 0;
                        } else {
                            int ind = nearfast_from_hint(inp->dataMZ, point, lengthmz,
                                                         &worker_hints[index2D(numclose, j, k)]);
                            float closepoint = inp->dataMZ[ind];
                            int newind = index2D(numz, ind, indz);
                            if (barr[newind] == 1 && fabsf(point - closepoint) < newthreshold) {
                                closeind[index3D(numz, numclose, i, j, k)] = newind;
                                closearray[index3D(numz, numclose, i, j, k)] = closeval[k] * core_peakshape(
                                                                                   point, closepoint, mzsig,
                                                                                   config.psfun);
                            } else {
                                closeind[index3D(numz, numclose, i, j, k)] = -1;
                                closearray[index3D(numz, numclose, i, j, k)] = 0;
                            }
                            //printf("%d %d %d %f %f %d\n", i, j, k, point, closepoint, closeind[index3D(numz, numclose, i, j, k)]);
                        }
                    }
                }
                // printf("%d %d \n", i, j);}
            } else {
                for (int k = 0; k < numclose; k++) {
                    closeind[index3D(numz, numclose, i, j, k)] = -1;
                    closearray[index3D(numz, numclose, i, j, k)] = 0;
                }
            }
        }
    }

    free(hints);

    // Apply pruning in the original grid order after the parallel neighbor search.
    if (config.manualflag == 0) {
        const int grid_length = lengthmz * numz;
        for (int cell = 0; cell < grid_length; cell++) {
            if (barr[cell] != 1) { continue; }

            const int row = index2D(numclose, cell, 0);
            int neighbors = 0;
            for (int k = 0; k < numclose; k++) {
                const int neighbor = closeind[row + k];
                if (neighbor == -1) { continue; }
                if (barr[neighbor] == 1) {
                    neighbors++;
                } else {
                    closeind[row + k] = -1;
                    closearray[row + k] = 0;
                }
            }
            if (neighbors < 2) { barr[cell] = 0; }
        }
    }
}


static float mz_kernel_width(const Config *config, const Input *inp, const int i) {
    const float default_width = fabsf(config->mzsig);
    if (config->variablepw == 0) { return default_width; }

    // The input array contains FWHM in m/z, even for a Gaussian.
    float width = inp->fwhmlist[i];
    if (config->psfun == 0) { width /= 2.35482f; }
    if (config->variablepw == 2) { width = fminf(width, default_width); }
    return width;
}

// Fixed-width rows are indexed by target so the convolution reads them in order.
// Variable-width rows stay indexed by source because each source sets its own window.
static void MakePeakShape2D(const Config config, Decon *decon, const Input *inp, const int makereverse) {
    int maxlength = decon->maxlength;

    if (config.variablepw == 0) {
        const float mzsig = fabsf(config.mzsig);
        #pragma omp parallel for
        for (int i = 0; i < config.lengthmz; i++) {
            const int start = decon->starttab[i];
            const size_t row = (size_t) i * maxlength;
            for (int k = start; k <= decon->endtab[i]; k++) {
                const int source = fixk(k, config.lengthmz);
                // Skip targets outside the window of their source.
                if (i < decon->starttab[source] || i > decon->endtab[source]) { continue; }
                decon->mzdist[row + (k - start)] = core_peakshape(inp->dataMZ[source], inp->dataMZ[i], mzsig, config.psfun);
                if (makereverse == 1) {
                    decon->rmzdist[row + (k - start)] = core_peakshape(inp->dataMZ[i], inp->dataMZ[source], mzsig, config.psfun);
                }
            }
        }
        return;
    }

    #pragma omp parallel for
    for (int i = 0; i < config.lengthmz; i++) {
        const float mzsig = mz_kernel_width(&config, inp, i);

        int start = decon->starttab[i];
        int end = decon->endtab[i];
        for (int j = start; j <= end; j++) {
            int j2 = fixk(j, config.lengthmz);
            decon->mzdist[index2D(maxlength, i, j2 - start)] = core_peakshape(inp->dataMZ[i], inp->dataMZ[j2], mzsig, config.psfun);
            if (makereverse == 1) {
                decon->rmzdist[index2D(maxlength, i, j2 - start)] = core_peakshape(inp->dataMZ[j2], inp->dataMZ[i], mzsig, config.psfun);
            }
        }
    }
}

static void MakePeakShape1D(const Config config, Decon *decon, const float *dataMZ, const int makereverse, const int silent) {
    float binsize = dataMZ[1] - dataMZ[0];
    float newrange = config.psmzthresh / binsize;

    const float mzsig = fabsf(config.mzsig);

    for (int n = (int) -newrange; n < (int) newrange; n++) {
        decon->mzdist[indexmod(config.lengthmz, 0, n)] = core_peakshape(0, (float) n * binsize, mzsig, config.psfun);
        if (makereverse == 1) { decon->rmzdist[indexmod(config.lengthmz, 0, n)] = core_peakshape((float) n * binsize, 0, mzsig, config.psfun); }
    }
    if (silent == 0) { UD_PRINTF("\nNotice: Assuming linearized data. \n\n"); }
}


//Sets the maxlength parameter and the start and end values for the m/z peak shape convolution
//Convolution uses a reflection for the edges, so some care needs to be taken when things are over the edge.
int SetStartsEnds(const Config config, const Input *inp, int *starttab, int *endtab) {
    int maxlength = 1;
    for (int i = 0; i < config.lengthmz; i++) {
        const float window = config.variablepw == 0 ? config.psmzthresh :
            mz_kernel_width(&config, inp, i) * config.psthresh;
        float point = inp->dataMZ[i] - window;

        int start, end;
        if (point < inp->dataMZ[0] && config.speedyflag == 0) {
            //start = (int)((point - inp->dataMZ[0]) / (inp->dataMZ[1] - inp->dataMZ[0]));
            start = 0 - nearfast(inp->dataMZ, 2 * inp->dataMZ[0] - point, config.lengthmz);
        } else {
            start = nearfast(inp->dataMZ, point, config.lengthmz);
        }
        starttab[i] = start;

        point = inp->dataMZ[i] + window;
        if (point > inp->dataMZ[config.lengthmz - 1] && config.speedyflag == 0) {
            //end = config.lengthmz - 1 + (int)((point - inp->dataMZ[config.lengthmz - 1]) / (inp->dataMZ[config.lengthmz - 1] - inp->dataMZ[config.lengthmz - 2]));
            // Mirror the window about the last point, as the start is mirrored about the first.
            const int last = config.lengthmz - 1;
            end = 2 * last - nearfast(inp->dataMZ, 2 * inp->dataMZ[last] - point, config.lengthmz);
        } else {
            end = nearfast(inp->dataMZ, point, config.lengthmz);
        }
        endtab[i] = end;
        // The 2D kernel stores both endpoints in each row.
        const int window_length = end - start + 1;
        if (window_length > maxlength) { maxlength = window_length; }
        //printf("%d %d\n", start, end);
    }
    //printf("Max Length: %d\t", maxlength);
    return maxlength;
}

int SetUpPeakShape(Config config, Input inp, Decon *decon, const int silent, const int verbose) {
    //Create a list of start and end values to box in arrays based on the above threshold
    decon->starttab = (int *) calloc(config.lengthmz, sizeof(int));
    decon->endtab = (int *) calloc(config.lengthmz, sizeof(int));
    if (decon->starttab == NULL || decon->endtab == NULL) {
        UD_EPRINTF("Error allocating memory for starttab or endtab in SetUpPeakShape.\n");
        UD_EXIT(11);
    }

    int maxlength;
    if (config.mzsig != 0) {
        //Gets maxlength and sets start and endtab
        maxlength = SetStartsEnds(config, &inp, decon->starttab, decon->endtab);
        decon->maxlength = maxlength;

        //Changes dimensions of the peak shape function. 1D for speedy and 2D otherwise
        int pslen = config.lengthmz;
        if (config.speedyflag == 0) { pslen = config.lengthmz * maxlength; }
        if (verbose == 1) {
            UD_PRINTF("Maxlength: %d \t Total Size: %zu GB\n", maxlength, pslen * sizeof(float) / 1000000000);
        }
        decon->mzdist = (float *) calloc(pslen, sizeof(float));
        if (decon->mzdist == NULL) {
            UD_EPRINTF("Error allocating memory for mzdist in SetUpPeakShape.\n");
            UD_EXIT(11);
        }
        if (pslen * sizeof(float) / 1000000000 > 4) {
            UD_PRINTF("Danger: Your data may crash the memory. Consider setting the Peak FWHM to 0.\n");
        }
        int makereverse = 0;
        if (config.mzsig < 0 || config.beta < 0) {
            makereverse = 1;
            decon->rmzdist = (float *) calloc(pslen, sizeof(float));
        } else { decon->rmzdist = (float *) calloc(0, sizeof(float)); }
        if (decon->rmzdist == NULL) {
            UD_EPRINTF("Error allocating memory for rmzdist in SetUpPeakShape.\n");
            UD_EXIT(11);
        }
        //Calculates the distance between mz values as a 2D or 3D matrix

        if (config.speedyflag == 0) {
            if (verbose == 1) { UD_PRINTF("Making Peak Shape 2D\n"); }
            MakePeakShape2D(config, decon, &inp, makereverse);
        } else {
            if (verbose == 1) { UD_PRINTF("Making Peak Shape 1D\n"); }
            //Calculates peak shape as a 1D list centered at the first element for circular convolutions
            MakePeakShape1D(config, decon, inp.dataMZ, makereverse, silent);
        }
        if (silent == 0) { UD_PRINTF("mzdist set: %f\t maxlength: %d\n", decon->mzdist[0], maxlength); }
    } else {
        decon->mzdist = (float *) calloc(0, sizeof(float));
        maxlength = 0;
        decon->maxlength = maxlength;
    }

    return maxlength;
}


// NormSum() is built with relaxed arithmetic on Windows, which rounds differently.
static void normalize_weights(float *weights, const int length) {
    float sum = 0;
    for (int i = 0; i < length; i++) { sum += weights[i]; }
    if (sum > 0) {
        for (int i = 0; i < length; i++) { weights[i] /= sum; }
    }
}


int PrepareBlur(Config config, Input inp, IntraDecon *intra, const int silent) {
	const int mean = config.zsig >= 0 && config.msig >= 0;
	const double z_radius = mean ? config.zsig : 3 * fabsf(config.zsig) + 0.5;
	const double m_radius = mean ? config.msig : 3 * fabsf(config.msig) + 0.5;
	if (!isfinite(z_radius) || !isfinite(m_radius) ||
	    z_radius > (INT_MAX - 1) / 2 || m_radius > (INT_MAX - 1) / 2) { return 0; }
	intra->zlength = 1 + 2 * (int)z_radius;
	intra->mlength = 1 + 2 * (int)m_radius;
	if (intra->zlength > INT_MAX / intra->mlength) { return 0; }
	intra->numclose = intra->mlength * intra->zlength;

	const int grid_length = config.lengthmz * config.numz;
	if (intra->numclose > INT_MAX / grid_length) { return 0; }

	//Sets up the blur function in oligomer mass and charge
	intra->mind = calloc(intra->mlength, sizeof(int));
	intra->mdist = calloc(intra->mlength, sizeof(float));
	if (intra->mind == NULL || intra->mdist == NULL) { return 0; }

	for (int i = 0; i < intra->mlength; i++)
	{
		intra->mind[i] = i - (intra->mlength - 1) / 2;
		if (config.msig != 0) {
		    // intra->mdist[i] = expf(-(powf(((float) i - ((float) intra->mlength - 1) / 2.f), 2.f)) / (2.0f * config.msig * config.msig));
		    intra->mdist[i] = core_peakshape((float) i, ((float) intra->mlength - 1) / 2.f, config.msig, 0);
		}
		else { intra->mdist[i] = 1; }
	}

	intra->zind = calloc(intra->zlength, sizeof(int));
	intra->zdist = calloc(intra->zlength, sizeof(float));
	if (intra->zind == NULL || intra->zdist == NULL) { return 0; }
	for (int i = 0; i < intra->zlength; i++)
	{
		intra->zind[i] = i - (intra->zlength - 1) / 2;
		if (config.zsig != 0) {
		    // intra->zdist[i] = expf(-(powf(((float) i - ((float) intra->zlength - 1) / 2.f), 2.f)) / (2.0f * config.zsig * config.zsig));
		    intra->zdist[i] = core_peakshape((float) i, ((float) intra->zlength - 1) / 2.f, config.zsig, 0);
		}
		else { intra->zdist[i] = 1; }
		//printf("%f\n", zdist[i]);
	}

	//Initializing memory
	intra->closemind = calloc(intra->numclose, sizeof(int));
	intra->closezind = calloc(intra->numclose, sizeof(int));
	intra->closeval = calloc(intra->numclose, sizeof(float));
	const int newlen = intra->numclose * grid_length;
	intra->closeind = calloc(newlen, sizeof(int));
	intra->closearray = calloc(newlen, sizeof(float));
	if (intra->closemind == NULL || intra->closezind == NULL || intra->closeval == NULL ||
	    intra->closeind == NULL || intra->closearray == NULL) { return 0; }

	//Determines the indexes of things that are close as well as the values used in the neighborhood convolution
	for (int k = 0; k < intra->numclose; k++)
	{
		intra->closemind[k] = intra->mind[k % intra->mlength];
		intra->closezind[k] = intra->zind[(int)k / intra->mlength];
		intra->closeval[k] = intra->zdist[(int)k / intra->mlength] * intra->mdist[k % intra->mlength];
	}
	normalize_weights(intra->mdist, intra->mlength);
	normalize_weights(intra->zdist, intra->zlength);
	normalize_weights(intra->closeval, intra->numclose);

	//Set up blur
	MakeSparseBlur(intra->numclose, intra->barr, intra->closezind, intra->closemind, intra->closeind, intra->closeval, intra->closearray, config, &inp);

	// Mean blur is the only mode that consumes logarithmic weights. Convert the
	// per-cell weights in place so the iteration does not need a second large matrix.
	if (config.zsig >= 0 && config.msig >= 0 && intra->numclose > 1) {
		#pragma omp parallel for schedule(auto)
		for (int i = 0; i < newlen; i++) {
			intra->closearray[i] = ud_log2(intra->closearray[i]);
			// The -INFINITY weight marks a missing neighbor, so any valid index will do.
			if (intra->closeind[i] == -1) { intra->closeind[i] = 0; }
		}
	}

	if (silent == 0) { UD_PRINTF("Charges blurred: %d  Masses blurred: %d\n", intra->zlength, intra->mlength); }
	return 1;
}

void SetUpBlur(Config config, Input inp, IntraDecon *intra, const int silent) {
	for (int i = 0; i < intra->ln; i++) {
		if (intra->barr[i] == 1) {
			if (PrepareBlur(config, inp, intra, silent)) { return; }
			UD_EPRINTF("Unable to prepare UniDec blur neighborhood\n");
			UD_EXIT(11);
		}
	}
	UD_PRINTF("ERROR: No points are allowed. Setup is bad\n");
	UD_EXIT(10);
}


float Reconvolve(const Config config, Decon *decon, const char *barr) {
    float newblurmax = 0;
    const int lengthmz = config.lengthmz;
    const int numz = config.numz;
    const int maxlength = decon->maxlength;

    #pragma omp parallel for schedule(auto) reduction(max:newblurmax)
    for (int i = 0; i < lengthmz; i++) {
        const char *mask = barr + (size_t) i * numz;
        float *__restrict output = decon->newblur + (size_t) i * numz;
        memset(output, 0, (size_t) numz * sizeof(float));
        if (memchr(mask, 1, (size_t) numz) == NULL) { continue; }

        int start = decon->starttab[i], end = decon->endtab[i];
        if (config.speedyflag == 0) {
            convolution_source_bounds(i, lengthmz, maxlength, config.variablepw, &start, &end);
        }
        // Add one weighted source row at a time so adjacent charges stay contiguous.
        for (int k = start; k <= end; k++) {
            int source = k;
            float weight;
            if (config.speedyflag != 0) {
                weight = decon->mzdist[indexmod(lengthmz, k, i)];
            } else {
                source = fixk(k, lengthmz);
                if (config.variablepw == 0) {
                    weight = decon->mzdist[(size_t) i * maxlength + (k - start)];
                } else {
                    const int offset = i - decon->starttab[source];
                    if (offset < 0 || offset >= maxlength) { continue; }
                    weight = decon->mzdist[(size_t) source * maxlength + offset];
                }
            }
            if (weight == 0) { continue; }
            const float *__restrict input = decon->blur + (size_t) source * numz;
            #pragma omp simd
            for (int j = 0; j < numz; j++) {
                output[j] += input[j] * weight;
            }
        }
        for (int j = 0; j < numz; j++) {
            if (mask[j] != 1) { output[j] = 0; }
            if (output[j] > newblurmax) { newblurmax = output[j]; }
        }
    }
    return newblurmax;
}


void charge_scaling(float *blur, const int *nztab, const int lengthmz, const int numz) {
    for (int i = 0; i < lengthmz; i++) {
        for (int j = 0; j < numz; j++) {
            const int charge = nztab[j];
            const float z = (float) charge;
            if (z != 0) { blur[index2D(numz, i, j)] /= z; }
        }
    }
}

// .......................
//
// Transform Functions
//
// .......................

void IntegrateTransform(const Config config, Decon *decon, const float *mtab, float massmax, float massmin) {

    const float *blur;
    if (config.rawflag == 1 || config.rawflag == 3) {
        blur = decon->blur;
    }
    else if (config.rawflag == 0 || config.rawflag == 2) {
        blur = decon->newblur;
    }
    else {
        return; // Do nothing
    }

    float *massgrid = decon->massgrid;
    for (int i = 0; i < config.lengthmz; i++) {
        for (int j = 0; j < config.numz; j++) {
            float testmass = mtab[index2D(config.numz, i, j)];
            if (testmass < massmax && testmass > massmin) {
                int index = nearfast(decon->massaxis, testmass, decon->mlen);
                float newval = blur[index2D(config.numz, i, j)];
                if (decon->massaxis[index] == testmass) {
                    decon->massaxisval[index] += newval;
                    if (massgrid != NULL) { massgrid[index2D(config.numz, index, j)] += newval; }
                }

                if (decon->massaxis[index] < testmass && index < decon->mlen - 2) {
                    int index2 = index + 1;
                    float interpos = LinearInterpolatePosition(decon->massaxis[index], decon->massaxis[index2], testmass);
                    decon->massaxisval[index] += (1.0f - interpos) * newval;
                    if (massgrid != NULL) { massgrid[index2D(config.numz, index, j)] += (1.0f - interpos) * newval; }
                    decon->massaxisval[index2] += (interpos) * newval;
                    if (massgrid != NULL) { massgrid[index2D(config.numz, index2, j)] += (interpos) * newval; }
                }

                if (decon->massaxis[index] > testmass && index > 0) {
                    int index2 = index - 1;
                    float interpos = LinearInterpolatePosition(decon->massaxis[index], decon->massaxis[index2], testmass);
                    decon->massaxisval[index] += (1 - interpos) * newval;
                    if (massgrid != NULL) { massgrid[index2D(config.numz, index, j)] += (1 - interpos) * newval; }
                    decon->massaxisval[index2] += (interpos) * newval;
                    if (massgrid != NULL) { massgrid[index2D(config.numz, index2, j)] += (interpos) * newval; }
                }
            }
        }
    }
}

void InterpolateTransform(const Config config, Decon *decon, const Input *inp) {
    const float *blur;
    if (config.rawflag == 1 || config.rawflag == 3) {
        blur = decon->blur;
    }
    else if (config.rawflag == 0 || config.rawflag == 2) {
        blur = decon->newblur;
    }
    else {
        return; // Do nothing
    }

    float *massgrid = decon->massgrid;
    float startmzval = inp->dataMZ[0];
    float endmzval = inp->dataMZ[config.lengthmz - 1];
    //#pragma omp parallel for schedule(auto)
    for (int i = 0; i < decon->mlen; i++) {
        float val = 0;

        for (int j = 0; j < config.numz; j++) {

            float mztest = calcmz(decon->massaxis[i], inp->nztab[j], config.adductmass);

            if (mztest > startmzval && mztest < endmzval) {
                int index = nearfast(inp->dataMZ, mztest, config.lengthmz);
                int index2 = index;
                float newval = 0;
                if (inp->dataMZ[index] == mztest) {
                    newval = blur[index2D(config.numz, index, j)];
                    val += newval;
                    if (massgrid != NULL) { massgrid[index2D(config.numz, i, j)] = newval; }
                } else {
                    if (inp->dataMZ[index] > mztest && index > 1 && index < config.lengthmz - 1) {
                        index2 = index;
                        index = index - 1;
                    } else if (inp->dataMZ[index] < mztest && index < config.lengthmz - 2 && index > 0) {
                        index2 = index + 1;
                    }
                    if (index2 > index && (inp->dataMZ[index2] - inp->dataMZ[index]) != 0) {
                        float mu = (mztest - inp->dataMZ[index]) / (inp->dataMZ[index2] - inp->dataMZ[index]);
                        float y0 = blur[index2D(config.numz, index - 1, j)];
                        float y1 = blur[index2D(config.numz, index, j)];
                        float y2 = blur[index2D(config.numz, index2, j)];
                        float y3 = blur[index2D(config.numz, index2 + 1, j)];
                        newval = clip(CRSplineInterpolate(y0, y1, y2, y3, mu), 0);
                        //newval=LinearInterpolate(y1,y2,mu);
                        val += newval;
                        if (massgrid != NULL) { massgrid[index2D(config.numz, i, j)] = newval; }
                    }
                }
            }
        }
        decon->massaxisval[i] = val;
    }
}

// Targets move monotonically within each mass-axis block. Starting from the
// previous nearest point turns repeated binary searches into a linear walk.
static inline int advance_nearest_index(const float *axis, const int length, const float target, int index) {
    while (index + 1 < length && fabsf(target - axis[index]) >= fabsf(target - axis[index + 1])) {
        index++;
    }
    while (index > 0 && fabsf(target - axis[index]) > fabsf(target - axis[index - 1])) {
        index--;
    }
    return index;
}

void SmartTransform(const Config config, Decon *decon, const Input *inp) {
    const float *blur;
    if (config.rawflag == 1 || config.rawflag == 3) {
        blur = decon->blur;
    }
    else if (config.rawflag == 0 || config.rawflag == 2) {
        blur = decon->newblur;
    }
    else {
        return; // Do nothing
    }

    float *massgrid = decon->massgrid;
    float startmzval = inp->dataMZ[0];
    float endmzval = inp->dataMZ[config.lengthmz - 1];
    const int block_size = 1024;
    const int num_blocks = (decon->mlen + block_size - 1) / block_size;
    int *nearest_indices = malloc((size_t)num_blocks * 3 * config.numz * sizeof(int));
    if (nearest_indices == NULL) {
        UD_EPRINTF("Error allocating SmartTransform index cache.\n");
        UD_EXIT(11);
    }

    #pragma omp parallel for schedule(static)
    for (int block = 0; block < num_blocks; block++) {
        const int block_start = block * block_size;
        const int possible_end = block_start + block_size;
        const int block_end = possible_end < decon->mlen ? possible_end : decon->mlen;
        int *block_indices = nearest_indices + (size_t)block * 3 * config.numz;
        int *test_indices = block_indices;
        int *lower_indices = block_indices + config.numz;
        int *upper_indices = block_indices + 2 * config.numz;

        for (int i = block_start; i < block_end; i++) {
            float val = 0;
            for (int j = 0; j < config.numz; j++) {
                int z = inp->nztab[j];
                float mtest = decon->massaxis[i];
                float mztest = calcmz(mtest, z, config.adductmass);

                float mzlower;
                float mlower;
                if (i > 0) {
                    mlower = decon->massaxis[i - 1];
                    mzlower = calcmz(mlower, z, config.adductmass);
                } else {
                    mzlower = mztest;
                    mlower = mtest;
                }

                float mzupper;
                float mupper;
                if (i < decon->mlen - 1) {
                    mupper = decon->massaxis[i + 1];
                    mzupper = calcmz(mupper, z, config.adductmass);
                } else {
                    mzupper = mztest;
                    mupper = mtest;
                }

                int index, index1, index2;
                if (i == block_start) {
                    index = nearfast(inp->dataMZ, mztest, config.lengthmz);
                    index1 = nearfast(inp->dataMZ, mzlower, config.lengthmz);
                    index2 = nearfast(inp->dataMZ, mzupper, config.lengthmz);
                } else {
                    index = advance_nearest_index(inp->dataMZ, config.lengthmz, mztest, test_indices[j]);
                    index1 = advance_nearest_index(inp->dataMZ, config.lengthmz, mzlower, lower_indices[j]);
                    index2 = advance_nearest_index(inp->dataMZ, config.lengthmz, mzupper, upper_indices[j]);
                }
                test_indices[j] = index;
                lower_indices[j] = index1;
                upper_indices[j] = index2;

                if (mzupper > startmzval && mzlower < endmzval) {
                float imz = inp->dataMZ[index];
                float newval = 0;
                if (index2 - index1 < 5) {
                    if (imz == mztest) {
                        newval = clip(blur[index2D(config.numz, index, j)], 0);
                        val += newval;
                        if (massgrid != NULL) { massgrid[index2D(config.numz, i, j)] = newval; }
                    } else {
                        int edge = 0;
                        index2 = index;
                        if (imz > mztest) {
                            index = index - 1;
                        } else if (imz < mztest) {
                            index2 = index + 1;
                        }

                        if (index < 1 || index2 >= config.lengthmz - 1) {
                            edge = 1;
                        }
                        if (index < 0 || index2 >= config.lengthmz) {
                            edge = 2;
                        }

                        if (edge == 2) {
                            if (index2 == 0) {
                                index = 0;
                                index2 = 1;
                            }
                            if (index == config.lengthmz - 1) {
                                index = config.lengthmz - 1;
                                index2 = config.lengthmz - 2;
                            }
                        }

                        if (edge == 0 && index2 > index && (inp->dataMZ[index2] - inp->dataMZ[index]) != 0) {
                            float mu = (mztest - inp->dataMZ[index]) / (inp->dataMZ[index2] - inp->dataMZ[index]);
                            float y0 = blur[index2D(config.numz, index - 1, j)];
                            float y1 = blur[index2D(config.numz, index, j)];
                            float y2 = blur[index2D(config.numz, index2, j)];
                            float y3 = blur[index2D(config.numz, index2 + 1, j)];
                            newval = clip(CRSplineInterpolate(y0, y1, y2, y3, mu), 0);
                            //newval=clip(LinearInterpolate(y1,y2,mu),0);
                            val += newval;
                            if (massgrid != NULL) { massgrid[index2D(config.numz, i, j)] = newval; }
                            //printf("0\n");
                        } else if (edge == 1 && (inp->dataMZ[index2] - inp->dataMZ[index]) != 0) {
                            float mu = (mztest - inp->dataMZ[index]) / (inp->dataMZ[index2] - inp->dataMZ[index]);
                            float y1 = blur[index2D(config.numz, index, j)];
                            float y2 = blur[index2D(config.numz, index2, j)];
                            newval = clip(LinearInterpolate(y1, y2, mu), 0);
                            val += newval;
                            if (massgrid != NULL) { massgrid[index2D(config.numz, i, j)] = newval; }
                            //printf("1 %d %d %f %f %f\n", index, index2, mztest, imz, newval, massaxis[i]);
                        } else if (edge == 2 && (inp->dataMZ[index2] - inp->dataMZ[index]) != 0) {
                            float mu = (mztest - inp->dataMZ[index]) / (inp->dataMZ[index] - inp->dataMZ[index2]);
                            float y1 = blur[index2D(config.numz, index, j)];
                            float y2 = 0;
                            newval = clip(LinearInterpolate(y1, y2, mu), 0);
                            val += newval;
                            if (massgrid != NULL) { massgrid[index2D(config.numz, i, j)] = newval; }
                            //printf("2\n");
                        }
                    }
                } else {
                    //printf("Integrating\n");
                    float num = 0;
                    for (int k = index1; k < index2 + 1; k++) {
                        float kmz = inp->dataMZ[k];
                        float km = (kmz - config.adductmass) * (float) z;
                        float scale;

                        if (mztest < kmz && km < mupper) {
                            //scale = LinearInterpolatePosition(mzupper, mztest, kmz);
                            scale = LinearInterpolatePosition(mupper, mtest, km);
                        } else if (kmz < mztest && km > mlower) {
                            //scale = LinearInterpolatePosition(mzlower, mztest, kmz);
                            scale = LinearInterpolatePosition(mlower, mtest, km);
                        } else if (kmz == mztest) { scale = 1; } else { scale = 0; }

                        newval += scale * blur[index2D(config.numz, k, j)];
                        num += scale;
                    }
                    if (num != 0) { newval /= num; }
                    newval = clip(newval, 0);
                    val += newval;
                    if (massgrid != NULL) { massgrid[index2D(config.numz, i, j)] = newval; }
                }
                }
            }
            decon->massaxisval[i] = val;
        }
    }
    free(nearest_indices);
}



// .....................
//
// Double Dec
//
// .......................


// Integrates data in kernel to match sampling in data. Returns the new kernel length
int integrate_dd(const float *kernel_x, const float *kernel_y, const int kernellen, const float *data_x,
                 const int datalen, float **kernel_x_new, float **kernel_y_new) {
    if (kernellen <= 1 || datalen <= 1) {
        return kernellen;
    }
    const float diff = data_x[1] - data_x[0]; // kernel sampling needs to match this
    const float kdiff = kernel_x[1] - kernel_x[0]; // the original kernel sampling
    const int newlen = (int) ((kernel_x[kernellen - 1] - kernel_x[0]) / diff) + 1; // new number of points in kernel
    // these are the newly allocated arrays for the kernel
    int truelen;
    if (newlen > datalen) {
        truelen = newlen;
    } else {
        truelen = datalen;
    }
    *kernel_x_new = (float *) calloc(truelen, sizeof(float));
    *kernel_y_new = (float *) calloc(truelen, sizeof(float));
    if (*kernel_x_new == NULL || *kernel_y_new == NULL) {
        UD_EPRINTF("Error allocating memory for kernel_x_new or kernel_y_new in integrate_dd.\n");
        UD_EXIT(11);
    }

    if (*kernel_x_new && *kernel_y_new) {
        float current_x = kernel_x[0];
        float current_xl = kernel_x[0];
        float current_xr = kernel_x[0] + (diff / 2);
        int current_index = 0;
        for (int i = 0; i < newlen; i++) {
            float y_val = 0;
            for (int j = current_index; j < kernellen; j++) {
                // For the first value, add area to the left of the point
                if (j == current_index && j != 0 && kernel_x[j] >= current_xl && kernel_x[j] < current_xr) {
                    const float left_mu = LinearInterpolatePosition(kernel_x[j - 1], kernel_x[j], current_xl);
                    const float left_y = LinearInterpolate(kernel_y[j - 1], kernel_y[j], left_mu);
                    y_val += (left_y + kernel_y[j]) * (kernel_x[j] - current_xl) / 2.0f;
                }
                // Next, add the area to the right of the point (it's either to the next point, to the
                // boundary, or we're at the last point)
                if (kernel_x[j] >= current_xl && kernel_x[j] < current_xr && (j + 1) < kernellen &&
                    kernel_x[j + 1] < current_xr) {
                    y_val += (kernel_y[j] + kernel_y[j + 1]) * kdiff / 2.0f;
                } else if (kernel_x[j] >= current_xl && kernel_x[j] < current_xr &&
                           (j + 1) < kernellen && kernel_x[j + 1] >= current_xr) {
                    const float right_mu = LinearInterpolatePosition(kernel_x[j], kernel_x[j + 1], current_xr);
                    const float right_y = LinearInterpolate(kernel_y[j], kernel_y[j + 1], right_mu);
                    y_val += (kernel_y[j] + right_y) * (current_xr - kernel_x[j]) / 2.0f;
                } else if (kernel_x[j] >= current_xr || (j + 1) >= kernellen) {
                    current_index = j;
                    break;
                }
            }
            (*kernel_x_new)[i] = current_x;
            (*kernel_y_new)[i] = y_val; // Should probably divide by diff. CHECK! --actually, I don't think it matters
            current_x += diff;
            current_xl = current_xr;
            current_xr += diff;
        }
        // free(kernel_x_new);
        // free(kernel_y_new);
    }
    return newlen;
}

// (Linear) Interpolates data in kernel to match sampling in data. Returns the new kernel length
int interpolate_dd(const float *kernel_x, const float *kernel_y, const int kernellen, const float *data_x,
                   int datalen, float **kernel_x_new, float **kernel_y_new) {
    if (kernellen <= 1 || datalen <= 1) {
        return kernellen;
    }
    const float diff = data_x[1] - data_x[0]; // kernel sampling needs to match this
    const int newlen = (int) ((kernel_x[kernellen - 1] - kernel_x[0]) / diff) + 1; // new number of points in kernel
    // these are the newly allocated arrays for the kernel
    int truelen;
    if (newlen > datalen) {
        truelen = newlen;
    } else {
        truelen = datalen;
    }
    *kernel_x_new = (float *) calloc(truelen, sizeof(float));
    *kernel_y_new = (float *) calloc(truelen, sizeof(float));
    if (*kernel_x_new && *kernel_y_new) {
        float current_x = kernel_x[0];
        for (int i = 0; i < newlen; i++) {
            const int nearest_index = nearfast(kernel_x, current_x, kernellen);
            if (kernel_x[nearest_index] == current_x) {
                (*kernel_y_new)[i] = kernel_y[nearest_index];
            } else if (kernel_x[nearest_index] < current_x) {
                if ((nearest_index + 1) < kernellen) {
                    const float mu = LinearInterpolatePosition(kernel_x[nearest_index], kernel_x[nearest_index + 1],
                                                           current_x);
                    const float y_val = LinearInterpolate(kernel_y[nearest_index], kernel_y[nearest_index + 1], mu);
                    (*kernel_y_new)[i] = y_val;
                } else {
                    // this should never be the case
                    (*kernel_y_new)[i] = kernel_y[nearest_index];
                }
            } else if (kernel_x[nearest_index] > current_x) {
                if (nearest_index > 0) {
                    const float mu = LinearInterpolatePosition(kernel_x[nearest_index - 1], kernel_x[nearest_index],
                                                           current_x);
                    const float y_val = LinearInterpolate(kernel_y[nearest_index - 1], kernel_y[nearest_index], mu);
                    (*kernel_y_new)[i] = y_val;
                } else {
                    // this should also never happen
                    (*kernel_y_new)[i] = kernel_y[nearest_index];
                }
            }
            (*kernel_x_new)[i] = current_x;
            current_x += diff;
        }
        // free(kernel_x_new);
        // free(kernel_y_new);
    }
    return newlen;
}

#ifndef UNIDEC_NO_FFTW

// Unused. Commented out in case it is needed again.
// void cconv2fast(float *a, float *b, float *c, const int length) {
//     // We don't seem to have complex.h, unfortunately
//     // fftwf_complex is a double[2] of real (0) and imaginary (1)
//     const int complen = (length / 2) + 1;
//     fftwf_complex *A = fftwf_malloc(complen * sizeof(fftwf_complex));
//     fftwf_complex *B = fftwf_malloc(complen * sizeof(fftwf_complex));
//     fftwf_complex *C = fftwf_malloc(complen * sizeof(fftwf_complex));
//
//     // Possible issue: create plan after we've created inputs (params)
//     fftwf_plan p1 = fftwf_plan_dft_r2c_1d(length, a, A, FFTW_ESTIMATE);
//     fftwf_plan p2 = fftwf_plan_dft_r2c_1d(length, b, B, FFTW_ESTIMATE);
//     fftwf_execute(p1);
//     fftwf_execute(p2);
//
//     // A * B = (ac - bd) + i(ad + bc)
//     for (int j = 0; j < complen; j++) {
//         C[j][0] = (A[j][0] * B[j][0]) - (A[j][1] * B[j][1]);
//         C[j][1] = (A[j][0] * B[j][1]) + (A[j][1] * B[j][0]);
//     }
//
//     fftwf_plan p3 = fftwf_plan_dft_c2r_1d(length, C, c, FFTW_ESTIMATE);
//     fftwf_execute(p3); // Will destroy input array C, but that's okay
//
//     fftwf_destroy_plan(p1);
//     fftwf_destroy_plan(p2);
//     fftwf_destroy_plan(p3);
//     fftwf_free(A);
//     fftwf_free(B);
//     fftwf_free(C);
// }

void complex_mult(const fftwf_complex *A, const fftwf_complex *B, fftwf_complex *product_ft, const int complen) {
    // A * B = (ac - bd) + i(ad + bc)
    for (int j = 0; j < complen; j++) {
        product_ft[j][0] = (A[j][0] * B[j][0]) - (A[j][1] * B[j][1]);
        product_ft[j][1] = (A[j][0] * B[j][1]) + (A[j][1] * B[j][0]);
    }
}

static double mass_row_area(const float *row, const int length)
{
    double area = ((double)row[0] + row[length - 1]) / 2;
    for (int i = 1; i < length - 1; i++) {
        area += row[i];
    }
    // The common mass-bin width cancels in the ratio of integrals.
    return area;
}

static int deconvolve_mass_rows(float *kernel, const int fft_length, const int row_length,
                                const int row_count, const float *input, float *output,
                                const int preserve_area)
{
    float *kernel_star = calloc((size_t)fft_length, sizeof(float));
    float *estimate = calloc((size_t)fft_length, sizeof(float));
    float *conv1 = calloc((size_t)fft_length, sizeof(float));
    float *conv2 = calloc((size_t)fft_length, sizeof(float));
    const int spectrum_length = fft_length / 2 + 1;
    const size_t spectrum_bytes = (size_t)spectrum_length * sizeof(fftwf_complex);
    fftwf_complex *kernel_ft = fftwf_malloc(spectrum_bytes);
    fftwf_complex *kernel_star_ft = fftwf_malloc(spectrum_bytes);
    fftwf_complex *estimate_ft = fftwf_malloc(spectrum_bytes);
    fftwf_complex *conv1_ft = fftwf_malloc(spectrum_bytes);
    fftwf_complex *product_ft = fftwf_malloc(spectrum_bytes);
    fftwf_plan kernel_plan = NULL, reverse_kernel_plan = NULL, estimate_plan = NULL;
    fftwf_plan ratio_plan = NULL, prediction_plan = NULL, correction_plan = NULL;
    int success = 0;
    if (!kernel_star || !estimate || !conv1 || !conv2 || !kernel_ft ||
        !kernel_star_ft || !estimate_ft || !conv1_ft || !product_ft) {
        goto cleanup;
    }
    // Circular reversal keeps the kernel maximum at index 0.
    for (int i = 0; i < fft_length; i++) {
        kernel_star[i] = kernel[(fft_length - i) % fft_length];
    }
    kernel_plan = fftwf_plan_dft_r2c_1d(fft_length, kernel, kernel_ft, FFTW_ESTIMATE);
    reverse_kernel_plan = fftwf_plan_dft_r2c_1d(fft_length, kernel_star, kernel_star_ft, FFTW_ESTIMATE);
    estimate_plan = fftwf_plan_dft_r2c_1d(fft_length, estimate, estimate_ft, FFTW_ESTIMATE);
    ratio_plan = fftwf_plan_dft_r2c_1d(fft_length, conv1, conv1_ft, FFTW_ESTIMATE);
    prediction_plan = fftwf_plan_dft_c2r_1d(fft_length, product_ft, conv1, FFTW_ESTIMATE);
    correction_plan = fftwf_plan_dft_c2r_1d(fft_length, product_ft, conv2, FFTW_ESTIMATE);
    if (!kernel_plan || !reverse_kernel_plan || !estimate_plan ||
        !ratio_plan || !prediction_plan || !correction_plan) {
        goto cleanup;
    }
    fftwf_execute(kernel_plan);
    fftwf_execute(reverse_kernel_plan);

    for (int scan = 0; scan < row_count; scan++) {
        const float *row = input + (size_t)scan * row_length;
        float *result = output + (size_t)scan * row_length;
        const float peak = preserve_area ? Max(row, row_length) : 1;
        if (preserve_area && peak == 0 && IsAllZero(row, row_length)) { continue; }
        if (!(peak > 0) || !isfinite(peak)) { goto cleanup; }

        memset(estimate, 0, (size_t)fft_length * sizeof(float));
        for (int k = 0; k < row_length; k++) { estimate[k] = row[k] / peak; }

        float diff = 1;
        for (int iteration = 0; iteration < 50 && diff > 0.0001f; iteration++) {
            fftwf_execute(estimate_plan);
            complex_mult(kernel_ft, estimate_ft, product_ft, spectrum_length);
            fftwf_execute(prediction_plan);
            for (int k = 0; k < row_length; k++) {
                const float magnitude = fabsf(conv1[k]);
                conv1[k] = magnitude > 0 ? (row[k] / peak) / magnitude : 0;
            }
            memset(conv1 + row_length, 0, (size_t)(fft_length - row_length) * sizeof(float));
            fftwf_execute(ratio_plan);
            complex_mult(conv1_ft, kernel_star_ft, product_ft, spectrum_length);
            fftwf_execute(correction_plan);

            float sum_diff = 0, sum_estimate = 0;
            for (int k = 0; k < fft_length; k++) {
                const float updated = fabsf(conv2[k]) * estimate[k];
                const float change = estimate[k] - updated;
                sum_diff += change * change;
                sum_estimate += estimate[k];
                estimate[k] = updated;
            }
            diff = sum_diff / sum_estimate;
        }

        const double original = preserve_area ? mass_row_area(row, row_length) : 1;
        const double recovered = preserve_area ? mass_row_area(estimate, row_length) : Max(estimate, fft_length);
        if (!(original > 0 && recovered > 0) || !isfinite(original) || !isfinite(recovered)) {
            goto cleanup;
        }
        const double scale = original / recovered;
        for (int k = 0; k < row_length; k++) {
            const double value = estimate[k] * scale;
            if (!(value >= 0 && value <= FLT_MAX)) { goto cleanup; }
            result[k] = (float)value;
        }
    }
    success = 1;

cleanup:
    if (kernel_plan) { fftwf_destroy_plan(kernel_plan); }
    if (reverse_kernel_plan) { fftwf_destroy_plan(reverse_kernel_plan); }
    if (estimate_plan) { fftwf_destroy_plan(estimate_plan); }
    if (ratio_plan) { fftwf_destroy_plan(ratio_plan); }
    if (prediction_plan) { fftwf_destroy_plan(prediction_plan); }
    if (correction_plan) { fftwf_destroy_plan(correction_plan); }
    free(kernel_star);
    free(estimate);
    free(conv1);
    free(conv2);
    fftwf_free(kernel_ft);
    fftwf_free(kernel_star_ft);
    fftwf_free(estimate_ft);
    fftwf_free(conv1_ft);
    fftwf_free(product_ft);
    return success;
}

void dd_deconv2(float *kernel_y, const float *data_y, const int length, float *output)
{
    if (!deconvolve_mass_rows(kernel_y, length, length, 1, data_y, output, 0)) {
        UD_EPRINTF("DoubleDec failed to reconstruct the mass spectrum.\n");
        UD_EXIT(11);
    }
}

int doubledec_mass_grid(float *mass_grid, const int scan_count, const float *mass_axis,
                        const int mass_count, const float *kernel_x, const float *kernel_y,
                        const int kernel_count)
{
    float kernel_max = 0;
    for (int i = 0; i < kernel_count; i++) {
        if (!isfinite(kernel_x[i]) || !isfinite(kernel_y[i]) || kernel_y[i] < 0 ||
            (i > 0 && kernel_x[i] <= kernel_x[i - 1])) {
            return 0;
        }
        if (kernel_y[i] > kernel_max) { kernel_max = kernel_y[i]; }
    }
    if (kernel_max == 0) { return 0; }
    if (mass_count == 1 || kernel_count == 1 || IsAllZero(mass_grid, scan_count * mass_count)) {
        return 1;
    }

    const float mass_step = mass_axis[1] - mass_axis[0];
    const float kernel_step = kernel_x[1] - kernel_x[0];
    const float kernel_bins = (kernel_x[kernel_count - 1] - kernel_x[0]) / mass_step;
    if (!(mass_step > 0 && isfinite(kernel_step) && (double)kernel_bins < INT_MAX - 1)) {
        return 0;
    }
    float *resampled_x = NULL, *resampled_y = NULL;
    const float *weights = kernel_y;
    int weight_count = kernel_count;
    if (mass_step > kernel_step) {
        weight_count = integrate_dd(kernel_x, kernel_y, kernel_count, mass_axis,
                                    mass_count, &resampled_x, &resampled_y);
    } else if (mass_step < kernel_step) {
        weight_count = interpolate_dd(kernel_x, kernel_y, kernel_count, mass_axis,
                                      mass_count, &resampled_x, &resampled_y);
    }
    if (mass_step != kernel_step) { weights = resampled_y; }

    int success = 0;
    const int fft_length = weight_count > mass_count ? weight_count : mass_count;
    float *kernel = calloc((size_t)fft_length, sizeof(float));
    if (weights != NULL && kernel != NULL) {
        int peak = 0;
        for (int i = 1; i < weight_count; i++) {
            if (weights[i] > weights[peak]) { peak = i; }
        }
        if (weights[peak] > 0 && isfinite(weights[peak])) {
            for (int i = 0; i < weight_count; i++) {
                const int offset = i >= peak ? i - peak : fft_length - (peak - i);
                kernel[offset] = weights[i] / weights[peak];
            }
            success = deconvolve_mass_rows(kernel, fft_length, mass_count, scan_count,
                                           mass_grid, mass_grid, 1);
        }
    }
    free(kernel);
    free(resampled_x);
    free(resampled_y);
    return success;
}


void DoubleDecon(const Config *config, Decon *decon) {
    if (decon->massaxis == NULL || decon->massaxisval == NULL) {
        UD_EPRINTF("Error: Config or Decon struct is NULL in DoubleDecon.\n");
        UD_EXIT(1);
    }

    // Get larger length
    int true_length;
    const int kernel_length = getfilelength(config->kernel);
    const int data_length = decon->mlen;
    if (kernel_length > data_length) {
        true_length = kernel_length;
    } else {
        true_length = data_length;
    }

    // Read in kernel file
    float *kernel_x_init = calloc(true_length, sizeof(float));
    float *kernel_y_init = calloc(true_length, sizeof(float));
    if (kernel_x_init == NULL || kernel_y_init == NULL) {
        UD_EPRINTF("Error allocating memory for kernel_x_init or kernel_y_init in DoubleDecon.\n");
        UD_EXIT(1);
    }

    readfile(config->kernel, kernel_length, kernel_x_init, kernel_y_init);
    // printf("Kernel file read.\n");

    // Enforce the same sampling on the kernel
    if (kernel_length > 1 && data_length > 1) {
        const float diff = decon->massaxis[1] - decon->massaxis[0]; // kernel sampling needs to match this
        const float kdiff = kernel_x_init[1] - kernel_x_init[0]; // the original kernel sampling
        if (diff != kdiff) {
            const int newlen = (int) ((kernel_x_init[kernel_length - 1] - kernel_x_init[0]) / diff) + 1;
            if (newlen > data_length) {
                true_length = newlen;
            } else {
                true_length = data_length;
            }
        }
    }

    // Read in data (i.e. copy from decon struct)
    float *data_x = calloc(true_length, sizeof(float));
    float *data_y = calloc(true_length, sizeof(float));
    if (data_x == NULL || data_y == NULL) {
        UD_EPRINTF("Error allocating memory for data_x or data_y in DoubleDecon.\n");
        UD_EXIT(1);
    }

    for (int i = 0; i < data_length; i++) {
        data_x[i] = decon->massaxis[i];
        data_y[i] = decon->massaxisval[i];
    }
    NormMax(data_y, data_length);

    // Integrate or interpolate if necessary...
    float *kernel_x = NULL;
    float *kernel_y = NULL;
    int kernel_length2 = true_length;

    // printf("true length is %d\n", kernel_length2);
    if (kernel_length > 1 && data_length > 1 &&
        (data_x[1] - data_x[0]) > (kernel_x_init[1] - kernel_x_init[0])) {
        UD_PRINTF("Integrating\n");
        kernel_length2 = integrate_dd(kernel_x_init, kernel_y_init, kernel_length, data_x,
                                       true_length, &kernel_x, &kernel_y);
    } else if (kernel_length > 1 && data_length > 1 &&
               (data_x[1] - data_x[0]) < (kernel_x_init[1] - kernel_x_init[0])) {
        UD_PRINTF("Interpolating\n");
        kernel_length2 = interpolate_dd(kernel_x_init, kernel_y_init, kernel_length, data_x,
                                        true_length, &kernel_x, &kernel_y);
    } else {
        UD_PRINTF("Sampling is OK\n");
        kernel_x = kernel_x_init;
        kernel_y = kernel_y_init;
    }

    // ...and find max and normalize
    float max_kernel_y = 0.0f;
    int max_kernel_i = 0;
    for (int i = 0; i < kernel_length2; i++) {
        if (kernel_y[i] > max_kernel_y) {
            max_kernel_y = kernel_y[i];
            max_kernel_i = i;
        }
    }

    for (int i = 0; i < kernel_length2; i++) {
        // Normalize
        kernel_y[i] = kernel_y[i] / max_kernel_y;
    }

    // Pad x-axis for the shorter one (is padding kernel even necessary???)
    if (data_length < true_length) {
        // Pad data_x
        const float diff = data_x[1] - data_x[0];
        float last = data_x[data_length - 1];
        for (int i = data_length; i < true_length; i++) {
            data_x[i] = last + diff;
            last = data_x[i];
        }
    } else if (kernel_length < true_length && kernel_length > 2) {
        // Pad kernel_x
        const float diff = kernel_x[1] - kernel_x[0];
        float last = kernel_x[kernel_length - 1];
        for (int i = kernel_length; i < true_length; i++) {
            kernel_x[i] = last + diff;
            last = kernel_x[i];
        }
    }

    // Prepare kernel
    float *real_kernel_y = calloc(true_length, sizeof(float));
    if (real_kernel_y == NULL) {
        UD_EPRINTF("Error allocating memory for real_kernel_y in DoubleDecon.\n");
        UD_EXIT(1);
    }

    const int part1_length = true_length - max_kernel_i;
    for (int i = 0; i < part1_length; i++) {
        real_kernel_y[i] = kernel_y[max_kernel_i + i];
    }
    for (int i = 0; i < max_kernel_i; i++) {
        real_kernel_y[part1_length + i] = kernel_y[i];
    }

    // Run Richardson-Lucy deconvolution
    float *doubledec = calloc(true_length, sizeof(float));
    if (doubledec == NULL) {
        UD_EPRINTF("Error allocating memory for doubledec in DoubleDecon.\n");
        UD_EXIT(1);
    }
    dd_deconv2(real_kernel_y, data_y, true_length, doubledec);

    // printf("Copying results to Decon struct.\n");
    int lb = nearfast(data_x, config->masslb, true_length);
    if (data_x[lb] < config->masslb) lb++;
    int ub = nearfast(data_x, config->massub, true_length);
    if (data_x[ub] > config->massub) ub--;
    const int write_length = ub - lb + 1;
    if (write_length > decon->mlen) {
        // printf("Warning: new length exceeds previous mlen.\n");
        free(decon->massaxis);
        free(decon->massaxisval);
        decon->massaxis = (float *) calloc(write_length, sizeof(float));
        decon->massaxisval = (float *) calloc(write_length, sizeof(float));
        if (decon->massaxis == NULL || decon->massaxisval == NULL) {
            UD_EPRINTF("Error: Config or Decon struct is NULL in DoubleDecon.\n");
            UD_EXIT(1);
        }
    }

    // Copy results to the Decon struct
    for (int i = 0; i < write_length; i++) {
        decon->massaxis[i] = data_x[i + lb];
        decon->massaxisval[i] = doubledec[i + lb];
    }

    decon->mlen = write_length;
    // printf("Results copied to Decon.\n");

    // Free memory
    if (kernel_x != kernel_x_init) free(kernel_x);
    if (kernel_y != kernel_y_init) free(kernel_y);

    free(real_kernel_y);
    free(data_x);
    free(data_y);
    free(doubledec);

    free(kernel_x_init);
    free(kernel_y_init);

}

#else // UNIDEC_NO_FFTW

// Built without FFTW (UNIDEC_NO_FFTW). Only DoubleDec needs Fourier
// transforms, so everything else works as usual. If DoubleDec is switched
// on, stop with a clear message instead of skipping it silently.
void DoubleDecon(const Config *config, Decon *decon) {
    UD_EPRINTF("UniDec was built without FFTW support; DoubleDec is unavailable.\n");
    UD_EXIT(16);
}

#endif // UNIDEC_NO_FFTW
