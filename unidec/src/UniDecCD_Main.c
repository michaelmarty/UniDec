//
// Created by mm96978 on 7/9/2025.
//

#include "UniDecCD_Main.h"
#include "UD_charge.h"



void setup_blur_z(int * zupind, int * zloind, const float *mzdat, const float *zdat, const int lines, const float adductmass, const float mzranges[4], const int size[3])
{
	#pragma omp parallel for schedule(dynamic)
	for (int i = 0; i < lines; i++) {
		charge_blur_neighbors(&zupind[i], &zloind[i], i, lines, mzdat[i], zdat[i],
		                      adductmass, mzranges, size);
	}
}


void setup_blur_m(int* mupind, int* mloind, const float* mzdat, const float* zdat, const int lines, const float adductmass, const float mzranges[4], const int size[3], const float molig)
{
	#pragma omp parallel for schedule(dynamic)
	for (int i = 0; i < lines; i++) {
		int upper, lower;
		mass_blur_neighbors(&upper, &lower, i, mzdat[i], zdat[i], adductmass, mzranges, size, molig);
		if (upper < 0) { upper = 0; }
		if (upper >= lines) { upper = lines - 1; }
		if (lower < 0) { lower = 0; }
		if (lower >= lines) { lower = lines - 1; }
		mupind[i] = upper;
		mloind[i] = lower;
	}
}

typedef struct {
	int length;
	int spectrum_length;
	float *real_work;
	fftwf_complex *spectrum_work;
	fftwf_plan forward;
	fftwf_plan backward;
} CDFFTContext;

static void destroy_fft_CD(CDFFTContext *fft)
{
	if (fft->forward != NULL) { fftwf_destroy_plan(fft->forward); }
	if (fft->backward != NULL) { fftwf_destroy_plan(fft->backward); }
	fftwf_free(fft->real_work);
	fftwf_free(fft->spectrum_work);
}

static int initialize_fft_CD(CDFFTContext *fft, const int size[3], const int length)
{
	fft->length = length;
	fft->spectrum_length = size[0] * (size[1] / 2 + 1);
	fft->real_work = fftwf_malloc((size_t)length * sizeof(float));
	fft->spectrum_work = fftwf_malloc((size_t)fft->spectrum_length * sizeof(fftwf_complex));
	if (fft->real_work == NULL || fft->spectrum_work == NULL) { return 0; }

	fft->forward = fftwf_plan_dft_r2c_2d(size[0], size[1], fft->real_work,
	                                   fft->spectrum_work, FFTW_ESTIMATE);
	fft->backward = fftwf_plan_dft_c2r_2d(size[0], size[1], fft->spectrum_work,
	                                    fft->real_work, FFTW_ESTIMATE);
	return fft->forward != NULL && fft->backward != NULL;
}

static void precompute_kernel_CD(CDFFTContext *fft, const float *kernel,
                                 fftwf_complex *kernel_spectrum)
{
	memcpy(fft->real_work, kernel, (size_t)fft->length * sizeof(float));
	fftwf_execute(fft->forward);
	memcpy(kernel_spectrum, fft->spectrum_work,
	       (size_t)fft->spectrum_length * sizeof(fftwf_complex));
}

static void fftconvolve_CD(float *output, const float *input, const fftwf_complex *kernel_spectrum,
                           const int conjugate_kernel, CDFFTContext *fft)
{
	memcpy(fft->real_work, input, (size_t)fft->length * sizeof(float));
	execute_real_fft_convolution(fft->forward, fft->backward, fft->spectrum_work,
	                             kernel_spectrum, fft->spectrum_length, conjugate_kernel, 32768);
	#pragma omp parallel for schedule(static) if(fft->length >= 32768)
	for (int i = 0; i < fft->length; i++) {
		output[i] = fft->real_work[i] / (float)fft->length;
	}
}


int run_unidec_CD(int argc, char* argv[], Config config) {

	const time_t starttime = time(NULL);
	int result = 1;

	printf("Opening File: %s\n", config.infile);
	const int lines = getfilelength(config.infile);

	int size[3] = { 0,0,0 };
	CDFFTContext fft = {0};
	fftwf_complex *kernel_spectrum = NULL;

	int* zupind = NULL, * zloind = NULL, * nztab = NULL;
	int* mupind = NULL, * mloind = NULL;
	char* barr = NULL;

	float* mzdat = NULL, * mzext = NULL,
		* zdat = NULL, * zext = NULL,
		* dataInt = NULL,
		* peakshape = NULL,
		* blur = NULL, * newblur = NULL, * newblur2 = NULL, * oldblur = NULL,
		* smooth_sums = NULL;

	//Reading In Data
	if (lines == 0) {
		fprintf(stderr, "Invalid CD grid dimensions: input is empty\n");
		goto cleanup;
	}
	mzdat = calloc(lines, sizeof(float));
	zdat = calloc(lines, sizeof(float));
	dataInt = calloc(lines, sizeof(float));
	if (mzdat == NULL || zdat == NULL || dataInt == NULL) {
		fprintf(stderr, "Error allocating memory for data arrays\n");
		goto cleanup;
	}
	readfile3(config.infile, lines, mzdat, zdat, dataInt);

	if (!ValidateRectangularGrid(mzdat, zdat, lines, size)) {
		fprintf(stderr, "Invalid CD grid: expected finite, increasing m/z and charge axes with identical charge coordinates in every m/z block\n");
		goto cleanup;
	}
	size[2] = lines;
	printf("Dimensions of data: %d mz by %d z: %d total\n", size[0], size[1], lines);
	if (lines > 155E6) { printf("Warning: May exceed system memory capacity\n"); }

	if (!initialize_fft_CD(&fft, size, lines)) {
		fprintf(stderr, "Error creating CD real FFT workspace or plans\n");
		goto cleanup;
	}

	//Extracting mz and z ranges
	mzext = calloc(size[0], sizeof(float));
	zext = calloc(size[1], sizeof(float));
	if (mzext == NULL || zext == NULL) {
		fprintf(stderr, "Error allocating memory for mz and z extents\n");
		goto cleanup;
	}
	PullXY(mzext, zext, mzdat, zdat, size);
	nztab = calloc(size[1], sizeof(int));
	if (nztab == NULL) {
		fprintf(stderr, "Error allocating memory for charge states\n");
		goto cleanup;
	}
	int suppression_harmonic = config.suppression_harmonic;
	if (!setup_suppression_ztab(nztab, zext, size[1]) && suppression_harmonic > 0) {
		printf("Harmonic suppression requires a consecutive, nonzero integer charge axis; skipping it.\n");
		suppression_harmonic = 0;
	}
	float mzranges[4] = { 0,0,0,0 };
	mzranges[0] = mzext[0];
	mzranges[1] = mzext[size[0] - 1];
	mzranges[2] = zext[0];
	mzranges[3] = zext[size[1] - 1];
	printf("MZ Range: %f to %f\n", mzranges[0], mzranges[1]);
	printf("Z Range: %f to %f\n", mzranges[2], mzranges[3]);
	const float maxint = Max(dataInt, lines);
	const int no_signal = maxint == 0 && IsAllZero(dataInt, lines);
	printf("Max Int: %f\n", maxint);
	const float betafactor = maxint > 1 ? maxint : 1;

	// Set up the kernel and its spectrum.
	peakshape = calloc(lines, sizeof(float));
	kernel_spectrum = fftwf_malloc((size_t)fft.spectrum_length * sizeof(fftwf_complex));
	if (peakshape == NULL || kernel_spectrum == NULL) {
		fprintf(stderr, "Error allocating memory for CD peak shape and spectrum\n");
		goto cleanup;
	}

	//Make Peak Shape Kernel
	MakeKernel2D(peakshape, size, mzext, zext, config.mzsig, config.csig, config.psfun, config.zpsfun);
	// Richardson-Lucy omits the H^T(1) denominator and therefore requires
	// a unit-area response kernel to conserve the input signal.
	NormSum(peakshape, lines);
	// Precompute FFTs
	precompute_kernel_CD(&fft, peakshape, kernel_spectrum);

	printf("Peak Shape Set, %d %d %f\n", config.psfun, config.zpsfun, Max(peakshape, size[0] * size[1]));


	//Set up charge blur
	zupind = calloc(lines, sizeof(int));
	zloind = calloc(lines, sizeof(int));
	if (zupind == NULL || zloind == NULL) {
		fprintf(stderr, "Error allocating memory for charge blur indices\n");
		goto cleanup;
	}
	if (config.zsig != 0) { setup_blur_z(zupind, zloind, mzdat, zdat, lines, config.adductmass, mzranges, size);
	printf("Charge Blur Set. Suppression: %d %f %d %d\n", config.suppression_topn, config.suppression_topx, config.suppression_satellite, config.suppression_harmonic);
	}

	//Set up mass blur
	mupind = calloc(lines, sizeof(int));
	mloind = calloc(lines, sizeof(int));
	if (mupind == NULL || mloind == NULL) {
		fprintf(stderr, "Error allocating memory for mass blur indices\n");
		goto cleanup;
	}
	if (config.msig != 0) { setup_blur_m(mupind, mloind, mzdat, zdat, lines, config.adductmass, mzranges, size, config.molig);
	printf("Mass Blur Set: %f %f\n", config.molig, config.msig);
	}


	//Set up iteration
	blur = calloc(lines, sizeof(float));
	newblur = calloc(lines, sizeof(float));
	newblur2 = calloc(lines, sizeof(float));
	oldblur = calloc(lines, sizeof(float));
	smooth_sums = calloc(size[1], sizeof(float));
	barr = calloc(lines, sizeof(char));
	if (blur == NULL || newblur == NULL || newblur2 == NULL || oldblur == NULL || smooth_sums == NULL || barr == NULL) {
		fprintf(stderr, "Error allocating memory for iteration arrays\n");
		goto cleanup;
	}
	for (int i = 0; i < lines; i++) { barr[i] = 1; }
	size_t matsize = lines * sizeof(float);
	memcpy(blur, dataInt, matsize);
	memcpy(oldblur, blur, matsize);

	printf("Iterating...");
	//Iterating
	float conv=0;
	int off = 0;
	int m;
	for (m = 0; !no_signal && m < config.numit; m++) {
		// Apply softmax
		if (config.beta > 0) {
			softargmax(blur, size[0], size[1], config.beta/betafactor);
		}
		// Apply point smoothing
		if (config.psig > 0) {
			point_smoothing(blur, newblur, smooth_sums, barr, size[0], size[1], abs((int)config.psig));
		}
		// Apply the same charge-state suppression modes as regular UniDec.
		if (m > config.suppression_startit &&
			(config.suppression_satellite > 0 || suppression_harmonic > 0 ||
			 config.suppression_topn > 0 || config.suppression_topx > 0)) {
			apply_suppressions(blur, newblur, size[0], size[1],
				config.suppression_satellite, suppression_harmonic, nztab,
				config.suppression_topn, config.suppression_topx, config.suppression_percent);
		}
		// Apply charge smoothing
		if (config.zsig!=0) {
			blur_neighbors_in_place(blur, newblur, zupind, zloind, lines, config.zsig);
		}
		// Apply mass smoothing
		if (config.msig != 0) {
			blur_neighbors_in_place(blur, newblur, mupind, mloind, lines, config.msig);
		}

		// Richardson Lucy
		fftconvolve_CD(newblur, blur, kernel_spectrum, 0, &fft);
		#pragma omp parallel for schedule(dynamic)
		for (int i = 0; i < lines; i++) {
			if(newblur[i]!=0){
				newblur2[i] = dataInt[i] / newblur[i];
			}
			else {
				newblur2[i] = 0;
			}
		}
		fftconvolve_CD(newblur, newblur2, kernel_spectrum, 1, &fft);
		#pragma omp parallel for schedule(dynamic)
		for (int i = 0; i < lines; i++) {
			blur[i] = blur[i] * newblur[i];
		}

		//Determine the metrics for conversion. Only do this every 10% to speed up. Stop loop if converged
		if (config.numit < 10 || m % 10 == 0 || m % 10 == 1 || m>0.9 * config.numit) {
			float diff = 0;
			float tot = 0;
			for (int i = 0; i < lines; i++)
			{
				diff += powf((blur[i] - oldblur[i]), 2);
				tot += blur[i];
			}
			if (tot != 0) { conv = (diff / tot); }
			else {
				if (conv == 12345678) { printf("m/z vs. charge grid is zero. Iteration: %d\n", m); break; }
				else { conv = 12345678; }
			}

			if (conv < 0.000001) {
				if (off == 1 && config.numit > 0) {
					printf("Converged in %d iterations.\n", m);
					break;
				}
				off = 1;
			}
			memcpy(oldblur, blur, matsize);
		}

	}

	printf("Completed %d iterations.\n", m);
	//Writing outputs

	//Outputting Fit Reconvolved Data as newblur2
	if (!no_signal) { fftconvolve_CD(newblur2, blur, kernel_spectrum, 0, &fft); }
	//Normalize if necessary
	if (config.datanorm == 1) {
		float blurmax = Max(newblur2, lines);
		if (maxint != 0 && blurmax != 0) {
			Normalize(lines, newblur2, blurmax / maxint);
		}
	}
	ApplyCutoff(newblur2, 0, lines);
	//Write the fitdat file
	char* suffixfit = "fitdat";
	if (!write1D(config.outfile, suffixfit, newblur2, lines)) { goto cleanup; }

	//Writing Main Output

	//Reconvolve if necessary
	if (config.rawflag == 0 && !no_signal) {
		MakeKernel2D(peakshape, size, mzext, zext, config.mzsig, 0, config.psfun, config.zpsfun);
		// Profile reconvolution must not change the total deconvolved signal.
		NormSum(peakshape, lines);
		precompute_kernel_CD(&fft, peakshape, kernel_spectrum);

		fftconvolve_CD(blur, blur, kernel_spectrum, 0, &fft);
		printf("Reconvolved with m/z dimension\n");
	}

	//Normalize if necessary
	if (config.datanorm == 1) {
		float blurmax = Max(blur, lines);
		if (maxint != 0 && blurmax != 0) {
			Normalize(lines, blur, blurmax / maxint);
		}
		printf("Maxes: %f %f\n", blurmax, maxint);
	}
	//Write the Output file
	ApplyCutoff(blur, 0, lines);

	// Write to text
	char outstring4[510];
	sprintf(outstring4, "%s%s", config.outfile, output_suffix(config.outfile, "_decon.txt"));
	FILE *out_ptr = fopen(outstring4, "w");
	if (out_ptr == NULL) {
		fprintf(stderr, "Error Opening %s\n", outstring4);
		goto cleanup;
	}
	for (int i = 0; i < lines; i++)
	{
		if (fprintf(out_ptr, "%f\n", blur[i]) < 0) {
			finish_output_file(out_ptr, outstring4, 1);
			goto cleanup;
		}
	}
	if (!finish_output_file(out_ptr, outstring4, 0)) { goto cleanup; }
	printf("Wrote Deconvolution Output to: %s\n", outstring4);
	result = no_signal ? UNIDEC_EXIT_NO_SIGNAL : 0;
	if (no_signal) {
		fprintf(stderr, "Input intensities are all zero. Wrote blank spectrum outputs.\n");
	}

cleanup:
	free(mzdat);
	free(zdat);
	free(dataInt);

	free(blur);
	free(newblur);
	free(newblur2);
	free(oldblur);
	free(smooth_sums);
	free(barr);

	free(peakshape);
	fftwf_free(kernel_spectrum);

	free(zloind);
	free(zupind);
	free(mloind);
	free(mupind);
	free(mzext);
	free(zext);
	free(nztab);

	destroy_fft_CD(&fft);

	if (result == 0) {
		printf("\nDone in %ds!\n", (int)difftime(time(NULL), starttime));
	}
	return result;
}
