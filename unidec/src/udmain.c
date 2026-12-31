//
// Created by mm96978 on 7/8/2025.
//
/*
* UniDec_Main.h
*
*  Created on : 29 December 2016
* Author : Michael.Marty
*/

//
// Copyright 2015 University of Oxford
// Copyright 2016 University of Arizona
//
//

#include "udmain.h"
#include "udfastmath.h"

#ifdef _OPENMP
#include <omp.h>
#endif

typedef struct IterationTimings {
	double softmax;
	double point_smoothing;
	double suppression;
	double blur;
	double richardson_lucy;
	double convergence;
} IterationTimings;

typedef enum {
	SETUP_READY,
	SETUP_EMPTY,
	SETUP_INVALID
} DeconSetup;

static double IterationWallTime(void) {
#ifdef _OPENMP
	return omp_get_wtime();
#else
	struct timespec now;
	timespec_get(&now, TIME_UTC);
	return (double)now.tv_sec + (double)now.tv_nsec * 1e-9;
#endif
}


Decon ExitToBlank(const Config config, Decon decon)
{
	const int l = config.lengthmz * config.numz;
	decon.blur = calloc(l, sizeof(float));
	decon.newblur = calloc(l, sizeof(float));
	return decon;
}

void SetupInputs(const Config config, Input *inp, const int verbose){
	//.............................................................
	//
	//          Set the Mass Values to Exclude
	//
	//...............................................................

	// Check inputs
	if (verbose ==1 ) {UD_PRINTF("Checking inputs: %f %d\n", inp->dataMZ[0], config.lengthmz);}

	CalcMasses(&config, inp);

	//Allocates the memory for the boolean array of whether to test a value
	inp->barr = calloc(config.lengthmz * config.numz, sizeof(char));
	//Tells the algorithm to ignore data that are equal to zero
	ignorezeros(inp->barr, inp->dataInt, config.lengthmz, config.numz);
	if (verbose == 1) { UD_PRINTF("Ignored Zeros. Length: %d\n", config.lengthmz);  }

	//Sets limits based on mass range and any test masses
	SetLimits(config, inp);
	if (verbose == 1) { UD_PRINTF("Set limits\n"); }

	//Manual Assignments
	if (config.manualflag == 1)
	{
		ManualAssign(inp->dataMZ, inp->barr, inp->nztab, config);
		if (verbose == 1) { UD_PRINTF("Setup Manual Assign\n"); }
	}
}


DeconSetup SetupDeconvolution(const Config config, const Input inp, Decon *decon, IntraDecon *intra, const int silent)
{
	if (config.variablepw != 0) {
		if (inp.fwhmlist == NULL) {
			UD_EPRINTF("Variable peak width requires one FWHM value per m/z point.\n");
			return SETUP_INVALID;
		}
		for (int i = 0; i < config.lengthmz; i++) {
			if (!isfinite(inp.fwhmlist[i]) || inp.fwhmlist[i] <= 0) {
				UD_EPRINTF("Invalid FWHM value at index %d: %g.\n", i, inp.fwhmlist[i]);
				return SETUP_INVALID;
			}
		}
	}
	// Set up memory and copy in binary array
	intra->ln = config.lengthmz * config.numz;
	intra->barr = calloc(intra->ln, sizeof(char));
	memcpy(intra->barr, inp.barr, (size_t)intra->ln * sizeof(char));

	//...................................................................
	//
	//     Sets the mzdist with the peak shape
	//
	//....................................................................

	SetUpPeakShape(config, inp, decon, silent, silent == 0);

	//....................................................
	//
	//    Setting up the neighborhood blur
	//
	//......................................................

	SetUpBlur(config, inp, intra, silent);

	//...................................................
	//
	//  Setting up and running the iteration
	//
	//.........................................................

	//Applies the intensity threshold to kill peaks
	if (config.intthresh != -1) { KillB(inp.dataInt, intra->barr, config.intthresh, config.lengthmz, config.numz); }

	//Creates an intial probability matrix, decon->blur, of 1 for each element
	decon->blur = calloc(intra->ln, sizeof(float));
	decon->newblur = calloc(intra->ln, sizeof(float));
	intra->oldblur = calloc(intra->ln, sizeof(float));
	intra->rl_deltas = malloc((size_t)config.lengthmz * sizeof(float));
	intra->rl_denom = malloc((size_t)config.lengthmz * sizeof(float));
	const int needs_grid_scratch = config.psig >= 1 || config.suppression_satellite > 0 ||
		config.suppression_harmonic > 0 || config.suppression_topn > 0 || config.suppression_topx > 0;
	if (needs_grid_scratch) {
		intra->smoothing_scratch = malloc((size_t)intra->ln * sizeof(float));
	}
	if (config.psig >= 1) {
		const int blocks = point_smoothing_block_count(config.lengthmz, abs((int)config.psig));
		intra->smoothing_sums = malloc((size_t)blocks * config.numz * sizeof(double));
	}
	if (config.zsig >= 0 && config.msig >= 0 && intra->numclose > 1) {
		intra->log_blur = malloc((size_t)intra->ln * sizeof(float));
	}
	if (intra->rl_deltas == NULL || intra->rl_denom == NULL ||
		(needs_grid_scratch && intra->smoothing_scratch == NULL) ||
		(config.psig >= 1 && intra->smoothing_sums == NULL) ||
		(config.zsig >= 0 && config.msig >= 0 && intra->numclose > 1 && intra->log_blur == NULL)) {
		UD_EPRINTF("Error allocating iteration scratch arrays.\n");
		UD_EXIT(11);
	}

	if (config.baselineflag == 1) {
		UD_PRINTF("Auto Baseline Mode On: %d\n", config.aggressiveflag);
		decon->baseline = calloc(config.lengthmz, sizeof(float));
		decon->noise = calloc(config.lengthmz, sizeof(float));
	}

	//#pragma omp parallel for private (i,j), schedule(auto)
	for (int i = 0; i < config.lengthmz; i++)
	{
		float val = inp.dataInt[i] / ((float)(config.numz + 2));
		if (config.baselineflag == 1) {
			decon->baseline[i] = val;
			decon->noise[i] = val;
		}

		for (int j = 0; j < config.numz; j++)
		{
			if (intra->barr[index2D(config.numz, i, j)] == 1) {
				decon->blur[index2D(config.numz, i, j)] = val;
			}
			else
			{
				decon->blur[index2D(config.numz, i, j)] = 0;
			}
		}
	}
	memcpy(intra->oldblur, decon->blur, sizeof(float) * config.lengthmz * config.numz);
	memcpy(decon->newblur, decon->blur, sizeof(float) * config.lengthmz * config.numz);


	// ............
	//
	// Run Baseline Subtraction if needed, otherwise just copy data over
	//
	// ..................

	intra->dataInt2 = calloc(config.lengthmz, sizeof(float));
	memcpy(intra->dataInt2, inp.dataInt, sizeof(float) * config.lengthmz);

	if (config.baselineflag == 1)
	{
		if (config.mzsig != 0)
		{
			deconvolve_baseline(config.lengthmz, inp.dataMZ, inp.dataInt, decon->baseline, fabsf(config.mzsig));
			if (config.aggressiveflag == 2)
			{
				for (int i = 0; i < 10; i++)
				{
					deconvolve_baseline(config.lengthmz, inp.dataMZ, inp.dataInt, decon->baseline, fabsf(config.mzsig));
				}
				for (int i = 0; i < config.lengthmz; i++)
				{
					if (decon->baseline[i] > 0) {
						intra->dataInt2[i] -= decon->baseline[i];
					}
				}
				//memcpy(decon.baseline, dataInt2, sizeof(float)*config.lengthmz);
			}
		}
		else
		{
			UD_PRINTF("Ignoring baseline subtraction because peak width is 0\n");
		}
	}

	//Determine the maximum intensity in the data for the betafactor
	float dmax = Max(intra->dataInt2, config.lengthmz);
	if (dmax > 1) { intra->betafactor=dmax; }

	// Final check that there are actually possible data in the set
	for (int i = 0; i < intra->ln; i++)
	{
		if (intra->barr[i] == 1) { return SETUP_READY; }
	}
	return SETUP_EMPTY;
}

int CheckConvergence(const Config *config, Decon * decon, IntraDecon *intra, int iterations, const int silent) {
	float diff = 0;
	float tot = 0;
	#pragma omp parallel for reduction(+:diff,tot) schedule(static)
	for (int i = 0; i < intra->ln; i++)
	{
		if (intra->barr[i] == 1)
		{
			const float delta = decon->blur[i] - intra->oldblur[i];
			diff += delta * delta;
			tot += decon->blur[i];
		}
	}
	if (tot != 0) { decon->conv = (diff / tot); }
	else {
		if (decon->conv == 12345678) { UD_PRINTF("m/z vs. charge grid is zero. Iteration: %d\n", iterations); return 1; }
	}

	//printf("Iteration: %d Convergence: %f\n", iterations, decon.conv);
	if (decon->conv < 0.000001) {
		if (intra->off == 1 && config->numit > 0) {
			if (silent == 0) { UD_PRINTF("Converged in %d iterations.\n", iterations); }
			return 1;
		}
		intra->off = 1;
	}
	memcpy(intra->oldblur, decon->blur, (size_t) intra->ln * sizeof(float));
	return 0;
}

void RunIteration(const Config *config, Decon *decon, IntraDecon * intra, const Input *inp, int iterations,
	IterationTimings *timings) {
	decon->iterations = iterations;
	// if (config.minratio > 0){
	// 	adjust_ratios(config, barr, intra.numclose, closeind, decon.blur);
	// }

	// Softmax
	if (config->beta > 0 && iterations > 0)
	{
		const double start = timings != NULL ? IterationWallTime() : 0;
		softargmax_portable(decon->blur, config->lengthmz, config->numz, config->beta/intra->betafactor);
		if (timings != NULL) { timings->softmax += IterationWallTime() - start; }
		//printf("Beta %f\n", beta);
		// softmax_peakwidth(config, decon, decon.blur, barr, config.beta/betafactor);
	}

	// Point Smoothing
	if (config->psig >= 1 && iterations > 0)
	{
		const double start = timings != NULL ? IterationWallTime() : 0;
		point_smoothing_blocks(decon->blur, intra->smoothing_scratch, intra->smoothing_sums, intra->barr,
			config->lengthmz, config->numz, abs((int)config->psig));
		// Reuse the previous grid as scratch for the next operation.
		float *previous_blur = decon->blur;
		decon->blur = intra->smoothing_scratch;
		intra->smoothing_scratch = previous_blur;
		if (timings != NULL) { timings->point_smoothing += IterationWallTime() - start; }
		//printf("Point Smoothed %f\n", config.psig);
	}

	// Suppression options
	const double suppression_start = timings != NULL ? IterationWallTime() : 0;
	if (iterations > config->suppression_startit &&
		(config->suppression_satellite > 0 || config->suppression_harmonic > 0 ||
		 config->suppression_topn > 0 || config->suppression_topx > 0)) {
		apply_suppressions(decon->blur, intra->smoothing_scratch, config->lengthmz, config->numz,
			config->suppression_satellite, config->suppression_harmonic, inp->nztab,
			config->suppression_topn, config->suppression_topx, config->suppression_percent);
	}
	if (timings != NULL) { timings->suppression += IterationWallTime() - suppression_start; }


	//Run Blurs
	const double blur_start = timings != NULL ? IterationWallTime() : 0;
	ApplyBlur(config, intra, decon->newblur, decon->blur);
	if (timings != NULL) { timings->blur += IterationWallTime() - blur_start; }

	//Run Richardson-Lucy Deconvolution
	const double rl_start = timings != NULL ? IterationWallTime() : 0;
	deconvolve_iteration_speedy(config, decon, intra, inp->dataMZ);
	if (timings != NULL) { timings->richardson_lucy += IterationWallTime() - rl_start; }
}

void SetupOutputs(const Config config, Decon * decon, const IntraDecon intra, const Input inp, const int silent) {
		//................................................................
	//
	//     Setting up the outputs
	//
	//...............................................................

	//Determine the maximum intensity in the blur matrix
	float blurmax = Max(decon->blur, config.lengthmz * config.numz);
	float cutoff = 0;
	if (blurmax != 0) { cutoff = 0.000001f; }

	//Apply The Cutoff
	ApplyCutoff(decon->blur, blurmax * cutoff, config.lengthmz * config.numz);


	//Calculate the fit data and error.
	decon->fitdat = calloc(config.lengthmz, sizeof(float));
	float fitdatnorm = 1;
	if (config.netflag == 1) {
		decon->error = NetFitError(&config, decon, inp.dataInt, &decon->rsquared);
	}
	else {
		decon->error = errfunspeedy(config, *decon, inp.dataInt, &decon->rsquared, &fitdatnorm);
	}

	//Fix issues with fitdat and consecutive zero data points
	//TODO: It might be possible to build this in to convolve_simp so that this isn't necessary but it would require a 1D barr.
	if (config.intthresh != -1)
	{
		#pragma omp parallel for
		for (int i = 0; i < config.lengthmz; i++)
		{
			if (inp.dataInt[i] == 0 &&
				((i > 0 && inp.dataInt[i - 1] == 0) ||
				 (i + 1 < config.lengthmz && inp.dataInt[i + 1] == 0)))
			{
				decon->fitdat[i] = 0;
			}
		}
	}


	// Charge scaling (orbimode)
	if (config.orbimode == 1)
	{
		UD_PRINTF("Rescaling charge states and normalizing ");
		charge_scaling(decon->blur, inp.nztab, config.lengthmz, config.numz);
		//simp_norm(config.lengthmz * config.numz, decon.blur);
		UD_PRINTF("Done\n");
	}

	//newblur is repurposed as the convolution of blur by the mz peaks shape
	float newblurmax = blurmax;
	if ((config.rawflag == 0 || config.rawflag == 2)) {
		// The net's matrix is already in observed (peak-broadened) units.
		if (config.mzsig != 0 && config.netflag != 1) {
			newblurmax = Reconvolve(config, decon, intra.barr);
		}
		else
		{
			memcpy(decon->newblur, decon->blur, (size_t)intra.ln * sizeof(float));
		}
		if (config.rescale_newblur != 0) {
			#pragma omp parallel for schedule(auto)
			for (int i = 0; i < intra.ln; i++) {
				decon->newblur[i] *= fitdatnorm;
			}
			newblurmax *= fitdatnorm;
		}
	}


	//.......................................................
	//
	//  Mass space outputs
	//
	//..........................................................

	//Determine the maximum and minimum allowed masses.
	float massmax = config.masslb;
	float massmin = config.massub;
	if (config.fixedmassaxis == 0) {
		for (int i = 0; i < config.lengthmz; i++)
		{
			for (int j = 0; j < config.numz; j++)
			{
				if (decon->newblur[index2D(config.numz, i, j)] * (float) intra.barr[index2D(config.numz, i, j)] > newblurmax * cutoff)
				{
					float testmax = inp.mtab[index2D(config.numz, i, j)] + config.psmzthresh * (float) inp.nztab[j]+config.massbins;
					float testmin = inp.mtab[index2D(config.numz, i, j)] - config.psmzthresh * (float) inp.nztab[j];

					//To prevent really wierd decimals
					testmin = roundf(testmin / config.massbins) * config.massbins;
					testmax = roundf(testmax / config.massbins) * config.massbins;

					if (testmax > massmax){	massmax = testmax;}
					if (testmin < massmin){	massmin = testmin;}
				}
			}
		}
		if (silent == 0){UD_PRINTF("Massmin: %f  ", massmin); UD_PRINTF("Massmax: %f  ", massmax);}
	}
	else { massmax = config.massub; massmin = config.masslb; }

	//Checks to make sure the mass axis is good and makes a dummy axis if not
	decon->mlen = (int)((massmax - massmin) / config.massbins);
	// Fast output retains the summed mass spectrum and omits the per-charge grid.
	const int keep_mass_grid = !config.meta_fast && (config.rawflag == 0 || config.rawflag == 1);
	if (decon->mlen < 1) {
		UD_PRINTF("ERROR: No masses detected. Length: %d\n", decon->mlen);
		massmax = config.massub;
		massmin = config.masslb;
		decon->mlen = (int)((massmax - massmin) / config.massbins);

		//Declare the memory
		decon->massaxis = calloc(decon->mlen, sizeof(float));
		decon->massaxisval = calloc(decon->mlen, sizeof(float));
		if (keep_mass_grid) {
			decon->massgrid = calloc((size_t)decon->mlen * config.numz, sizeof(float));
		}

		//Create the mass axis
		for (int i = 0; i < decon->mlen; i++)
		{
			decon->massaxis[i] = massmin + (float) i * config.massbins;
		}
		decon->uniscore = 0;
	}
	else {

		//Declare the memory
		decon->massaxis = calloc(decon->mlen, sizeof(float));
		decon->massaxisval = calloc(decon->mlen, sizeof(float));
		if (keep_mass_grid) {
			decon->massgrid = calloc((size_t)decon->mlen * config.numz, sizeof(float));
		}
		if (silent == 0) { UD_PRINTF("Mass axis length: %d\n", decon->mlen); }


		//Create the mass axis
		for (int i = 0; i < decon->mlen; i++)
		{
			decon->massaxis[i] = massmin + (float) i * config.massbins;
		}

		//Determine the mass intensities from m/z grid
		if (config.poolflag == 0) {
			IntegrateTransform(config, decon, inp.mtab, massmax, massmin);
		}
		else if (config.poolflag == 1) {
			InterpolateTransform(config, decon, &inp);
		}
		else if (config.poolflag == 2) {
			SmartTransform(config, decon, &inp);
		}
		else {
			UD_PRINTF("Invalid poolflag %d\n", config.poolflag);
			UD_EXIT(1987);
		}

		//.....................................
		// Scores
		// .......................................

		if (silent == 0 && keep_mass_grid) {
			//Note this will not execute if the mass axis is bad
			float scorethreshold = 0;
			decon->uniscore = score(config, decon, inp, scorethreshold, silent);
		}

		// Run DoubleDec if it's checked
		if (config.doubledec && blurmax > 0) { // Use Python to confirm kernel file is selected
			UD_PRINTF("Running DoubleDec now\n");
			DoubleDecon(&config, decon);
		}
	}
}


Decon MainDeconvolution(const Config config, const Input inp, const int silent)
{
	//Insert time
	time_t starttime;
	starttime = clock();

	Decon decon = InitDecon();
	IntraDecon intra = InitIntraDecon();

	const DeconSetup setup = SetupDeconvolution(config, inp, &decon, &intra, silent);

	if (setup == SETUP_INVALID) {
		decon = ExitToBlank(config, decon);
		FreeIntraDecon(intra);
		return(decon);
	}
	if (setup == SETUP_EMPTY && silent == 0) {
		UD_PRINTF("No m/z-charge points remain after smoothing setup and intensity filtering. Writing blank outputs.\n");
	}

	//Run the iteration

	// if (config.minratio > 0 && config.variablepw > 0){
	// 	check_ratios(config, inp, barr, intra->numclose, closeind, decon.blur);
	// }

	// UniDecNet replaces the iterative fit. It uses the input mask (zeros, mass limits and manual assignments), as in
	// training, not the one SetUpBlur and KillB pruned for the iterations; the outputs then read the same mask.
	if (config.netflag == 1 && setup == SETUP_READY) {
		memcpy(intra.barr, inp.barr, (size_t)intra.ln * sizeof(char));
		NetDeconvolution(&config, &inp, &decon, intra.barr, silent);
	}
	else if (silent == 0) { UD_PRINTF("Iterating..."); }

	// The initialized zero grids still need fit and mass outputs.
	const int max_iterations = setup == SETUP_EMPTY || config.netflag == 1 ? 0 : abs(config.numit);
	const int final_convergence_start = 9 * max_iterations / 10;
	IterationTimings timings = {0};
	IterationTimings *timing_ptr = silent == 0 ? &timings : NULL;
	for (int iterations = 0; iterations < max_iterations; iterations++)
	{
		// Run the iteration
		RunIteration(&config, &decon, &intra, &inp, iterations, timing_ptr);

		//Determine the metrics for conversion. Only do this every 10% to speed up.
		if (max_iterations < 10 || iterations == 1 || iterations % 10 == 0 ||
			iterations >= final_convergence_start) {
			const double convergence_start = timing_ptr != NULL ? IterationWallTime() : 0;
			int converged = CheckConvergence(&config, &decon, &intra, iterations, silent);
			if (timing_ptr != NULL) { timings.convergence += IterationWallTime() - convergence_start; }
			if (converged == 1) { break; }
		}
	}
	if (timing_ptr != NULL) {
		const double timed_total = timings.softmax + timings.point_smoothing + timings.suppression +
			timings.blur + timings.richardson_lucy + timings.convergence;
		UD_PRINTF("\nIteration Stage Times (s): Softmax %.6f  PointSmooth %.6f  Suppression %.6f  "
			"Blur %.6f  RichardsonLucy %.6f  Convergence %.6f  Total %.6f\n",
			timings.softmax, timings.point_smoothing, timings.suppression, timings.blur,
			timings.richardson_lucy, timings.convergence, timed_total);
	}

	SetupOutputs(config, &decon, intra, inp, silent);

	// Print out time
	if (silent == 0) { UD_PRINTF("Deconvolution Time: %f\n", (float)(clock() - starttime) / CLOCKS_PER_SEC); }

	//Free Memory
	FreeIntraDecon(intra);
	return decon;
}



int check_1d_smoothing(const Config *config) {
	if (config->netflag != 1 && config->zsig == 0 && config->msig == 0) {
		UD_EPRINTF("Charge and mass smoothing cannot both be zero. Set at least one to a nonzero value.\n");
		return UNIDEC_EXIT_NO_SMOOTHING;
	}
	return 0;
}

int run_unidec_core(Config config, Input inp, Decon *decon, const int verbose) {
	const int status = check_1d_smoothing(&config);
	if (status != 0) { return status; }
	// Setup the inputs
	SetupInputs(config, &inp, verbose);

	//Run the main Deconvolution
	// Treat subnormals the same way on every platform, then restore the caller's mode.
	const uint64_t fp_mode = ud_get_fp_mode();
	#pragma omp parallel
	ud_set_fp_mode(ud_flush_subnormals(fp_mode));
	*decon = MainDeconvolution(config, inp, config.silent);
	#pragma omp parallel
	ud_set_fp_mode(fp_mode);

	// SetupInputs() allocated mtab and barr in this function's copy of inp,
	// which the caller never sees. Decon keeps no pointer to them, so free
	// them here; otherwise every call leaks both arrays.
	free(inp.mtab);
	free(inp.barr);

	if (verbose == 1) { UD_PRINTF("Decon Done\n"); }
	return 0;
}


int run_unidec(int argc, char *argv[], Config config) {
	const int status = check_1d_smoothing(&config);
	if (status != 0) { return status; }
	//Initialize
	clock_t starttime;
	starttime = clock();
	const int owns_hdf5_file = config.filetype == 1 && config.active_index == -2;
	if (owns_hdf5_file) {
		config.file_id = mh5openfile(argv[1]);
		if (config.file_id < 0) { return 2; }
	}

	int verbose = 0;
	if (argc>2)
	{
		if (strcmp(argv[2], "-verbose") == 0) { verbose = 1; }
	}

	// File Inputs
	Input inp = InitInputs();
	ReadInputs(&config, &inp);
	const int no_signal = config.active_index == -2 && IsAllZero(inp.dataInt, config.lengthmz);

	if (verbose == 1) { UD_PRINTF("Read Inputs\n"); }

	// Setup the Deconvolution
	Decon decon=InitDecon();

	//  Run the Deconvolution
	run_unidec_core(config, inp, &decon, verbose);

	//Write Everything
	const int wrote_decon = WriteDecon(config, &decon, &inp);
	if (wrote_decon && verbose == 1) { UD_PRINTF("Write Done\n"); }

	clock_t end = clock();
	float totaltime = (float)(end - starttime) / CLOCKS_PER_SEC;
	const int wrote_outputs = wrote_decon && WriteGlobalOutputs(config, decon, totaltime);

	//Free memory
	FreeInputs(inp);
	FreeDecon(decon);
	const int closed = !owns_hdf5_file || mh5closefile(config.file_id);
	if (!wrote_outputs || !closed) { return 1; }

	//printf("Error in the Fit: %f\n", decon.error);

	//Final Check that iterations worked and a reporter of the time consumed
	if (config.silent == 0) { UD_PRINTF("Finished with %d iterations in %f seconds!\n\n", decon.iterations, totaltime); }
	if (no_signal) {
		UD_EPRINTF("Input intensities are all zero. Wrote blank spectrum outputs.\n");
		return UNIDEC_EXIT_NO_SIGNAL;
	}
	return 0;
}
