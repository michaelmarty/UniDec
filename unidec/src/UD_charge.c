//
// Created by mm96978 on 7/9/2025.
//

#include "UD_charge.h"
#include <stdint.h>

void blur_neighbors_in_place(float *restrict data, float *restrict scratch,
                             const int *restrict upinds, const int *restrict loinds,
                             const int length, const float floor)
{
	if (floor > 0) {
		#pragma omp simd
		for (int i = 0; i < length; i++) {
			const float value = logf(data[i] + floor);
			scratch[i] = isnan(value) || isinf(value) ? 0 : value;
		}
		/* Keep the cached logs in scratch until all neighbor reads are complete. */
		#pragma omp simd
		for (int i = 0; i < length; i++) {
			const float center = scratch[i];
			const float lower = scratch[loinds[i]];
			const float upper = scratch[upinds[i]];
			const float value = expf((center + lower + upper) / 3.0f) - floor;
			data[i] = value > 0 ? value : 0;
		}
	} else {
		const float ratio = fabsf(floor);
		#pragma omp simd
		for (int i = 0; i < length; i++) {
			scratch[i] = (data[i] + data[loinds[i]] * ratio + data[upinds[i]] * ratio) / 3.0f;
		}
		memcpy(data, scratch, (size_t)length * sizeof(float));
	}
}

static float blur_mz_bin(const float mz, const float mz_start, const float mz_span,
                         const int mz_count)
{
	return roundf((mz - mz_start) / mz_span * (float)(mz_count - 1));
}

static int charge_blur_index(const float bin, const int mz_count, const int charge_count,
                             const int charge_index, const int index, const int length)
{
	if (!(bin >= 0 && bin < (double)mz_count)) { return index; }
	const int64_t neighbor = (int64_t)charge_count * (int)bin + charge_index;
	if (neighbor < 0) { return 0; }
	if (neighbor >= length) { return length - 1; }
	return (int)neighbor;
}

void charge_blur_neighbors(int *upper, int *lower, const int index, const int length,
                           const float mz, const float z, const float adductmass,
                           const float mzranges[4], const int size[3])
{
	*upper = index;
	*lower = index;
	const float mz_span = mzranges[1] - mzranges[0];
	if (mz_span == 0) { return; }

	const int charge = (int)z;
	const int charge_index = (int)(z - mzranges[2]);
	const float mass = calcmass(mz, charge, adductmass);
	if (z != mzranges[3] && charge != -1) {
		const float upper_mz = calcmz(mass, charge + 1, adductmass);
		const float bin = blur_mz_bin(upper_mz, mzranges[0], mz_span, size[0]);
		*upper = charge_blur_index(bin, size[0], size[1], charge_index + 1, index, length);
	}
	if (charge_index != 0 && charge != 1) {
		const float lower_mz = calcmz(mass, charge - 1, adductmass);
		const float bin = blur_mz_bin(lower_mz, mzranges[0], mz_span, size[0]);
		*lower = charge_blur_index(bin, size[0], size[1], charge_index - 1, index, length);
	}
}

static int mass_blur_index(const float mz, const float mz_start, const float mz_span,
                           const int size[3], const int charge_index, const int index)
{
	const float bin = blur_mz_bin(mz, mz_start, mz_span, size[0]);
	if (bin >= 0 && bin < (double)size[0]) {
		return index2D(size[1], (int)bin, charge_index);
	}
	return index;
}

void mass_blur_neighbors(int *upper, int *lower, const int index, const float mz,
                         const float z, const float adductmass, const float mzranges[4],
                         const int size[3], const float molig)
{
	const float mz_span = mzranges[1] - mzranges[0];
	const int charge = (int)z;
	if (mz_span == 0 || charge == 0) {
		*upper = index;
		*lower = index;
		return;
	}
	const int charge_index = (int)(z - mzranges[2]);
	const float mass = calcmass(mz, charge, adductmass);
	const float upper_mz = calcmz(mass + molig, charge, adductmass);
	const float lower_mz = calcmz(mass - molig, charge, adductmass);
	*upper = mass_blur_index(upper_mz, mzranges[0], mz_span, size, charge_index, index);
	*lower = mass_blur_index(lower_mz, mzranges[0], mz_span, size, charge_index, index);
}

void z_slice(const float *ivals, const int mindex, float *zdat, const int zlen, const float thresh)
{
	for (int i = 0; i < zlen; i++)
	{
		const float val= ivals[index2D(zlen, mindex, i)];
		if (val > thresh) { zdat[i] = val; }
		else {zdat[i] = 0;}
	}
}

void z_slice_range(const float *ivals, const int mindex1, const int mindex2, float *zdat, const int zlen, const float thresh)
{
	for (int i = mindex1; i <= mindex2; i++)
	{
		for (int j = 0; j < zlen; j++)
		{
			const float val = ivals[index2D(zlen, i, j)];
			if (val > thresh) { zdat[j] += val; }
		}
	}
}

float extract_zmax(Config config, const float peak, const float *xvals, const float *yvals, const float *zvals, const int mlen, const int zlen, const float thresh)
{
	if (peak < xvals[0]) { return 0; }
	if (peak > xvals[mlen - 1]) { return 0; }

	float thresh2 = thresh * Max(zvals, mlen * zlen);
	//printf("thresh2 %f %f\n", thresh2, thresh);

	float *zdat = calloc(zlen, sizeof(float));
	if (zdat == NULL) {
		printf("Error allocating memory for zdat.\n");
		return 1;
	}
	if(config.exwindow<=0){
		int pos = nearfast(xvals, peak, mlen);
		z_slice(zvals, pos, zdat, zlen, thresh2);
	}
	else {
		int pos1 = nearfast(xvals, peak - config.exwindow, mlen);
		int pos2 = nearfast(xvals, peak + config.exwindow, mlen);
		z_slice_range(zvals, pos1, pos2, zdat, zlen, thresh2);
	}
	int maxpos = ArgMax(zdat, zlen);
	float maxval = yvals[maxpos];
	free(zdat);
	return maxval;
}

float extract_zcom(Config config, const float peak, const float *xvals, const float *yvals, const float *zvals, const int mlen, const int zlen, const float thresh)
{
	if (peak < xvals[0]) { return 0; }
	if (peak > xvals[mlen - 1]) { return 0; }

	float thresh2 = thresh*Max(zvals, mlen*zlen);
	//printf("thresh2 %f %f\n", thresh2, thresh);

	float *zdat = calloc(zlen, sizeof(float));
	if (zdat == NULL) {
		printf("Error allocating memory for zdat.\n");
		return 1;
	}

	if (config.exwindow <= 0) {
		int pos = nearfast(xvals, peak, mlen);
		z_slice(zvals, pos, zdat, zlen, thresh2);
	}
	else {
		int pos1 = nearfast(xvals, peak - config.exwindow, mlen);
		int pos2 = nearfast(xvals, peak + config.exwindow, mlen);
		z_slice_range(zvals, pos1, pos2, zdat, zlen, thresh2);
	}
	float sum = 0;
	float sum_z = 0;

	for (int i = 0; i < zlen; i++)
	{
		float x = yvals[i];
		float y = zdat[i];
		//printf("Test\n x %f\n y %f\n", x, y);
		sum_z += y;
		sum += x*y;
	}
	if (sum_z > 0) { sum /= sum_z; }
	free(zdat);
	return sum;
}

float charge_extract_switch(const Config config, const float peak, const float *xvals, const float *yvals, const float *zvals, const int mlen, const int zlen)
{
	float output = 0;
	//config.exwindow = 100000;
	//config.exchoice = 2;
	int swint = config.exchoicez;
	//if (config.exchoice == 4) swint = 0;
	//if (config.exchoice == 3) swint = 1;
	//if (config.exchoice == 5) swint = 3;
	//if (config.exchoice == 6) swint = 2;
	float thresh = config.exthresh/100;

	switch (swint)
	{
	case 0:
		//printf("Extracting Exact Z Max\n");
		output = extract_zmax(config, peak, xvals, yvals, zvals, mlen, zlen, thresh);
		break;
	case 1:
		//printf("Extracting Exact Z COM\n");
		output = extract_zcom(config, peak, xvals, yvals, zvals, mlen, zlen, thresh);
		break;
	/*
	case 2:
		//printf("Extracting Exact Z COM 10 \n");
		output = extract_zcom(config, peak, xvals, yvals, zvals, mlen, zlen, 0.1);
		break;
	case 3:
		//printf("Extracting Exact Z COM 50\n");
		output = extract_zcom(config, peak, xvals, yvals, zvals, mlen, zlen, 0.5);
		break;
	case 4:
		//printf("Extracting Exact Z COM 5\n");
		output = extract_zcom(config, peak, xvals, yvals, zvals, mlen, zlen, 0.05);
		break;
	case 5:
		//printf("Extracting Exact Z COM 2.5\n");
		output = extract_zcom(config, peak, xvals, yvals, zvals, mlen, zlen, 0.025);
		break;
	case 6:
		//printf("Extracting Exact Z COM 1\n");
		output = extract_zcom(config, peak, xvals, yvals, zvals, mlen, zlen, 0.01);
		break;*/
	default:
		printf("Invalid Extraction Choice: %d\n", config.exchoicez);
		output = 0;
	}
	//printf("test %f\n", output);
	return output;
}


void charge_peak_extracts(int argc, char *argv[], Config config, const int ultra)
{
	char dataset[1024];
	char outdat[1024];
	char strval[1024];
	char outdat2[1024];
	char outdat3[1024];
	char pdataset[1024];
	char poutdat[1024];

	strcpy(pdataset, "/peaks");
	if(ultra){ strjoin(pdataset, "/ultrapeakdata", poutdat); }
	else{ strjoin(pdataset, "/peakdata", poutdat); }
	printf("Importing Charge Peaks: %s\n", poutdat);

	int plen = mh5getfilelength(config.file_id, poutdat);
	float *peakx = NULL;
	peakx = calloc(plen, sizeof(float));
	if (peakx == NULL) {
		printf("Error allocating memory for peakx.\n");
		exit(1);
	}

	mh5readfile2dcolumn(config.file_id, poutdat, plen, peakx, 0);

	int num = 0;
	num = int_attr(config.file_id, "/ms_dataset", "num", num);

	float *extracts = NULL;
	int newlen = plen * num;
	extracts = calloc(newlen, sizeof(float));
	if (extracts == NULL) {
		printf("Error allocating memory for extracts.\n");
		free(peakx);
		exit(1);
	}

	for (int i = 0; i < num; i++)
	{
		strcpy(dataset, "/ms_dataset");
		sprintf(strval, "/%d", i);
		strcat(dataset, strval);
		//printf("Processing HDF5 Data Set: %s\n", dataset);
		strjoin(dataset, "/mass_data", outdat);
		strjoin(dataset, "/charge_data", outdat2);
		strjoin(dataset, "/mass_grid", outdat3);

		int masslen = mh5getfilelength(config.file_id, outdat);
		int zlen = mh5getfilelength(config.file_id, outdat2);
		const int glen = mh5getfilelength(config.file_id, outdat3);
		if (masslen <= 0 || zlen <= 0 || glen / zlen != masslen || glen % zlen != 0) {
			free(peakx);
			free(extracts);
			UD_EPRINTF("Invalid HDF5 mass grid size in %s.\n", outdat3);
			UD_EXIT(12);
		}

		float *mass_ints = NULL;
		float *massaxis = NULL;
		mass_ints = calloc(masslen, sizeof(float));
		massaxis = calloc(masslen, sizeof(float));
		if (mass_ints == NULL || massaxis == NULL) {
			printf("Error allocating memory for mass_ints or massaxis.\n");
			free(peakx);
			free(extracts);
			exit(1);
		}
		mh5readfile2d(config.file_id, outdat, masslen, massaxis, mass_ints);
		free(mass_ints);

		float *zints = NULL;
		float *zaxis = NULL;
		zints = calloc(zlen, sizeof(float));
		zaxis = calloc(zlen, sizeof(float));
		if (zints == NULL || zaxis == NULL) {
			printf("Error allocating memory for zints or zaxis.\n");
			free(peakx);
			free(extracts);
			free(massaxis);
			exit(1);
		}
		mh5readfile2d(config.file_id, outdat2, zlen, zaxis, zints);
		free(zints);

		float *grid = NULL;
		grid = calloc(glen, sizeof(float));
		if (grid == NULL) {
			printf("Error allocating memory for grid.\n");
			free(peakx);
			free(extracts);
			free(massaxis);
			free(zaxis);
			exit(1);
		}
		mh5readfile1d(config.file_id, outdat3, glen, grid);
		float sum = 0;
		float max = 0;
		for (int j = 0; j < plen; j++)
		{
			float peak = peakx[j];
			float val = charge_extract_switch(config, peak, massaxis, zaxis, grid, masslen, zlen);
			extracts[index2D(plen, i, j)] = val;
			sum += val;
			if (val > max) { max = val; }
			//printf("Extracts %d %d %f %f %f\n", i, j, max, val, sum);
		}
		//Normalize
		if (max > 0 && config.exnormz == 1)
		{
			for (int j = 0; j < plen; j++)
			{
				extracts[index2D(plen, i, j)] /= max;
				//printf("Extracts %d %d %f %f\n", i, j, extracts[index2D(plen, i, j)], max);
			}
		}
		if (sum > 0 && config.exnormz == 2)
		{
			for (int j = 0; j < plen; j++)
			{
				extracts[index2D(plen, i, j)] /= sum;
				//printf("Extracts %d %d %f\n", i, j, extracts[index2D(plen, i, j)]);
			}
		}
		free(massaxis);
		free(zaxis);
		free(grid);

	}

	if (config.exnormz == 3 || config.exnormz == 4)
	{
		for (int j = 0; j < plen; j++)
		{
			float max = 0;
			float sum = 0;
			for (int i = 0; i < num; i++)
			{
				if (extracts[index2D(plen, i, j)] > max) { max = extracts[index2D(plen, i, j)]; }
				sum += extracts[index2D(plen, i, j)];
			}
			if (config.exnormz == 4) { max = sum; }
			if (max > 0)
			{
				for (int i = 0; i < num; i++)
				{
					extracts[index2D(plen, i, j)] /= max;
				}
			}
		}
	}

	strcpy(dataset, "/peaks");
	if (!makegroup(config.file_id, dataset)) { UD_EXIT(1); }
	if (ultra)
		strjoin(dataset, "/ultrazextracts", outdat);
	else
		strjoin(dataset, "/extracts", outdat);
	printf("\tWriting Charge Extracts to: %s\t%d %d %f %f\n", outdat, config.exchoicez, config.exnormz, config.exwindow, config.exthresh);
	if (!mh5writefile2d_grid(config.file_id, outdat, num, plen, extracts)) { UD_EXIT(1); }
	free(peakx);
	free(extracts);
	//printf("Success!\n");
}
