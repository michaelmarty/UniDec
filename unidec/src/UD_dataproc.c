//
// Created by mm96978 on 7/8/2025.
//
#include "UD_dataproc.h"


//Pool data
int pool1d(float **oldmz, float **oldint, const int oldlen, const float mzbins)
{
	int newlen = oldlen/(int)mzbins;

	if (oldlen > newlen* (int) mzbins)
	{
		newlen++;
	}

	//declare memory for new arrays
	float *newmz = calloc(newlen, sizeof(float));
	float *newint = calloc(newlen, sizeof(float));

	// printf("%d %d %d\n", oldlen, newlen, mzbins);
	for (int i = 0; i < newlen; i++)
	{
		float mz = 0;
		float val = 0;
		float bins = 0;
		for(int j=0; j< (int) mzbins; j++)
		{
			const int index = i* (int) mzbins + j;
			if (index < oldlen)
			{
				mz += (*oldmz)[index];
				val += (*oldint)[index];
				bins += 1;
			}
		}
		newmz[i] = mz / bins;
		newint[i] = val/ bins;
	}

	//Bookkeeping
	*oldmz = realloc(*oldmz, newlen * sizeof(float));
	*oldint = realloc(*oldint, newlen * sizeof(float));
	if (*oldmz == NULL) { free(newmz); free(newint); return 0; }
	if (*oldint == NULL) { free(newmz); free(newint); return 0; }
	memcpy(*oldmz, newmz, sizeof(float)*newlen);
	memcpy(*oldint, newint, sizeof(float)*newlen);

	free(newmz);
	free(newint);

	return newlen;
}


//Chop data
int chop1d(float **oldmz, float **oldint, const int oldlen, const float min, const float max)
{
	//int silent = 0;
	const float maxval = Max(*oldmz, oldlen);
	const float minval = Min(*oldmz, oldlen);
	//if (silent == 0) { printf("Test %f %f\n", minval, maxval); }
	if (maxval<max && minval>min){
		return oldlen;
	}

	//get new length
	int newlen = 0;
	for (int i = 0; i < oldlen; i++){
		if ((*oldmz)[i] >= min && (*oldmz)[i] <= max) {
			newlen++;
		}
	}

	if (newlen >= oldlen)
	{
		return oldlen;
	}
	//if (silent == 0) { printf("Test2 %d\n", newlen); }
	//declare memory for new arrays
	float *newmz = calloc(newlen, sizeof(float));
	float *newint = calloc(newlen, sizeof(float));

	//Fill new arrays
	newlen = 0;
	for (int i = 0; i < oldlen; i++)
	{
		if ((*oldmz)[i] >= min && (*oldmz)[i] <= max)
		{
			newmz[newlen] = (*oldmz)[i];
			newint[newlen] = (*oldint)[i];
			newlen++;
		}
	}

	//if (silent == 0) { printf("Test3 %d\n", newlen); }
	//Bookkeeping
	*oldmz = realloc(*oldmz, newlen * sizeof(float));
	*oldint = realloc(*oldint, newlen * sizeof(float));
	if (*oldmz == NULL) { free(newmz); free(newint); return 0; }
	if (*oldint == NULL) { free(newmz); free(newint); return 0; }
	//if (silent == 0) { printf("Test3.5 %d\n", newlen); }
	memcpy(*oldmz, newmz, sizeof(float)*newlen);
	memcpy(*oldint, newint, sizeof(float)*newlen);
	//if (silent == 0) { printf("Test4 %d\n", newlen); }
	free(newmz);
	free(newint);
	//if (silent == 0) { printf("Test5 %d\n", newlen); }
	return newlen;
}

//Remove duplicates
int remove_duplicates(float **oldmz, float **oldint, int oldlen)
{
	int newlen = 1;
	float val = 0;

	//get new length
	for (int i = 0; i < oldlen-1; i++)
	{
		if ((*oldmz)[i] != (*oldmz)[i+1])
		{
			newlen++;
		}
	}

	if (newlen >= oldlen)
	{
		return oldlen;
	}

	//declare memory for new arrays
	float *newmz = calloc(newlen, sizeof(float));
	float *newint = calloc(newlen, sizeof(float));

	//Fill new arrays
	newlen = 0;
	for (int i = 0; i < oldlen - 1; i++)
	{
		if ((*oldmz)[i] != (*oldmz)[i + 1])
		{
			newmz[newlen] = (*oldmz)[i];
			newint[newlen] = (*oldint)[i]+val;
			newlen++;
			val = 0;
		}
		else
		{
			val += (*oldint)[i];
		}
	}
	newmz[newlen] = (*oldmz)[oldlen-1];
	newint[newlen] = (*oldint)[oldlen-1] + val;
	newlen++;

	//Bookkeeping
	*oldmz = realloc(*oldmz, newlen * sizeof(float));
	*oldint = realloc(*oldint, newlen * sizeof(float));
	if (*oldmz == NULL) { free(newmz); free(newint); return 0; }
	if (*oldint == NULL) { free(newmz); free(newint); return 0; }
	memcpy(*oldmz, newmz, sizeof(float)*newlen);
	memcpy(*oldint, newint, sizeof(float)*newlen);

	free(newmz);
	free(newint);
	//printf("Removed %d Duplicates\n", oldlen - newlen);
	return newlen;
}

//Remove middle zeros
int remove_middle_zeros(float **oldmz, float **oldint, int oldlen)
{
	int newlen = 2;

	//get new length
	for (int i = 1; i < oldlen - 1; i++)
	{
		if ((*oldint)[i] != 0 || (*oldint)[i - 1] != 0 || (*oldint)[i + 1] != 0)
		{
			newlen++;
		}
	}

	if (newlen >= oldlen)
	{
		return oldlen;
	}

	//declare memory for new arrays
	float *newmz = calloc(newlen, sizeof(float));
	float *newint = calloc(newlen, sizeof(float));

	//Fill new arrays
	newlen = 0;
	newmz[newlen] = (*oldmz)[0];
	newint[newlen] = (*oldint)[0];
	newlen++;
	for (int i = 1; i < oldlen - 1; i++)
	{
		if ((*oldint)[i] != 0 || (*oldint)[i - 1] != 0 || (*oldint)[i + 1] != 0)
		{
			newmz[newlen] = (*oldmz)[i];
			newint[newlen] = (*oldint)[i];
			newlen++;

		}
	}
	newmz[newlen] = (*oldmz)[oldlen-1];
	newint[newlen] = (*oldint)[oldlen-1];
	newlen++;

	//Bookkeeping
	*oldmz = realloc(*oldmz, newlen * sizeof(float));
	*oldint = realloc(*oldint, newlen * sizeof(float));
	if (*oldmz == NULL) { free(newmz); free(newint); return 0; }
	if (*oldint == NULL) { free(newmz); free(newint); return 0; }
	memcpy(*oldmz, newmz, sizeof(float)*newlen);
	memcpy(*oldint, newint, sizeof(float)*newlen);

	free(newmz);
	free(newint);
	//printf("Removed %d Middle Zeros\n", oldlen - newlen);
	return newlen;
}

//Normalize
void norm1d(float *dataInt, const int lengthmz)
{
	const float maxval = Max(dataInt, lengthmz);
	if(maxval>0){
		for (int i = 0; i < lengthmz; i++)
		{
			dataInt[i] /= maxval;
		}
	}
}

void background_subtract(float *dataInt, const int bsub, const int lengthmz)
{
	const int radius = abs(bsub);
	float *background = calloc(lengthmz, sizeof(float));
	// Get Local Mins
	for (int i=0; i < lengthmz; i++)
	{
		int start = i - radius;
		int end = i + radius + 1;
		if (start < 0) { start = 0; }
		if (end > lengthmz) { end = lengthmz; }
		float min = dataInt[start];
		for (int j = start+1; j < end; j++)
		{
			if (dataInt[j] < min) { min = dataInt[j]; }
		}
		background[i] = min;
	}
	// Smooth Local Mins and Subtract
	const int gaussian_radius = radius * 3;
	const int threshold = gaussian_radius * 2 + 1;
	float *gaussian = calloc(threshold, sizeof(float));
	for (int i = 0; i < threshold; i++)
	{
		gaussian[i] = ndis((float) i, (float) gaussian_radius, (float) radius);
	}

	#pragma omp parallel for schedule(dynamic)
	for (int i = 0; i < lengthmz; i++)
	{
		int start = i - gaussian_radius;
		int end = i + gaussian_radius + 1;
		if (start < 0) { start = 0; }
		if (end > lengthmz) { end = lengthmz; }
		float val = 0;
		for (int j = start; j < end; j++)
		{
			val += background[j] * gaussian[j - i + gaussian_radius];
		}
		dataInt[i] -= val;
	}
	free(background);
	free(gaussian);
}

// A comparator function used by qsort
int compare(const void* a, const void* b)
{
	return (int) (*(float*)a - *(float*)b);
}

// A comparator function used by qsort
int compare_highest_first(const void* b, const void* a)
{
	return (int) (*(float*)a - *(float*)b);
}

//Cut out the lowest x percent of the data
int data_reduction(float **oldmz, float **oldint, int oldlen, const float redper)
{
	int newlen = 0;

	//Create the sort array and load it with intensities
	float *sortint = calloc(oldlen, sizeof(float));
	memcpy(sortint, oldint, sizeof(float) * oldlen);
	//Sort it
	qsort(sortint, oldlen, sizeof(float), compare);

	//Find the index redper percent of the way through the list
	int index = (int)redper * oldlen / 100;
	if (index < 0) { index = 0; }
	if (index >= oldlen) { index = oldlen - 2; }

	// Get the cutoff at that index
	const float cutoff = sortint[index];
	//printf("Cutoff: %f\n", cutoff);

	//get new length
	for (int i = 0; i < oldlen; i++)
	{
		if ((*oldint)[i] >= cutoff)
		{
			newlen++;
		}
	}

	//Some checks
	if (newlen >= oldlen) {
		free(sortint);
		return oldlen;
	}
	if (newlen < 3) { UD_PRINTF("Warning: Aggressive Data Reduction!!! Lower the data reduction percentage\n\n"); }

	//declare memory for new arrays
	float *newmz = calloc(newlen, sizeof(float));
	float *newint = calloc(newlen, sizeof(float));

	//Fill new arrays
	newlen = 0;
	for (int i = 0; i < oldlen; i++)
	{
		if ((*oldint)[i] >= cutoff)
		{
			newmz[newlen] = (*oldmz)[i];
			newint[newlen] = (*oldint)[i];
			newlen++;
		}
	}

	//Bookkeeping
	*oldmz = realloc(*oldmz, newlen * sizeof(float));
	*oldint = realloc(*oldint, newlen * sizeof(float));
	if (*oldmz == NULL) { free(newmz); free(newint); free(sortint); return 0; }
	if (*oldint == NULL) { free(newmz); free(newint); free(sortint); return 0; }
	memcpy(*oldmz, newmz, sizeof(float) * newlen);
	memcpy(*oldint, newint, sizeof(float) * newlen);

	free(newmz);
	free(newint);
	free(sortint);
	return newlen;
}


void process_data(int argc, char *argv[], Config config)
{
	float *dataMZ = NULL;
	float *dataInt = NULL;
	char dataset[1024];
	char outdat[1024];
	char strval[1024];

	//Read In Data
	strcpy(dataset, "/ms_dataset");
	snprintf(strval, sizeof(strval), "/%d", config.active_index);
	strcat(dataset, strval);
	if (config.silent == 0) { UD_PRINTF("Processing HDF5 Data Set: %s\n", dataset); }

	strjoin(dataset, "/raw_data", outdat);
	int lengthmz = mh5getfilelength(config.file_id, outdat);

	dataMZ = calloc(lengthmz, sizeof(float));
	dataInt = calloc(lengthmz, sizeof(float));
	mh5readfile2d(config.file_id, outdat, lengthmz, dataMZ, dataInt);
	int silent = config.silent;
	if (silent == 0) { UD_PRINTF("Length of Data: %d \n", lengthmz); }

	//Bin
	if (config.mzbins > 1)
	{
		if (silent == 0) { UD_PRINTF("Binning data every %f data points\n", config.mzbins); }
		lengthmz = pool1d(&dataMZ, &dataInt, lengthmz, config.mzbins);
	}

	//Chop
	if (lengthmz > 0 && (config.minmz >= 0 || config.maxmz >= 0))
	{
		if (silent == 0) { UD_PRINTF("Chopping data to range: %f %f\n", config.minmz, config.maxmz); }
		const float lower = config.minmz >= 0 ? config.minmz : -INFINITY;
		const float upper = config.maxmz >= 0 ? config.maxmz : INFINITY;
		lengthmz = chop1d(&dataMZ, &dataInt, lengthmz, lower, upper);
	}

	//Remove Zeros
	if (silent == 0) { UD_PRINTF("Removing zeros %d\n", lengthmz); }
	lengthmz = remove_middle_zeros(&dataMZ, &dataInt, lengthmz);

	//Remove Duplicates
	lengthmz = remove_duplicates(&dataMZ, &dataInt, lengthmz);
	if (silent == 0) { UD_PRINTF("New Length %d\n", lengthmz); }

	//Background subtraction
	if (config.bsub != 0)
	{
		if (silent == 0) { UD_PRINTF("Background Subtraction: %f\n", config.bsub); }
		background_subtract(dataInt, (int) config.bsub, lengthmz);
	}

	if (config.datareduction != 0)
	{
		if (silent == 0) { UD_PRINTF("Data Reduction: %f\n", config.datareduction); }
		lengthmz = data_reduction(&dataMZ, &dataInt, lengthmz, config.datareduction);
	}

	if (config.intthresh != 0)
	{
		if (silent == 0) { UD_PRINTF("Intensity Threshold: %f", config.intthresh); }
		ApplyCutoff(dataInt, config.intthresh, lengthmz);
		lengthmz = remove_middle_zeros(&dataMZ, &dataInt, lengthmz);
		if (silent == 0) { UD_PRINTF(" Length %d\n", lengthmz); }
	}

	//Normalize
	if (config.datanorm == 1)
	{
		if (silent == 0) { UD_PRINTF("Normalizing\n"); }
		norm1d(dataInt, lengthmz);
	}

	//Remove any weird negatives
	if (silent == 0) { UD_PRINTF("Removing negatives\n"); }
	ApplyCutoff(dataInt, 0, lengthmz);

	config.speedyflag = 0;
	//Write data to processed_data
	strjoin(dataset, "/processed_data", outdat);
	if (silent == 0) { UD_PRINTF("\tWriting to: %s...", outdat); }
	mh5writefile2d(config.file_id, outdat, lengthmz, dataMZ, dataInt);

	// Set the grids as needed
	set_needs_grids(config.file_id);

	// Free everything
	free(dataMZ);
	free(dataInt);
	if (silent == 0) { UD_PRINTF("Done\n"); }
}
