//
// Created by mm96978 on 7/7/2025.
//

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L
#endif

#include "udio.h"
#include <ctype.h>
#include <stdint.h>


static int read_text_row(FILE *file, char *line, const int capacity)
{
    while (fgets(line, capacity, file) != NULL) {
        if (strchr(line, '\n') == NULL && !feof(file)) {
            const int next = fgetc(file);
            if (next != '\n' && (next != EOF || ferror(file))) { return -1; }
        }
        const char *value = line;
        while (isspace((unsigned char)*value)) { value++; }
        if (*value != '\0') { return 1; }
    }
    return ferror(file) ? -1 : 0;
}

void read_text_columns(const char *infile, const int length, const int width, float *const columns[])
{
    FILE *file = fopen(infile, "r");
    if (file == NULL) {
        UD_EPRINTF("Error opening %s\n", infile);
        UD_EXIT(1);
        return;
    }
    char line[4096];
    int row = 0;
    int status;
    while ((status = read_text_row(file, line, sizeof(line))) > 0 && row < length) {
        char *value = line;
        int col;
        for (col = 0; col < width; col++) {
            char *end;
            const float number = strtof(value, &end);
            if (end == value || (*end != '\0' && !isspace((unsigned char)*end))) { break; }
            columns[col][row] = number;
            while (isspace((unsigned char)*end)) { end++; }
            value = end;
        }
        if (col != width || *value != '\0') { break; }
        row++;
    }
    fclose(file);
    if (status != 0 || row != length) {
        if (width == 2) {
            UD_EPRINTF("Invalid text spectrum in %s at point %d: expected two numeric fields per row.\n",
                       infile, row);
        } else {
            UD_EPRINTF("Invalid text data in %s at point %d: expected %d numeric fields per row.\n",
                       infile, row, width);
        }
        UD_EXIT(12);
    }
}

void readfile(const char *infile, const int length, float *dataMZ, float *dataInt)
{
    float *const columns[] = {dataMZ, dataInt};
    read_text_columns(infile, length, 2, columns);
}

void readfile3(const char *infile, const int length, float *array1, float *array2, float *array3)
{
    float *const columns[] = {array1, array2, array3};
    read_text_columns(infile, length, 3, columns);
}

void readfile3bin(const char *infile, const int length, float *array1, float *array2, float *array3)
{
    FILE *file = fopen(infile, "rb");
    if (file == NULL) {
        UD_EPRINTF("Error opening %s\n", infile);
        UD_EXIT(1);
        return;
    }
    float records[1024][3];
    int row = 0;
    while (row < length) {
        const int remaining = length - row;
        const int count = remaining < 1024 ? remaining : 1024;
        if (fread(records, sizeof(records[0]), (size_t)count, file) != (size_t)count) { break; }
        for (int i = 0; i < count; i++) {
            array1[row + i] = records[i][0];
            array2[row + i] = records[i][1];
            array3[row + i] = records[i][2];
        }
        row += count;
    }
    const int complete = row == length && fgetc(file) == EOF && !ferror(file);
    fclose(file);
    if (!complete) {
        UD_EPRINTF("Invalid binary data in %s: expected exactly %d complete three-float records.\n",
                   infile, length);
        UD_EXIT(12);
    }
}

//Reads in list binary file.
void readfile1bin(const char *infile, const int lengthmz, float *data) {
    FILE *file_ptr = fopen(infile, "rb");
    if (file_ptr == 0) {
        UD_PRINTF("Error Opening %s\n", infile);
        UD_EXIT(1);
    }
	const size_t result = fread(data, sizeof(float), lengthmz, file_ptr);
	if (result != lengthmz) {
		UD_PRINTF("Error reading file %s: expected %d floats, got %zu\n", infile, lengthmz, result);
		fclose(file_ptr);
		UD_EXIT(1);
	}
    fclose(file_ptr);
}

int finish_output_file(FILE *file, const char *path, const int write_failed)
{
    const int failed = write_failed || ferror(file);
    if (fclose(file) != 0 || failed) {
        UD_EPRINTF("Error writing or closing output %s\n", path);
        return 0;
    }
    return 1;
}

int writefile1bin(const char *path, const int length, const float *data)
{
    FILE *file = fopen(path, "wb");
    if (file == NULL) {
        UD_EPRINTF("Error opening output %s\n", path);
        return 0;
    }
    const int failed = length < 0 ||
        (length > 0 && (data == NULL || fwrite(data, sizeof(float), (size_t)length, file) != (size_t)length));
    return finish_output_file(file, path, failed);
}

int write1D(char *outfile, char *suffix, const float *array, const int length)
{
    char path[1024];
    snprintf(path, sizeof(path), "%s%s%s.bin", outfile, output_suffix(outfile, "_"), suffix);
    if (!writefile1bin(path, length, array)) { return 0; }
    UD_PRINTF("File written to: %s\n", path);
    return 1;
}

static int write_text_pairs(const char *path, const float *array1, const float *array2, const int length)
{
    FILE *file = fopen(path, "w");
    if (file == NULL) {
        UD_EPRINTF("Error opening output %s\n", path);
        return 0;
    }
    for (int i = 0; i < length; i++) {
        if (fprintf(file, "%f %f\n", array1[i], array2[i]) < 0) {
            return finish_output_file(file, path, 1);
        }
    }
    return finish_output_file(file, path, 0);
}

int write2D(char *outfile, char *suffix, const float *array1, const float *array2, const int length)
{
    char path[1024];
    snprintf(path, sizeof(path), "%s%s%s.txt", outfile, output_suffix(outfile, "_"), suffix);
    if (!write_text_pairs(path, array1, array2, length)) { return 0; }
    UD_PRINTF("File written to: %s\n", path);
    return 1;
}

// Unused. Commented out in case it is needed again.
// int write3D(char *outfile, char *suffix, const float *array1, const float *array2, const float *array3, const int length)
// {
//     char path[1024];
//     snprintf(path, sizeof(path), "%s%s%s.txt", outfile, output_suffix(outfile, "_"), suffix);
//     FILE *file = fopen(path, "w");
//     if (file == NULL) {
//         UD_EPRINTF("Error opening output %s\n", path);
//         return 0;
//     }
//     for (int i = 0; i < length; i++) {
//         if (fprintf(file, "%f %f %f\n", array1[i], array2[i], array3[i]) < 0) {
//             return finish_output_file(file, path, 1);
//         }
//     }
//     if (!finish_output_file(file, path, 0)) { return 0; }
//     UD_PRINTF("File written to: %s\n", path);
//     return 1;
// }

void readmfile(const char *infile, const int length, float *testmasses)
{
    float *const columns[] = {testmasses};
    read_text_columns(infile, length, 1, columns);
}

// Count nonblank rows using the same record boundaries as the reader.
int getfilelength(const char *infile)
{
    FILE *file = fopen(infile, "r");
    if (file == NULL) {
        UD_EPRINTF("Error opening %s\n", infile);
        UD_EXIT(1);
        return 0;
    }
    char line[4096];
    int length = 0;
    int status;
    while ((status = read_text_row(file, line, sizeof(line))) > 0 && length < INT_MAX) {
        length++;
    }
    fclose(file);
    if (status != 0) {
        UD_EPRINTF("Cannot count text records in %s: row too long, too many rows, or read failure.\n", infile);
        UD_EXIT(12);
    }
    return length;
}

int getfilelengthbin(const char *infile, const int size, const int width)
{
    FILE *file = fopen(infile, "rb");
    if (file == NULL) {
        UD_EPRINTF("Error opening %s\n", infile);
        UD_EXIT(1);
        return 0;
    }
#ifdef _WIN32
    const int64_t bytes = _fseeki64(file, 0, SEEK_END) == 0 ? _ftelli64(file) : -1;
#else
    const int64_t bytes = fseeko(file, 0, SEEK_END) == 0 ? ftello(file) : -1;
#endif
    fclose(file);
    const int64_t record_size = (int64_t)size * width;
    if (bytes < 0 || size <= 0 || width <= 0 || bytes % record_size != 0 || bytes / record_size > INT_MAX) {
        UD_EPRINTF("Invalid binary data in %s: expected complete records and a supported file size.\n", infile);
        UD_EXIT(12);
        return 0;
    }
    return (int)(bytes / record_size);
}

static void validate_spectrum_length(const int lengthmz)
{
	if (lengthmz < 2) {
		UD_EPRINTF("Invalid spectrum: expected at least two m/z-intensity points, got %d.\n", lengthmz);
		UD_EXIT(12);
	}
}

static void validate_spectrum_values(const int lengthmz, const float *dataMZ, const float *dataInt)
{
	for (int i = 0; i < lengthmz; i++) {
		if (!isfinite(dataMZ[i]) || !isfinite(dataInt[i])) {
			UD_EPRINTF("Invalid spectrum: non-finite value at point %d.\n", i);
			UD_EXIT(12);
		}
	}
}


void ReadInputs(Config* config, Input* inp)
{

	if (config->filetype == 1) {
		if (config->active_index != -2)
		{
			strcpy(config->dataset, "/ms_dataset");
			char strval[1024];
			snprintf(strval, sizeof(strval), "/%d", config->active_index);
			strcat(config->dataset, strval);
			if (config->silent == 0) { UD_PRINTF("HDF5: %s\n", config->dataset); }
		}
		else
		{
			strcpy(config->dataset, "/ms_data");
		}

		char outdat[1024];
		strjoin(config->dataset, "/processed_data", outdat);
		//config->file_id = H5Fopen(argv[1], H5F_ACC_RDWR, H5P_DEFAULT);

		config->lengthmz = mh5getfilelength(config->file_id, outdat);
		validate_spectrum_length(config->lengthmz);
		inp->dataMZ = (float*)calloc(config->lengthmz, sizeof(float));
		inp->dataInt = (float*)calloc(config->lengthmz, sizeof(float));
		if (inp->dataMZ == NULL || inp->dataInt == NULL) {
			UD_PRINTF("Error allocating memory for data arrays\n");
			UD_EXIT(1);
		}
		mh5readfile2d(config->file_id, outdat, config->lengthmz, inp->dataMZ, inp->dataInt);
		if (config->silent == 0) { UD_PRINTF("Length of Data: %d \n", config->lengthmz); }
		if (config->variablepw != 0) {
			char fwhmdat[1024];
			strjoin(config->dataset, "/fwhm", fwhmdat);
			if (!check_group_noexit(config->file_id, fwhmdat, config->silent)) {
				UD_EPRINTF("Variable peak width requires HDF5 dataset %s.\n", fwhmdat);
				UD_EXIT(12);
			}
			const int fwhmlen = mh5getfilelength(config->file_id, fwhmdat);
			if (fwhmlen != config->lengthmz) {
				UD_EPRINTF("FWHM length %d does not match processed data length %d.\n", fwhmlen, config->lengthmz);
				UD_EXIT(12);
			}
			inp->fwhmlist = (float*)malloc((size_t)fwhmlen * sizeof(float));
			if (inp->fwhmlist == NULL) { UD_EPRINTF("Error allocating FWHM array.\n"); UD_EXIT(1); }
			mh5readfile1d(config->file_id, fwhmdat, fwhmlen, inp->fwhmlist);
		}

		//Check the length of the mfile and then read it in.
		if (config->mflag == 1)
		{
			config->mfilelen = mh5getfilelength(config->file_id, "/config/masslist");
			UD_PRINTF("Length of mfile: %d \n", config->mfilelen);
			inp->testmasses = (float*)malloc(sizeof(float) * config->mfilelen);
			mh5readfile1d(config->file_id, "/config/masslist", config->mfilelen, inp->testmasses);
		}
		else {
			inp->testmasses = (float*)malloc(sizeof(float) * config->mfilelen);
		}

	}
	else {

		//Calculate the length of the data file automatically
		config->lengthmz = getfilelength(config->infile);
		validate_spectrum_length(config->lengthmz);
		inp->dataMZ = (float*)calloc(config->lengthmz, sizeof(float));
		inp->dataInt = (float*)calloc(config->lengthmz, sizeof(float));
		if (inp->dataMZ == NULL || inp->dataInt == NULL) {
			UD_PRINTF("Error allocating memory for data arrays\n");
			UD_EXIT(1);
		}

		readfile(config->infile, config->lengthmz, inp->dataMZ, inp->dataInt);//load up the data array
		UD_PRINTF("Length of Data: %d \n", config->lengthmz);
		if (config->variablepw != 0) {
			if (config->fwhmfile[0] == '\0') {
				UD_EPRINTF("Variable peak width requires fwhmfile.\n");
				UD_EXIT(12);
			}
			const int fwhmlen = getfilelength(config->fwhmfile);
			if (fwhmlen != config->lengthmz) {
				UD_EPRINTF("FWHM length %d does not match processed data length %d.\n", fwhmlen, config->lengthmz);
				UD_EXIT(12);
			}
			inp->fwhmlist = (float*)malloc((size_t)fwhmlen * sizeof(float));
			if (inp->fwhmlist == NULL) { UD_EPRINTF("Error allocating FWHM array.\n"); UD_EXIT(1); }
			readmfile(config->fwhmfile, fwhmlen, inp->fwhmlist);
		}

		//Check the length of the mfile and then read it in.

		if (config->mflag == 1)
		{
			config->mfilelen = getfilelength(config->mfile);
			UD_PRINTF("Length of mfile: %d \n", config->mfilelen);
		}
		inp->testmasses = (float*)malloc(sizeof(float) * config->mfilelen);
		if (inp->testmasses == NULL) {
			UD_PRINTF("Error allocating memory for test masses\n");
			UD_EXIT(1);
		}
		if (config->mflag == 1)
		{
			readmfile(config->mfile, config->mfilelen, inp->testmasses);//read in mass tab
		}
	}

	validate_spectrum_values(config->lengthmz, inp->dataMZ, inp->dataInt);
	SetupZtab(*config, inp);
}

void SetupZtab(const Config config, Input *inp) {
	//This for loop creates a list of charge values
	inp->nztab = (int*)calloc(config.numz, sizeof(int));

	if (inp->nztab) {
		for (int i = 0; i < config.numz; i++) { inp->nztab[i] = i + config.startz; }

		//Test to make sure no charge state is zero
		for (int j = 0; j < config.numz; j++)
		{
			if (inp->nztab[j] == 0) { UD_PRINTF("Error: Charge state cannot be 0"); UD_EXIT(100); }
		}
		//Test to make sure no two data points has the same x value
		for (int i = 0; i < config.lengthmz - 1; i++)
		{
			if (inp->dataMZ[i] == inp->dataMZ[i + 1]) { UD_PRINTF("Error: Two data points are identical: %f %f \n\n", inp->dataMZ[i], inp->dataMZ[i + 1]); UD_EXIT(104); }
		}
	}
}

int WritePeaks(const Config config, const Decon *decon)
{
    char path[1024];
    strjoin(config.dataset, "/peaks", path);
    if (decon->plen < 0 || (size_t)decon->plen > SIZE_MAX / sizeof(float) / 4) {
        UD_EPRINTF("Invalid peak output size for %s\n", path);
        return 0;
    }
    float *peaks = malloc((size_t)(decon->plen > 0 ? decon->plen : 1) * 4 * sizeof(float));
    if (peaks == NULL) {
        UD_EPRINTF("Unable to allocate peak output for %s\n", path);
        return 0;
    }
    for (int i = 0; i < decon->plen; i++) {
        float *row = peaks + (size_t)i * 4;
        row[0] = decon->peakx[i];
        row[1] = decon->peaky[i];
        row[2] = decon->dscores[i];
        row[3] = (float)config.active_index;
    }
    const int success = mh5writefile2d_grid(config.file_id, path, decon->plen, 4, peaks);
    free(peaks);
    return success;
}

int WriteDecon(const Config config, const Decon *decon, const Input *inp)
{
    const hid_t file_id = config.file_id;
    const int keep_grids = !config.meta_fast && (config.rawflag == 0 || config.rawflag == 1);
    const float *mz_grid = config.rawflag == 0 ? decon->newblur : decon->blur;
    const int write_mass = config.rawflag >= 0 && config.rawflag <= 3;
    char path[1024];

    if (config.filetype == 0) {
        if (config.rawflag >= 0) {
            snprintf(path, sizeof(path), "%s%s", config.outfile, output_suffix(config.outfile, "_fitdat.bin"));
            if (!writefile1bin(path, config.lengthmz, decon->fitdat)) { return 0; }
            if (config.baselineflag == 1) {
                snprintf(path, sizeof(path), "%s%s", config.outfile, output_suffix(config.outfile, "_baseline.bin"));
                if (!writefile1bin(path, config.lengthmz, decon->baseline)) { return 0; }
            }
        }
        if (keep_grids) {
            snprintf(path, sizeof(path), "%s%s", config.outfile, output_suffix(config.outfile, "_grid.bin"));
            if (!writefile1bin(path, config.lengthmz * config.numz, mz_grid)) { return 0; }
            snprintf(path, sizeof(path), "%s%s", config.outfile, output_suffix(config.outfile, "_massgrid.bin"));
            if (!writefile1bin(path, decon->mlen * config.numz, decon->massgrid)) { return 0; }
        }
        if (write_mass) {
            snprintf(path, sizeof(path), "%s%s", config.outfile, output_suffix(config.outfile, "_mass.txt"));
            return write_text_pairs(path, decon->massaxis, decon->massaxisval, decon->mlen);
        }
        return 1;
    }

    if (!set_needs_grids(file_id)) { return 0; }
    strjoin(config.dataset, "/fit_data", path);
    if (decon->fitdat != NULL) {
        if (!mh5writefile1d(file_id, path, config.lengthmz, decon->fitdat)) { return 0; }
    } else if (!delete_group(file_id, path)) {
        return 0;
    }
    if (keep_grids) {
        strjoin(config.dataset, "/mz_grid", path);
        if (!mh5writefile1d(file_id, path, config.lengthmz * config.numz, mz_grid)) { return 0; }

        float *chargeaxis = malloc((size_t)config.numz * sizeof(float));
        float *chargedat = calloc(config.numz, sizeof(float));
        if (chargeaxis == NULL || chargedat == NULL) {
            free(chargeaxis);
            free(chargedat);
            UD_EPRINTF("Unable to allocate charge output for %s\n", config.dataset);
            return 0;
        }
        for (int j = 0; j < config.numz; j++) {
            chargeaxis[j] = (float)inp->nztab[j];
            for (int i = 0; i < config.lengthmz; i++) {
                chargedat[j] += decon->newblur[index2D(config.numz, i, j)];
            }
        }
        strjoin(config.dataset, "/charge_data", path);
        const int success = mh5writefile2d(file_id, path, config.numz, chargeaxis, chargedat);
        free(chargeaxis);
        free(chargedat);
        if (!success) { return 0; }

        strjoin(config.dataset, "/mass_grid", path);
        if (!mh5writefile1d(file_id, path, decon->mlen * config.numz, decon->massgrid)) { return 0; }
    } else {
        strjoin(config.dataset, "/mz_grid", path);
        if (!delete_group(file_id, path)) { return 0; }
        strjoin(config.dataset, "/charge_data", path);
        if (!delete_group(file_id, path)) { return 0; }
        strjoin(config.dataset, "/mass_grid", path);
        if (!delete_group(file_id, path)) { return 0; }
    }

    if (write_mass) {
        strjoin(config.dataset, "/mass_data", path);
        if (!mh5writefile2d(file_id, path, decon->mlen, decon->massaxis, decon->massaxisval)) { return 0; }
    }
    return decon->plen == 0 || WritePeaks(config, decon);
}

int WriteGlobalOutputs(const Config config, const Decon decon, const float totaltime)
{
    if (config.filetype == 0) {
        char path[1024];
        snprintf(path, sizeof(path), "%s%s", config.outfile, output_suffix(config.outfile, "_error.txt"));
        FILE *file = fopen(path, "w");
        if (file == NULL) {
            UD_EPRINTF("Error opening output %s\n", path);
            return 0;
        }
        const int failed = fprintf(file,
            "error = %f\ntime = %f\niterations = %d\nuniscore = %f\nmzsig = %f\nzzsig = %f\nbeta = %f\npsig = %f\n",
            decon.error, totaltime, decon.iterations, decon.uniscore, config.mzsig, config.zsig,
            config.beta, config.psig) < 0;
        return finish_output_file(file, path, failed);
    }

    const hid_t file_id = config.file_id;
    const char *group = config.dataset;
    return write_attr_float(file_id, group, "error", decon.error) &&
        write_attr_int(file_id, group, "iterations", decon.iterations) &&
        write_attr_float(file_id, group, "time", totaltime) &&
        write_attr_int(file_id, group, "length_mz", config.lengthmz) &&
        write_attr_int(file_id, group, "length_mass", decon.mlen) &&
        write_attr_float(file_id, group, "uniscore", decon.uniscore) &&
        write_attr_float(file_id, group, "rsquared", decon.rsquared) &&
        write_attr_float(file_id, group, "mzsig", config.mzsig) &&
        write_attr_float(file_id, group, "zsig", config.zsig) &&
        write_attr_float(file_id, group, "psig", config.psig) &&
        write_attr_float(file_id, group, "beta", config.beta);
}

void ManualAssign(const float* dataMZ, char* barr, const int* nztab, Config config)
{
	int manlen = 0;
	int lengthmz = config.lengthmz;
	int numz = config.numz;
	if (config.filetype == 1)
	{
		manlen = mh5getfilelength(config.file_id, "/config/manuallist");
	}
	else
	{
		manlen = getfilelength(config.manualfile);
	}
	UD_PRINTF("Length of Manual List: %d \n", manlen);
	float* manualmz = (float*)malloc(sizeof(float) * manlen);
	float* manualwin = (float*)malloc(sizeof(float) * manlen);
	float* manualassign = (float*)malloc(sizeof(float) * manlen);
	if (manualmz == NULL || manualwin == NULL || manualassign == NULL) {
		UD_PRINTF("Error allocating memory for manual assignment arrays\n");
		UD_EXIT(1);
	}
	if (config.filetype == 1)
	{
		mh5readfile3d(config.file_id, "/config/manuallist", manlen, manualmz, manualwin, manualassign);
	}
	else
	{
		readfile3(config.manualfile, manlen, manualmz, manualwin, manualassign);
	}

	for (int i = 0; i < manlen; i++) {
		if (manualassign[i] < 0) { manualmz[i] = -manualmz[i] * 1000.0f; }
		UD_PRINTF("Manual Assignment: %f %f %f\n", manualmz[i], manualwin[i], manualassign[i]);
		//Cheating a bit...make the manualmz very negative if deassign, so that they aren't discovered by the assign loop
	}

	#pragma omp parallel for schedule(auto)
	for (int i = 0; i < lengthmz; i++)
	{
		for (int j = 0; j < numz; j++)
		{
			//Manual Assign: The nearest value wins in the case of overlap
			float testmz = dataMZ[i];
			int closest = nearunsorted(manualmz, testmz, manlen);
			if (fabsf(manualmz[closest] - testmz) < manualwin[closest] && (float)nztab[j] == manualassign[closest] && manualassign[closest] > 0)
			{
				barr[index2D(numz, i, j)] = 1;
			}
			else if (fabsf(manualmz[closest] - testmz) < manualwin[closest] && (float)nztab[j] != manualassign[closest] && manualassign[closest] > 0)
			{
				barr[index2D(numz, i, j)] = 0;
			}
			//Manual Deassign: Anything within the window is killed
			for (int k = 0; k < manlen; k++) {

				if (fabsf(manualmz[k] - testmz * (-1000.0f)) < manualwin[k] * 1000.0f && (float)nztab[j] == fabsf(manualassign[k]) && manualassign[k] < 0)
				{
					barr[index2D(numz, i, j)] = 0;
				}

			}
		}
	}
	free(manualmz);
	free(manualwin);
	free(manualassign);
	UD_PRINTF("Using Manual Assignments for Some Peaks\n");
}
