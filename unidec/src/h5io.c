//
// Created by mm96978 on 7/8/2025.
//
/*
* UD_H5_IO.h
*
*  Created on : 19 December 2016
* Author : Michael.Marty
*/

//
//
// Copyright 2016 University of Arizona
//
//

#include "h5io.h"
#include <stdint.h>

#ifndef UNIDEC_NO_HDF5

static hid_t native_float_type(void)
{
	// Resolve the type in the loaded HDF5 runtime. The HDF5 2.x macro
	// imports initialization globals absent from h5py's HDF5 1.x DLL.
	return H5LTtext_to_dtype("H5T_NATIVE_FLOAT", H5LT_DDL);
}

int check_group(const hid_t file_id, char *dataname)
{
	const int status = H5Lexists(file_id, dataname, H5P_DEFAULT);
	if (status == 0) { UD_PRINTF("Dataset %s does not exist. Error.\n", dataname); UD_EXIT(12); }
	return status;
}

int check_group_noexit(const hid_t file_id, char* dataname, const int silent)
{
	const int status = H5Lexists(file_id, dataname, H5P_DEFAULT);
	if (status == 0 && silent==0) { UD_PRINTF("Dataset %s does not exist.\n", dataname);}
	return status;
}

int delete_group(const hid_t file_id, const char *dataname)
{
	const htri_t exists = H5LTpath_valid(file_id, dataname, 1);
	if (exists == 0 || (exists > 0 && H5Ldelete(file_id, dataname, H5P_DEFAULT) >= 0)) { return 1; }
	UD_EPRINTF("Cannot remove HDF5 output %s\n", dataname);
	return 0;
}

static int dataset_shape(const hid_t dataspace_id, hsize_t dims[2])
{
	if (dataspace_id < 0) { return 0; }
	const int rank = H5Sget_simple_extent_ndims(dataspace_id);
	if (rank < 1 || rank > 2 ||
		H5Sget_simple_extent_dims(dataspace_id, dims, NULL) != rank ||
		dims[0] > INT_MAX) {
		return 0;
	}
	return rank;
}

int mh5getfilelength(const hid_t file_id, const char *dataname)
{
	const hid_t dataset_id = H5Dopen2(file_id, dataname, H5P_DEFAULT);
	const hid_t dataspace_id = dataset_id >= 0 ? H5Dget_space(dataset_id) : -1;
	hsize_t dims[2];
	const int rank = dataset_shape(dataspace_id, dims);
	if (dataspace_id >= 0) { H5Sclose(dataspace_id); }
	if (dataset_id >= 0) { H5Dclose(dataset_id); }
	if (rank == 0) {
		UD_EPRINTF("Invalid HDF5 dataset %s: expected a vector or table with at most %d rows.\n",
			dataname, INT_MAX);
		UD_EXIT(12);
		return 0;
	}
	return (int)dims[0];
}

int mh5readfile2d_axis_bounds(const hid_t file_id, const char *dataname, int *length, float *first, float *last)
{
	hid_t dataset_id = H5Dopen2(file_id, dataname, H5P_DEFAULT);
	if (dataset_id < 0) { return 0; }
	hid_t dataspace_id = H5Dget_space(dataset_id);
	if (dataspace_id < 0) {
		H5Dclose(dataset_id);
		return 0;
	}

	hsize_t dims[2];
	if (dataset_shape(dataspace_id, dims) != 2 || dims[0] == 0 || dims[1] != 2) {
		H5Sclose(dataspace_id);
		H5Dclose(dataset_id);
		return 0;
	}

	const hsize_t count[2] = {1, 1};
	hid_t memory_space_id = H5Screate_simple(2, count, NULL);
	hid_t file_type_id = H5Dget_type(dataset_id);
	hid_t memory_type_id = file_type_id >= 0 ? H5Tget_native_type(file_type_id, H5T_DIR_DEFAULT) : -1;
	const size_t value_size = memory_type_id >= 0 ? H5Tget_size(memory_type_id) : 0;
	unsigned char first_value[sizeof(double)] = {0};
	unsigned char last_value[sizeof(double)] = {0};
	int success = memory_space_id >= 0 && memory_type_id >= 0 &&
		H5Tget_class(memory_type_id) == H5T_FLOAT &&
		(value_size == sizeof(float) || value_size == sizeof(double));
	if (success) {
		hsize_t offset[2] = {0, 0};
		success = H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset, NULL, count, NULL) >= 0 &&
			H5Dread(dataset_id, memory_type_id, memory_space_id, dataspace_id, H5P_DEFAULT, first_value) >= 0;
		offset[0] = dims[0] - 1;
		if (success) {
			success = H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset, NULL, count, NULL) >= 0 &&
				H5Dread(dataset_id, memory_type_id, memory_space_id, dataspace_id, H5P_DEFAULT, last_value) >= 0;
		}
	}
	if (success && value_size == sizeof(float)) {
		memcpy(first, first_value, sizeof(float));
		memcpy(last, last_value, sizeof(float));
	}
	else if (success) {
		double first_double = 0;
		double last_double = 0;
		memcpy(&first_double, first_value, sizeof(double));
		memcpy(&last_double, last_value, sizeof(double));
		*first = (float)first_double;
		*last = (float)last_double;
	}
	if (memory_type_id >= 0) { H5Tclose(memory_type_id); }
	if (file_type_id >= 0) { H5Tclose(file_type_id); }
	if (memory_space_id >= 0) { H5Sclose(memory_space_id); }

	H5Sclose(dataspace_id);
	H5Dclose(dataset_id);
	if (success) { *length = (int)dims[0]; }
	return success;
}

void mh5readfile2dcolumn(const hid_t file_id, const char *dataname, const int length,
	float *outdata, const int col)
{
	const hid_t dataset_id = H5Dopen2(file_id, dataname, H5P_DEFAULT);
	const hid_t dataspace_id = dataset_id >= 0 ? H5Dget_space(dataset_id) : -1;
	hsize_t dims[2];
	const int rank = dataset_shape(dataspace_id, dims);
	int success = rank != 0 && length >= 0 && dims[0] == (hsize_t)length &&
		col >= 0 && (rank == 1 ? col == 0 : (hsize_t)col < dims[1]);
	if (success && length > 0) {
		const hid_t memory_type = native_float_type();
		if (rank == 1) {
			success = memory_type >= 0 && outdata != NULL &&
				H5Dread(dataset_id, memory_type, H5S_ALL, dataspace_id, H5P_DEFAULT, outdata) >= 0;
		}
		else {
			const hsize_t offset[2] = {0, (hsize_t)col};
			const hsize_t count[2] = {(hsize_t)length, 1};
			const hid_t memory_space_id = H5Screate_simple(1, count, NULL);
			success = memory_type >= 0 && outdata != NULL && memory_space_id >= 0 &&
				H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset, NULL, count, NULL) >= 0 &&
				H5Dread(dataset_id, memory_type, memory_space_id, dataspace_id, H5P_DEFAULT, outdata) >= 0;
			if (memory_space_id >= 0) { H5Sclose(memory_space_id); }
		}
		if (memory_type >= 0) { H5Tclose(memory_type); }
	}
	if (dataspace_id >= 0) { H5Sclose(dataspace_id); }
	if (dataset_id >= 0) { H5Dclose(dataset_id); }
	if (!success) {
		UD_EPRINTF("Cannot read HDF5 dataset %s: expected column %d with %d numeric rows.\n",
			dataname, col, length);
		UD_EXIT(12);
	}
}

static int read_float_columns(const hid_t file_id, const char *dataname, const int length,
	const int column_count, float *const columns[], const int required)
{
	const hid_t dataset_id = H5Dopen2(file_id, dataname, H5P_DEFAULT);
	const hid_t dataspace_id = dataset_id >= 0 ? H5Dget_space(dataset_id) : -1;
	hsize_t dims[2];
	const int rank = dataset_shape(dataspace_id, dims);
	const int expected_rank = column_count == 1 ? 1 : 2;
	int success = rank == expected_rank && length >= 0 && dims[0] == (hsize_t)length &&
		(rank == 1 || dims[1] == (hsize_t)column_count) &&
		(size_t)length <= SIZE_MAX / sizeof(float) / (size_t)column_count;
	float *packed = NULL;
	if (success && length > 0) {
		for (int col = 0; col < column_count; col++) {
			success = success && columns[col] != NULL;
		}
		if (success && column_count > 1) {
			packed = malloc((size_t)length * column_count * sizeof(float));
			success = packed != NULL;
		}
		float *target = column_count == 1 ? columns[0] : packed;
		const hid_t memory_type = success ? native_float_type() : -1;
		success = memory_type >= 0 &&
			H5Dread(dataset_id, memory_type, H5S_ALL, dataspace_id, H5P_DEFAULT, target) >= 0;
		if (memory_type >= 0) { H5Tclose(memory_type); }
		if (success && packed != NULL) {
			for (int row = 0; row < length; row++) {
				for (int col = 0; col < column_count; col++) {
					columns[col][row] = packed[(size_t)row * column_count + col];
				}
			}
		}
	}
	free(packed);
	if (dataspace_id >= 0) { H5Sclose(dataspace_id); }
	if (dataset_id >= 0) { H5Dclose(dataset_id); }
	if (!success && required) {
		UD_EPRINTF("Cannot read HDF5 dataset %s: expected %d rows in a rank-%d numeric dataset with %d column(s).\n",
			dataname, length, expected_rank, column_count);
		UD_EXIT(12);
	}
	return success;
}

void mh5readfile2d(const hid_t file_id, const char *dataname, const int length,
	float *dataMZ, float *dataInt)
{
	float *const columns[] = {dataMZ, dataInt};
	read_float_columns(file_id, dataname, length, 2, columns, 1);
}

void mh5readfile3d(const hid_t file_id, const char *dataname, const int length,
	float *dataMZ, float *dataInt, float *data3)
{
	float *const columns[] = {dataMZ, dataInt, data3};
	read_float_columns(file_id, dataname, length, 3, columns, 1);
}

void mh5readfile1d(const hid_t file_id, const char *dataname, const int length, float *data)
{
	float *const columns[] = {data};
	read_float_columns(file_id, dataname, length, 1, columns, 1);
}

int mh5readfile1d_optional(const hid_t file_id, const char *dataname, const int length, float *data)
{
	float *const columns[] = {data};
	int success;
	H5E_BEGIN_TRY {
		success = read_float_columns(file_id, dataname, length, 1, columns, 0);
	} H5E_END_TRY;
	return success;
}

// Return 0 for a different layout and -1 for a failed write or inspection.
static int overwrite_float_dataset(const hid_t file_id, const char *dataname, const int rank,
	const hsize_t *dims, const float *data)
{
	const hid_t dataset = H5Dopen2(file_id, dataname, H5P_DEFAULT);
	if (dataset < 0) { return -1; }
	const hid_t space = H5Dget_space(dataset);
	const hid_t type = H5Dget_type(dataset);
	int result = -1;
	if (space >= 0 && type >= 0) {
		hsize_t existing[2];
		const int existing_rank = H5Sget_simple_extent_ndims(space);
		const H5T_class_t type_class = H5Tget_class(type);
		if (existing_rank >= 0 && type_class != H5T_NO_CLASS) {
			result = 0;
			if (existing_rank == rank && type_class == H5T_FLOAT && H5Tget_size(type) == sizeof(float)) {
				if (H5Sget_simple_extent_dims(space, existing, NULL) != rank) {
					result = -1;
				} else if (existing[0] == dims[0] && (rank == 1 || existing[1] == dims[1])) {
					const hid_t memory_type = H5Tget_native_type(type, H5T_DIR_DEFAULT);
					const int success = H5Sget_simple_extent_npoints(space) == 0 ||
						(memory_type >= 0 &&
						 H5Dwrite(dataset, memory_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) >= 0);
					if (memory_type >= 0) { H5Tclose(memory_type); }
					result = success ? 1 : -1;
				}
			}
		}
	}
	if (type >= 0) { H5Tclose(type); }
	if (space >= 0) { H5Sclose(space); }
	if (H5Dclose(dataset) < 0) { result = -1; }
	return result;
}

static int replace_float_dataset(const hid_t file_id, const char *path, const int rank,
	const hsize_t *dims, const float *data)
{
	const hid_t previous = H5Dopen2(file_id, path, H5P_DEFAULT);
	const hid_t space = H5Screate_simple(rank, dims, NULL);
	const hid_t memory_type = native_float_type();
	const hid_t replacement = space >= 0 && memory_type >= 0 ? H5Dcreate_anon(file_id, memory_type, space,
		H5P_DEFAULT, H5P_DEFAULT) : -1;
	int success = previous >= 0 && replacement >= 0 &&
		(H5Sget_simple_extent_npoints(space) == 0 ||
		 H5Dwrite(replacement, memory_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) >= 0);
	if (success) {
		// Populate the replacement before unlinking the previous dataset.
		success = H5Ldelete(file_id, path, H5P_DEFAULT) >= 0;
		if (success && H5Olink(replacement, file_id, path, H5P_DEFAULT, H5P_DEFAULT) < 0) {
			success = 0;
			if (H5Olink(previous, file_id, path, H5P_DEFAULT, H5P_DEFAULT) < 0) {
				UD_EPRINTF("Cannot restore the previous HDF5 dataset %s\n", path);
			}
		}
	}
	if (replacement >= 0 && H5Dclose(replacement) < 0) { success = 0; }
	if (memory_type >= 0) { H5Tclose(memory_type); }
	if (space >= 0) { H5Sclose(space); }
	if (previous >= 0 && H5Dclose(previous) < 0) { success = 0; }
	return success;
}

static int write_float_dataset(const hid_t file_id, const char *path, const int rank,
	const hsize_t *dims, const float *data)
{
	const htri_t exists = H5Lexists(file_id, path, H5P_DEFAULT);
	if (exists == 0 && H5LTmake_dataset_float(file_id, path, rank, dims, data) >= 0) { return 1; }
	if (exists > 0) {
		const int overwritten = overwrite_float_dataset(file_id, path, rank, dims, data);
		if (overwritten > 0 || (overwritten == 0 && replace_float_dataset(file_id, path, rank, dims, data))) {
			return 1;
		}
	}
	UD_EPRINTF("Cannot write HDF5 dataset %s\n", path);
	return 0;
}

int mh5writefile1d(const hid_t file_id, const char *path, const int length, const float *data)
{
	if (length < 0 || (length > 0 && data == NULL)) {
		UD_EPRINTF("Invalid HDF5 output data for %s\n", path);
		return 0;
	}
	const hsize_t dims[1] = {(hsize_t)length};
	return write_float_dataset(file_id, path, 1, dims, data);
}

int mh5writefile2d(const hid_t file_id, const char *path, const int length, const float *data1, const float *data2)
{
	if (length < 0 || (size_t)length > SIZE_MAX / sizeof(float) / 2 ||
		(length > 0 && (data1 == NULL || data2 == NULL))) {
		UD_EPRINTF("Invalid HDF5 output data for %s\n", path);
		return 0;
	}
	if (length == 0) { return mh5writefile2d_grid(file_id, path, 0, 2, NULL); }
	float *data = malloc((size_t)length * 2 * sizeof(float));
	if (data == NULL) {
		UD_EPRINTF("Unable to allocate HDF5 output data for %s\n", path);
		return 0;
	}
	for (int i = 0; i < length; i++) {
		data[(size_t)i * 2] = data1[i];
		data[(size_t)i * 2 + 1] = data2[i];
	}
	const int success = mh5writefile2d_grid(file_id, path, length, 2, data);
	free(data);
	return success;
}

int mh5writefile2d_grid(const hid_t file_id, const char *path, const int length1, const int length2, const float *data)
{
	if (length1 < 0 || length2 < 0 || (length1 > 0 && length2 > 0 && data == NULL)) {
		UD_EPRINTF("Invalid HDF5 output data for %s\n", path);
		return 0;
	}
	const hsize_t dims[2] = {(hsize_t)length1, (hsize_t)length2};
	return write_float_dataset(file_id, path, 2, dims, data);
}

int int_attr(const hid_t file_id, const char *gname, char * attr_name, int value)
{
	const hid_t dset_id = H5Gopen1(file_id, gname);
	const herr_t x = H5LTfind_attribute(dset_id, attr_name);
	int attr[1] = { 0 };
	if (x == 1){
		const herr_t y = H5LTget_attribute_int(file_id, gname, attr_name, attr);
		if (y < 0) { UD_PRINTF("Error with: %s\n", attr_name); }
		else{ value = attr[0]; }
	}
	H5Gclose(dset_id);
	return value;
}

float float_attr(const hid_t file_id, const char *gname, char * attr_name, float value)
{
	const hid_t dset_id = H5Gopen1(file_id, gname);
	const herr_t x = H5LTfind_attribute(dset_id, attr_name);
	float attr[1] = { 0 };
	if (x == 1){
		const herr_t y = H5LTget_attribute_float(file_id, gname, attr_name, attr);
		if (y < 0) { UD_PRINTF("Error with: %s\n", attr_name); }
		else { value = attr[0]; }
	}
	H5Gclose(dset_id);
	return value;
}

int write_attr_int(const hid_t file_id, const char *group, const char *name, const int value)
{
	if (H5LTset_attribute_int(file_id, group, name, &value, 1) >= 0) { return 1; }
	UD_EPRINTF("Cannot write HDF5 attribute %s on %s\n", name, group);
	return 0;
}

int write_attr_float(const hid_t file_id, const char *group, const char *name, const float value)
{
	if (H5LTset_attribute_float(file_id, group, name, &value, 1) >= 0) { return 1; }
	UD_EPRINTF("Cannot write HDF5 attribute %s on %s\n", name, group);
	return 0;
}

// Reads a string attribute (variable or fixed length, as h5py or HDF5 tools write it) into value, if present.
static void string_attr(const hid_t file_id, const char *gname, const char *attr_name, char *value, const size_t size)
{
	if (H5Aexists_by_name(file_id, gname, attr_name, H5P_DEFAULT) <= 0) { return; }
	const hid_t attr = H5Aopen_by_name(file_id, gname, attr_name, H5P_DEFAULT, H5P_DEFAULT);
	if (attr < 0) { return; }
	const hid_t type = H5Aget_type(attr);
	if (type >= 0 && H5Tget_class(type) == H5T_STRING) {
		if (H5Tis_variable_str(type) > 0) {
			char *text = NULL;
			if (H5Aread(attr, type, &text) >= 0 && text != NULL) {
				snprintf(value, size, "%s", text);
				H5free_memory(text);
			}
		}
		else {
			const size_t length = H5Tget_size(type);
			const hid_t mem = H5Tcopy(type);
			char *text = calloc(length + 1, 1);
			if (text != NULL && mem >= 0 && H5Tset_size(mem, length + 1) >= 0 &&
				H5Tset_strpad(mem, H5T_STR_NULLTERM) >= 0 && H5Aread(attr, mem, text) >= 0) {
				snprintf(value, size, "%s", text);
			}
			free(text);
			if (mem >= 0) { H5Tclose(mem); }
		}
	}
	else { UD_PRINTF("Error with: %s\n", attr_name); }
	if (type >= 0) { H5Tclose(type); }
	H5Aclose(attr);
}

Config mh5LoadConfig(Config config, hid_t file_id)
{

	config.numit=int_attr(file_id, "/config", "numit", config.numit);
	config.endz=int_attr(file_id, "/config", "endz", config.endz);
	config.startz=int_attr(file_id, "/config", "startz", config.startz);
	config.psfun=int_attr(file_id, "/config", "psfun", config.psfun);
	config.zpsfun = int_attr(file_id, "/config", "psfunz", int_attr(file_id, "/config", "zpsfn", config.zpsfun));
	config.variablepw = int_attr(file_id, "/config", "variablepw", config.variablepw);
	config.minratio = float_attr(file_id, "/config", "minratio", config.minratio);
	config.linflag=int_attr(file_id, "/config", "linflag", config.linflag);
	config.aggressiveflag=int_attr(file_id, "/config", "aggressiveflag",
		int_attr(file_id, "/config", "aggressive", config.aggressiveflag));
	config.rawflag=int_attr(file_id, "/config", "rawflag", config.rawflag);
	config.poolflag=int_attr(file_id, "/config", "poolflag", config.poolflag);
	config.isotopemode=int_attr(file_id, "/config", "isotopemode", config.isotopemode);
	config.orbimode = int_attr(file_id, "/config", "orbimode", config.orbimode);
	config.manualflag=int_attr(file_id, "/config", "manualfileflag", config.manualflag);
	config.mflag = int_attr(file_id, "/config", "mfileflag", config.mflag);

	config.zsig=float_attr(file_id, "/config", "zzsig", config.zsig);
	config.psig = float_attr(file_id, "/config", "psig", config.psig);
	config.beta = float_attr(file_id, "/config", "beta", config.beta);
	config.suppression_topn = int_attr(file_id, "/config", "suppression_topn", config.suppression_topn);
	config.suppression_topx = float_attr(file_id, "/config", "suppression_topx", config.suppression_topx);
	config.suppression_percent = float_attr(file_id, "/config", "suppression_percent", config.suppression_percent);
	config.suppression_startit = int_attr(file_id, "/config", "suppression_startit", config.suppression_startit);
	config.suppression_harmonic = int_attr(file_id, "/config", "suppression_harmonic", config.suppression_harmonic);
	config.suppression_satellite = int_attr(file_id, "/config", "suppression_satellite", config.suppression_satellite);
	config.netflag = int_attr(file_id, "/config", "netflag", config.netflag);
	string_attr(file_id, "/config", "netfile", config.netfile, sizeof(config.netfile));
	config.mzsig=float_attr(file_id, "/config", "mzsig", config.mzsig);
	config.msig=float_attr(file_id, "/config", "msig", config.msig);
	config.molig=float_attr(file_id, "/config", "molig", config.molig);
	config.massub=float_attr(file_id, "/config", "massub", config.massub);
	config.masslb=float_attr(file_id, "/config", "masslb", config.masslb);
	config.mtabsig=float_attr(file_id, "/config", "mtabsig", config.mtabsig);
	config.psthresh=float_attr(file_id, "/config", "psthresh", config.psthresh);
	config.massbins=float_attr(file_id, "/config", "massbins", config.massbins);
	config.adductmass=float_attr(file_id, "/config", "adductmass", config.adductmass);
	config.nativezub=float_attr(file_id, "/config", "nativezub", config.nativezub);
	config.nativezlb=float_attr(file_id, "/config", "nativezlb", config.nativezlb);
	config.intthresh=float_attr(file_id, "/config", "intthresh", config.intthresh);
	//IM Parameters
	config.dtsig = float_attr(file_id, "/config", "dtsig", config.dtsig);
	const int im_project = int_attr(file_id, "/config", "imflag", 0);
	const int cd_project = int_attr(file_id, "/config", "cdmsflag", 0);
	if (im_project == 1) {
		config.csig = float_attr(file_id, "/config", "ccssig",
			float_attr(file_id, "/config", "csig", config.csig));
	} else if (cd_project == 1 || cd_project == 2) {
		config.csig = float_attr(file_id, "/config", "zsig",
			float_attr(file_id, "/config", "csig", config.csig));
		config.zsig = float_attr(file_id, "/config", "cdzsig", config.zsig);
	}
	config.UClineardecon = int_attr(file_id, "/config", "UClineardecon", 1);
	config.UCtype = int_attr(file_id, "/config", "UCtype", 0);
	config.ccsub = float_attr(file_id, "/config", "ccsub", config.ccsub);
	config.ccslb = float_attr(file_id, "/config", "ccslb", config.ccslb);
	config.ccsbins = float_attr(file_id, "/config", "ccsbins", config.ccsbins);
	config.temp = float_attr(file_id, "/config", "temp", config.temp);
	config.press = float_attr(file_id, "/config", "pressure", config.press);
	config.volt = float_attr(file_id, "/config", "volt", config.volt);
	config.hmass = float_attr(file_id, "/config", "gasmass", config.hmass);
	config.tnaught = float_attr(file_id, "/config", "tnaught", config.tnaught);
	config.tcal1 = float_attr(file_id, "/config", "tcal1", config.tcal1);
	config.tcal2 = float_attr(file_id, "/config", "tcal2", config.tcal2);
	config.tcal3 = float_attr(file_id, "/config", "tcal3", config.tcal3);
	config.tcal4 = float_attr(file_id, "/config", "tcal4", config.tcal4);
	config.edc = float_attr(file_id, "/config", "edc", config.edc);
	config.nativeccsub = float_attr(file_id, "/config", "nativeccsub",
		float_attr(file_id, "/config", "ubnativeccs", config.nativeccsub));
	config.nativeccslb = float_attr(file_id, "/config", "nativeccslb",
		float_attr(file_id, "/config", "lbnativeccs", config.nativeccslb));
	config.len = float_attr(file_id, "/config", "driftlength", config.len);

	config.zout = int_attr(file_id, "/config", "zout", config.zout);
	config.twaveflag = int_attr(file_id, "/config", "twaveflag", config.twaveflag);
	config.baselineflag = int_attr(file_id, "/config", "baselineflag", config.baselineflag);
	config.noiseflag = int_attr(file_id, "/config", "noiseflag", config.noiseflag);

	if (H5Lexists(file_id, "/ms_dataset", H5P_DEFAULT) > 0) {
		// Only conventional collections run chromatographic deconvolution.
		if (!im_project && !cd_project) {
			config.chromsig = float_attr(file_id, "/config", "chromsig", config.chromsig);
			if (config.chromsig > 0 && isfinite(config.chromsig)) {
				config.doubledec = int_attr(file_id, "/config", "doubledec", config.doubledec);
			}
		}
		config.linflag = 2;
		const int legacy_fast = config.rawflag == 2 || config.rawflag == 3;
		if (legacy_fast) { config.rawflag -= 2; }
		config.meta_fast = int_attr(file_id, "/config", "meta_fast", legacy_fast) == 1;
	} else {
		config.imflag = im_project;
		config.cdmsflag = cd_project;
	}
	const int rescale_default = config.chromsig > 0 && isfinite(config.chromsig) ?
		0 : config.rescale_newblur;
	config.rescale_newblur = int_attr(file_id, "/config", "rescale_newblur", rescale_default);
	config.minmz = float_attr(file_id, "/config", "minmz", config.minmz);
	config.maxmz = float_attr(file_id, "/config", "maxmz", config.maxmz);
	config.mzbins = float_attr(file_id, "/config", "mzbins", config.mzbins);
	config.bsub = float_attr(file_id, "/config", "subbuff", config.bsub);
	config.datareduction = float_attr(file_id, "/config", "reductionpercent", config.datareduction);

	config.peakwin = float_attr(file_id, "/config", "peakwindow", config.peakwin);
	config.peakthresh = float_attr(file_id, "/config", "peakthresh", config.peakthresh);

	config.exwindow = float_attr(file_id, "/config", "exwindow", config.exwindow);
	config.exchoice = int_attr(file_id, "/config", "exchoice", config.exchoice);
	config.exchoicez = int_attr(file_id, "/config", "exchoicez", config.exchoicez);
	config.exthresh = float_attr(file_id, "/config", "exthresh", config.exthresh);
	config.exnorm = int_attr(file_id, "/config", "exnorm", config.exnorm);
	config.exnormz = int_attr(file_id, "/config", "exnormz", config.exnormz);
	config.peaknorm = int_attr(file_id, "/config", "peaknorm", config.peaknorm);
	config.datanorm = int_attr(file_id, "/config", "datanorm", config.datanorm);
	config.normthresh = int_attr(file_id, "/config", "normthresh", config.normthresh);

	//Experimental
	config.filterwidth = int_attr(file_id, "/config", "filterwidth", config.filterwidth);
	config.zerolog = float_attr(file_id, "/config", "zerolog", config.zerolog);

	PostImport(&config);

	return config;

}

#endif // UNIDEC_NO_HDF5

void strjoin(const char *s1, const char *s2, char *newstring)
{
	strcpy(newstring,  s1);
	strcat(newstring,  s2);
}

#ifndef UNIDEC_NO_HDF5

int makegroup(const hid_t file_id, const char *path)
{
	const htri_t exists = H5Lexists(file_id, path, H5P_DEFAULT);
	const hid_t group = exists == 0 ? H5Gcreate2(file_id, path, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) :
		exists > 0 ? H5Gopen2(file_id, path, H5P_DEFAULT) : -1;
	if (group >= 0 && H5Gclose(group) >= 0) { return 1; }
	UD_EPRINTF("Cannot open or create HDF5 output group %s\n", path);
	return 0;
}

int set_needs_grids(const hid_t file_id)
{
	return write_attr_int(file_id, "/config", "gridsflag", 0);
}

int set_got_grids(const hid_t file_id)
{
	if (H5Fflush(file_id, H5F_SCOPE_LOCAL) < 0) {
		UD_EPRINTF("Cannot flush HDF5 grids before marking them ready\n");
		return 0;
	}
	if (!write_attr_int(file_id, "/config", "gridsflag", 1)) { return 0; }
	if (H5Fflush(file_id, H5F_SCOPE_LOCAL) >= 0) { return 1; }
	UD_EPRINTF("Cannot flush the HDF5 grid readiness flag\n");
	set_needs_grids(file_id);
	return 0;
}

int question_grids(const hid_t file_id)
{
	//int status = check_group(file_id, "/ms_dataset/mass_axis");
	const int status = H5Lexists(file_id, "/ms_dataset/mass_axis", H5P_DEFAULT);
	if (status <= 0) { return 0; }
	return int_attr(file_id, "/config", "gridsflag", 0);
}

int question_rawgrid(const hid_t file_id)
{
	//int status = check_group(file_id, "/ms_dataset/mass_axis");
	const int status = H5Lexists(file_id, "/ms_dataset/raw_axis", H5P_DEFAULT);
	if (status <= 0) { return 0; }
	return int_attr(file_id, "/config", "gridsflag", 0);
}

hid_t mh5openfile(const char *filename)
{
	return H5Fopen(filename, H5F_ACC_RDWR, H5P_DEFAULT);
}

int mh5closefile(const hid_t file_id)
{
	if (H5Fclose(file_id) >= 0) { return 1; }
	UD_EPRINTF("Cannot close HDF5 output file\n");
	return 0;
}

int mh5pathvalid(const hid_t file_id, const char *path)
{
	return (int)H5LTpath_valid(file_id, path, 1);
}

#else // UNIDEC_NO_HDF5

// Built without HDF5 (UNIDEC_NO_HDF5). The 1D core reads its input from
// memory or text files, so none of these functions are reached in normal
// use. If one is, stop with a clear message instead of failing silently.
static void no_hdf5(const char *function)
{
	UD_EPRINTF("UniDec was built without HDF5 support; %s() is unavailable.\n", function);
	UD_EXIT(15);
}

int check_group(const hid_t file_id, char *dataname) { no_hdf5("check_group"); return 0; }
int check_group_noexit(const hid_t file_id, char *dataname, const int silent) { no_hdf5("check_group_noexit"); return 0; }
int delete_group(const hid_t file_id, const char *dataname) { no_hdf5("delete_group"); return 0; }
int mh5getfilelength(const hid_t file_id, const char *dataname) { no_hdf5("mh5getfilelength"); return 0; }
int mh5readfile2d_axis_bounds(const hid_t file_id, const char *dataname, int *length, float *first, float *last) { no_hdf5("mh5readfile2d_axis_bounds"); return 0; }
void mh5readfile2dcolumn(const hid_t file_id, const char *dataname, const int length, float *outdata, const int col) { no_hdf5("mh5readfile2dcolumn"); }
void mh5readfile2d(const hid_t file_id, const char *dataname, const int length, float *dataMZ, float *dataInt) { no_hdf5("mh5readfile2d"); }
void mh5readfile3d(const hid_t file_id, const char *dataname, const int length, float *dataMZ, float *dataInt, float *data3) { no_hdf5("mh5readfile3d"); }
void mh5readfile1d(const hid_t file_id, const char *dataname, const int length, float *data) { no_hdf5("mh5readfile1d"); }
int mh5readfile1d_optional(const hid_t file_id, const char *dataname, const int length, float *data) { return 0; }
int mh5writefile1d(const hid_t file_id, const char *dataname, const int length, const float *data1) { no_hdf5("mh5writefile1d"); return 0; }
int mh5writefile2d(const hid_t file_id, const char *dataname, const int length, const float *data1, const float *data2) { no_hdf5("mh5writefile2d"); return 0; }
int mh5writefile2d_grid(const hid_t file_id, const char *dataname, const int length1, const int length2, const float *data1) { no_hdf5("mh5writefile2d_grid"); return 0; }
int int_attr(const hid_t file_id, const char *gname, char *attr_name, int value) { no_hdf5("int_attr"); return value; }
float float_attr(const hid_t file_id, const char *gname, char *attr_name, float value) { no_hdf5("float_attr"); return value; }
int write_attr_int(const hid_t file_id, const char *gname, const char *attr_name, const int value) { no_hdf5("write_attr_int"); return 0; }
int write_attr_float(const hid_t file_id, const char *gname, const char *attr_name, const float value) { no_hdf5("write_attr_float"); return 0; }
Config mh5LoadConfig(Config config, hid_t file_id) { no_hdf5("mh5LoadConfig"); return config; }
int makegroup(const hid_t file_id, const char *dataset) { no_hdf5("makegroup"); return 0; }
int set_needs_grids(const hid_t file_id) { no_hdf5("set_needs_grids"); return 0; }
int set_got_grids(const hid_t file_id) { no_hdf5("set_got_grids"); return 0; }
int question_grids(const hid_t file_id) { no_hdf5("question_grids"); return 0; }
int question_rawgrid(const hid_t file_id) { no_hdf5("question_rawgrid"); return 0; }
hid_t mh5openfile(const char *filename) { no_hdf5("mh5openfile"); return -1; }
int mh5closefile(const hid_t file_id) { no_hdf5("mh5closefile"); return 0; }
int mh5pathvalid(const hid_t file_id, const char *path) { no_hdf5("mh5pathvalid"); return 0; }

#endif // UNIDEC_NO_HDF5
