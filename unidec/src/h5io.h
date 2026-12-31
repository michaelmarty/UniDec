//
// Created by mm96978 on 7/8/2025.
//

#ifndef H5IO_H
#define H5IO_H

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <limits.h>
#ifndef UNIDEC_NO_HDF5
    #include "hdf5.h"
    #include "hdf5_hl.h"
#endif
#include "udstruct.h"

int check_group(const hid_t file_id, char *dataname);
int check_group_noexit(hid_t file_id, char* dataname, const int silent);
int delete_group(const hid_t file_id, const char* dataname);

int mh5getfilelength(const hid_t file_id, const char *dataname);
int mh5readfile2d_axis_bounds(hid_t file_id, const char *dataname, int *length, float *first, float *last);
void mh5readfile2dcolumn(hid_t file_id, const char *dataname, int length, float *outdata, int col);
void mh5readfile2d(hid_t file_id, const char *dataname, int length, float *dataMZ, float *dataInt);
void mh5readfile3d(hid_t file_id, const char *dataname, int length, float *dataMZ, float *dataInt, float *data3);
void mh5readfile1d(hid_t file_id, const char *dataname, int length, float *data);
int mh5readfile1d_optional(hid_t file_id, const char *dataname, int length, float *data);

int mh5writefile1d(const hid_t file_id, const char *dataname, const int length, const float *data1);
int mh5writefile2d(const hid_t file_id, const char *dataname, const int length, const float *data1, const float *data2);
int mh5writefile2d_grid(const hid_t file_id, const char *dataname, const int length1, const int length2, const float *data1);

int int_attr(hid_t file_id, const char *gname, char * attr_name, int value);
float float_attr(hid_t file_id, const char *gname, char * attr_name, float value);
int write_attr_int(hid_t file_id, const char *gname, const char *attr_name, int value);
int write_attr_float(hid_t file_id, const char *gname, const char *attr_name, float value);

UDSTRUCT_EXPORTS Config mh5LoadConfig(Config config, hid_t file_id);

int makegroup(const hid_t file_id, const char *dataset);
void strjoin(const char *s1, const char *s2, char *newstring);

UDSTRUCT_EXPORTS hid_t mh5openfile(const char *filename);
UDSTRUCT_EXPORTS int mh5closefile(hid_t file_id);
int mh5pathvalid(hid_t file_id, const char *path);

int set_needs_grids(const hid_t file_id);
int set_got_grids(const hid_t file_id);
int question_grids(const hid_t file_id);
int question_rawgrid(hid_t file_id);

#endif //H5IO_H
