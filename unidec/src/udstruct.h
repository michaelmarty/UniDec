//
// Created by mm96978 on 7/7/2025.
//

#ifndef UDSTRUCT_H
#define UDSTRUCT_H


#ifdef __cplusplus
    #define EXTERN extern "C"
#else
    #define EXTERN
#endif

// 🔥 Define UDSTRUCT_EXPORTS ONLY inside isodeclib.h
#ifdef UNIDEC_BUILD_DLL
    #if defined(_WIN32) || defined(_WIN64)
        #define UDSTRUCT_EXPORTS EXTERN __declspec(dllexport)
        // #pragma message "Message: 1 "
    #else
        #define UDSTRUCT_EXPORTS EXTERN __attribute__((__visibility__("default")))
// #pragma message "Message: 2 "
    #endif
#else
    #if defined(_WIN32) || defined(_WIN64)
        #define UDSTRUCT_EXPORTS EXTERN // __declspec(dllimport)
// #pragma message "Message: 3 "
    #else
        #define UDSTRUCT_EXPORTS EXTERN
// #pragma message "Message: 4 "
    #endif
#endif

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#if defined(_WIN32) || defined(_WIN64)
    #include <io.h>
#endif

#ifndef UNIDEC_NO_HDF5
    #include "hdf5.h"
#else
    // Without HDF5, Config.file_id is never used. Keep it the same size
    // as HDF5's own hid_t (int64_t since HDF5 1.10) so the struct layout
    // seen by the Python ctypes wrapper does not change.
    #include <stdint.h>
    typedef int64_t hid_t;
#endif
#include "udcompat.h"

typedef struct Input Input;

struct Input {
    float *dataMZ;
    float *dataInt;
    float *testmasses;
    int *nztab;
    float *mtab;
    char *barr;
    float *fwhmlist;
};

typedef struct Decon Decon;

struct Decon {
    float *fitdat;
    float *baseline;
    float *noise;
    float *massgrid;
    float *massaxis;
    float *massaxisval;
    float *blur;
    float *newblur;
    float *peakx;
    float *peaky;
    float *dscores;
    int *starttab;
    int *endtab;
    float *mzdist;
    float *rmzdist;
    float error;
    float rsquared;
    int iterations;
    float uniscore;
    float conv;
    float threshold;
    int mlen;
    int plen;
    int scanindex;
    int maxlength;
};

typedef struct IntraDecon IntraDecon;

struct IntraDecon {
    int mlength;
    int zlength;
    int numclose;
    int ln;
    float betafactor;
    int off;
    char *barr;
    int * mind;
    int * zind;
    int * closemind;
    int * closezind;
    int * closeind;
    float * mdist;
    float * zdist;
    float * oldblur;
    float * closeval;
    float * closearray;
    float * dataInt2;
    float * rl_deltas;
    float * rl_denom;
    float * smoothing_scratch;
    double * smoothing_sums;
    float * log_blur;
};


typedef struct Config Config;

#define UNIDEC_CONFIG_FIELDS(FIELD, ARRAY) \
    ARRAY(char, infile, 500) \
    ARRAY(char, outfile, 500) \
    FIELD(int, numit) \
    FIELD(int, numz) \
    FIELD(int, endz) \
    FIELD(int, startz) \
    FIELD(float, zsig) \
    FIELD(float, psig) \
    FIELD(float, beta) \
    FIELD(float, mzsig) \
    FIELD(float, msig) \
    FIELD(float, molig) \
    FIELD(float, massub) \
    FIELD(float, masslb) \
    FIELD(int, psfun) \
    FIELD(int, zpsfun) \
    FIELD(float, psmzthresh) \
    FIELD(float, mtabsig) \
    ARRAY(char, mfile, 500) \
    ARRAY(char, manualfile, 500) \
    ARRAY(char, fwhmfile, 500) \
    FIELD(int, mflag) \
    FIELD(float, massbins) \
    FIELD(int, limitflag) \
    FIELD(float, psthresh) \
    FIELD(int, speedyflag) \
    FIELD(int, linflag) \
    FIELD(int, aggressiveflag) \
    FIELD(float, adductmass) \
    FIELD(int, rawflag) \
    FIELD(int, rescale_newblur) \
    FIELD(float, nativezub) \
    FIELD(float, nativezlb) \
    FIELD(int, poolflag) \
    FIELD(int, manualflag) \
    FIELD(float, intthresh) \
    FIELD(int, meta_fast) /* Reuse the reserved slot to preserve the shared-library Config layout. */ \
    FIELD(int, fixedmassaxis) \
    FIELD(int, isotopemode) \
    FIELD(int, filetype) \
    FIELD(int, imflag) \
    /* IM Parameters */ \
    FIELD(float, dtsig) \
    FIELD(int, UClineardecon) \
    FIELD(int, UCtype) \
    FIELD(float, csig) \
    FIELD(float, ccsub) \
    FIELD(float, ccslb) \
    FIELD(float, ccsbins) \
    FIELD(float, temp) \
    FIELD(float, press) \
    FIELD(float, volt) \
    FIELD(float, tcal1) \
    FIELD(float, tcal2) \
    FIELD(float, tcal3) \
    FIELD(float, tcal4) \
    FIELD(int, twaveflag) \
    FIELD(float, hmass) \
    FIELD(float, tnaught) \
    FIELD(float, len) \
    FIELD(float, edc) \
    FIELD(float, nativeccsub) \
    FIELD(float, nativeccslb) \
    FIELD(int, baselineflag) \
    FIELD(int, noiseflag) \
    FIELD(int, zout) \
    FIELD(int, active_index) \
    FIELD(float, minmz) \
    FIELD(float, maxmz) \
    FIELD(float, mzres) \
    FIELD(float, mzbins) \
    FIELD(float, bsub) \
    FIELD(float, datareduction) \
    FIELD(float, peakwin) \
    FIELD(float, peakthresh) \
    FIELD(float, exwindow) \
    FIELD(int, exchoice) \
    FIELD(int, exchoicez) \
    FIELD(float, exthresh) \
    FIELD(int, exnorm) \
    FIELD(int, exnormz) \
    FIELD(int, peaknorm) \
    FIELD(int, orbimode) \
    FIELD(int, datanorm) \
    /* Experimental Parameters */ \
    FIELD(int, filterwidth) \
    FIELD(float, zerolog) \
    FIELD(int, lengthmz) \
    FIELD(int, mfilelen) \
    FIELD(int, isolength) \
    /* DoubleDec Parameters */ \
    FIELD(int, doubledec) \
    ARRAY(char, kernel, 500) \
    FIELD(hid_t, file_id) \
    ARRAY(char, dataset, 1024) \
    /* Other */ \
    FIELD(int, silent) \
    FIELD(int, cdmsflag) \
    FIELD(int, variablepw) \
    FIELD(float, minratio) \
    FIELD(int, normthresh) \
    FIELD(int, suppression_topn) \
    FIELD(float, suppression_topx) \
    FIELD(int, suppression_harmonic) \
    FIELD(int, suppression_satellite) \
    FIELD(float, suppression_percent) \
    FIELD(int, suppression_startit) \
    FIELD(float, chromsig) \
    /* UniDecNet (unidecnet.c): 1 replaces the iterative fit with the trained net */ \
    FIELD(int, netflag) \
    ARRAY(char, netfile, 500)

struct Config {
#define CONFIG_FIELD(type, name) type name;
#define CONFIG_ARRAY(type, name, size) type name[size];
    UNIDEC_CONFIG_FIELDS(CONFIG_FIELD, CONFIG_ARRAY)
#undef CONFIG_FIELD
#undef CONFIG_ARRAY
};

typedef struct Spectrum Spectrum;

struct Spectrum {
    Config *config;
    Input *inp;
    Decon *decon;
    IntraDecon *intra;
};

UDSTRUCT_EXPORTS Input InitInputs();
UDSTRUCT_EXPORTS void FreeInputs(Input inp);
UDSTRUCT_EXPORTS Decon InitDecon();
UDSTRUCT_EXPORTS void FreeDecon(Decon decon);
UDSTRUCT_EXPORTS IntraDecon InitIntraDecon();
UDSTRUCT_EXPORTS void FreeIntraDecon(IntraDecon intradecon);
UDSTRUCT_EXPORTS void SetDefaultConfig(Config *config);
UDSTRUCT_EXPORTS void PostImport(Config *config);
UDSTRUCT_EXPORTS Config LoadConfig(Config config, const char *filename);
UDSTRUCT_EXPORTS void PrintHelp();
UDSTRUCT_EXPORTS Spectrum InitSpectrum();
UDSTRUCT_EXPORTS void FreeSpectrum(Spectrum spec);
UDSTRUCT_EXPORTS int ConfigSize(void);
UDSTRUCT_EXPORTS const char *ConfigFieldLayout(int index, int *offset);

#endif //UDSTRUCT_H
