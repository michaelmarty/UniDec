//
// Created by Michael Marty on 7/7/2025.
//

#include "udstruct.h"
#include <stddef.h>

static int path_is_absolute(const char *path) {
    return path[0] == '/' || path[0] == '\\' ||
           (strlen(path) > 2 && path[1] == ':' && (path[2] == '/' || path[2] == '\\'));
}

static void config_directory(const char *filename, char *directory, const size_t length) {
    const char *slash = strrchr(filename, '/');
    const char *backslash = strrchr(filename, '\\');
    const char *separator = slash;
    if (backslash != NULL && (separator == NULL || backslash > separator)) { separator = backslash; }
    if (separator == NULL) {
        snprintf(directory, length, ".");
        return;
    }
    const size_t count = (size_t)(separator - filename);
    snprintf(directory, length, "%.*s", (int)count, filename);
}

static void resolve_config_path(char *path, const size_t length, const char *directory, const int output) {
    if (path[0] == '\0' || path_is_absolute(path)) { return; }
    char resolved[500];
    const char separator = strchr(directory, '\\') != NULL ? '\\' : '/';
    if (output && strcmp(path, ".") == 0) {
        snprintf(resolved, sizeof(resolved), "%s%c", directory, separator);
    } else {
        snprintf(resolved, sizeof(resolved), "%s%c%s", directory, separator, path);
    }
    snprintf(path, length, "%s", resolved);
}


Input InitInputs() {
    Input inp;
    inp.dataMZ = NULL;
    inp.dataInt = NULL;
    inp.testmasses = NULL;
    inp.nztab = NULL;
    inp.mtab = NULL;
    inp.barr = NULL;
    inp.fwhmlist = NULL;
    return inp;
}

void FreeInputs(const Input inp) {
    free(inp.dataMZ);
    free(inp.dataInt);
    free(inp.nztab);
    free(inp.mtab);
    free(inp.testmasses);
    free(inp.barr);
    free(inp.fwhmlist);
}

Decon InitDecon() {
    Decon decon;
    decon.fitdat = NULL;
    decon.baseline = NULL;
    decon.noise = NULL;
    decon.massgrid = NULL;
    decon.massaxis = NULL;
    decon.massaxisval = NULL;
    decon.blur = NULL;
    decon.newblur = NULL;
    decon.peakx = NULL;
    decon.peaky = NULL;
    decon.dscores = NULL;
    decon.starttab = NULL;
    decon.endtab = NULL;
    decon.mzdist = NULL;
    decon.rmzdist = NULL;
    decon.error = 0;
    decon.rsquared = 0;
    decon.iterations = 0;
    decon.uniscore = 0;
    decon.conv = 0;
    decon.threshold = 0;
    decon.mlen = 0;
    decon.plen = 0;
    decon.scanindex = 0;
    decon.maxlength = 0;
    return decon;
}

void FreeDecon(const Decon decon) {
    free(decon.fitdat);
    free(decon.baseline);
    free(decon.noise);
    free(decon.massgrid);
    free(decon.massaxis);
    free(decon.massaxisval);
    free(decon.blur);
    free(decon.newblur);
    free(decon.peakx);
    free(decon.peaky);
    free(decon.dscores);
    free(decon.mzdist);
    free(decon.rmzdist);
    free(decon.starttab);
    free(decon.endtab);
}

IntraDecon InitIntraDecon() {
    IntraDecon intradecon;
    intradecon.mlength = 0;
    intradecon.zlength = 0;
    intradecon.numclose = 0;
    intradecon.ln = 0;
    intradecon.betafactor = 1.0f;
    intradecon.off = 0;
    intradecon.barr = NULL;
    intradecon.mind = NULL;
    intradecon.zind = NULL;
    intradecon.closemind = NULL;
    intradecon.closezind = NULL;
    intradecon.closeind = NULL;
    intradecon.mdist = NULL;
    intradecon.zdist = NULL;
    intradecon.oldblur = NULL;
    intradecon.closeval = NULL;
    intradecon.closearray = NULL;
    intradecon.dataInt2 = NULL;
    intradecon.rl_deltas = NULL;
    intradecon.rl_denom = NULL;
    intradecon.smoothing_scratch = NULL;
    intradecon.smoothing_sums = NULL;
    intradecon.log_blur = NULL;
    return intradecon;
}

void FreeIntraDecon(const IntraDecon intradecon) {
    free(intradecon.barr);
    free(intradecon.mind);
    free(intradecon.zind);
    free(intradecon.closemind);
    free(intradecon.closezind);
    free(intradecon.closeind);
    free(intradecon.mdist);
    free(intradecon.zdist);
    free(intradecon.oldblur);
    free(intradecon.closeval);
    free(intradecon.closearray);
    free(intradecon.dataInt2);
    free(intradecon.rl_deltas);
    free(intradecon.rl_denom);
    free(intradecon.smoothing_scratch);
    free(intradecon.smoothing_sums);
    free(intradecon.log_blur);
}


void SetDefaultConfig(Config *config) {
    strcpy(config->infile, "default_data.txt");
    strcpy(config->outfile, "default_output");
    strcpy(config->mfile, "default_mfile.txt");
    config->numit = 50;
    config->endz = 100;
    config->startz = 1;
    config->zsig = 1;
    config->psig = 1;
    config->beta = 0;
    config->mzsig = 1;
    config->msig = 0;
    config->molig = 0;
    config->massub = 5000000;
    config->masslb = 100;
    config->psfun = 0;
    config->zpsfun = 0;
    config->psmzthresh = 0;
    config->mtabsig = 0;
    config->mflag = 0;
    config->massbins = 100;
    config->limitflag = 0;
    config->psthresh = 6;
    config->speedyflag = 0;
    config->aggressiveflag = 0;
    config->adductmass = 1.007276467f;
    config->rawflag = 1;
    config->rescale_newblur = 1;
    config->nativezub = 100;
    config->nativezlb = -200;
    config->poolflag = 1;
    config->manualflag = 0;
    config->fwhmfile[0] = '\0';
    config->intthresh = 0;
    config->meta_fast = 0;
    config->fixedmassaxis = 0;
    config->isotopemode = 0;
    config->filetype = 0;
    config->imflag = 0;
    config->linflag = -1;
    //IM Parameters
    config->dtsig = 0.2f;
    config->UClineardecon = 1;
    config->UCtype = 0;
    config->csig = 1;
    config->ccsub = 20000;
    config->ccslb = -20000;
    config->ccsbins = 100;
    config->temp = 0;
    config->press = 2;
    config->volt = 50;
    config->tcal1 = 0.3293f;
    config->tcal2 = 6.3597f;
    config->tcal3 = 0;
    config->tcal4 = 0;
    config->twaveflag = -1;
    config->hmass = 4.002602f;
    config->tnaught = 0.97f;
    config->len = 0.18202f;
    config->edc = 1.57f;
    config->nativeccsub = 20000;
    config->nativeccslb = -20000;
    config->zout = 0;
    config->baselineflag = 1;
    config->noiseflag = 0;
    config->active_index = -2;
    config->minmz = -1;
    config->maxmz = -1;
    config->mzres = -1;
    config->mzbins = 0;
    config->bsub = 0;
    config->datareduction = 0;
    config->peakwin = 500;
    config->peakthresh = 0.1f;
    config->exchoice = 0;
    config->exchoicez = 1;
    config->exthresh = 10;
    config->exnorm = 0;
    config->exnormz = 0;
    config->peaknorm = 1;
    config->exwindow = 0;
    config->orbimode = 0;
    config->datanorm = 1;
    //Experimental
    config->filterwidth = 20;
    config->zerolog = -12;
    config->lengthmz = 0;
    config->mfilelen = 0;
    config->isolength = 0;
    // DoubleDec
    config->doubledec = 0; // Consider initializing kernel as well?
    config->file_id = 0;
    // Other
    config->silent = 0;
    config->cdmsflag = 0;
    config->variablepw = 0;
    config->minratio = 0.0f;
    config->normthresh = 1;
    config->suppression_topn = 0;
    config->suppression_topx = 0.0f;
    config->suppression_percent = 0.0f;
    config->suppression_startit = 3;
    config->suppression_harmonic = 0;
    config->suppression_satellite = 0;
    config->chromsig = 0.0f;
    config->netflag = 0;
    config->netfile[0] = '\0';
}

void PostImport(Config *config) {
    //Convert gaussian FWHM to sigma
    if (config->psfun == 0) { config->mzsig = config->mzsig / 2.35482f; }
    if (config->zpsfun == 0) { config->csig = config->csig / 2.35482f; }
    config->dtsig = config->dtsig / 2.35482f;
    config->chromsig = config->chromsig / 2.35482f;
    //Check whether to turn off or on the config->limitflag. Limit flag on means it will select only the mass values closest to the mass values from mfile.
    if (config->mflag == 1 && config->mtabsig == 0) { config->limitflag = 1; }

    config->numz = config->endz - config->startz + 1;

    // Only constant-spacing axes can use a kernel sampled at one bin size.
    if (config->linflag != -1) {
        config->speedyflag = config->linflag == 0 || config->linflag == 3 || config->linflag == 5;
    }
    if (config->variablepw != 0) { config->speedyflag = 0; }
    if (config->speedyflag == 1) { UD_PRINTF("Speedy mode: Assuming Linearized Data\n"); }
    //
    // if (config->filetype == 0) {
    //     //Print inputs for check
    //     printf("infile = %s\n", config->infile);
    //     //printf("outfile = %s\n", config->outfile);
    //     //printf("\n");
    // }

    //Check to see if the mass axis should be fixed
    if (config->massub < 0 || config->masslb < 0) {
        config->fixedmassaxis = 1;
        config->massub = fabsf(config->massub);
        config->masslb = fabsf(config->masslb);
    }

    if (config->twaveflag == -1 && config->imflag == 1) {
        UD_PRINTF("\n\nNeed to define twaveflag for CCS calculation\n\n");
    }

    //bug proofing so we don't get a 1/0 problem
    //if (config->msig == 0) { config->msig = 0.00001; }
    //if (config->zsig == 0) { config->zsig = 0.00001; }
    if (config->massbins == 0) { config->massbins = 1; }

    //Convert aggressiveflag to baselineflag
    if (config->aggressiveflag == 1 || config->aggressiveflag == 2) { config->baselineflag = 1; } else {
        config->baselineflag = 0;
    }
    // The net assigns baseline and noise to its own class.
    if (config->netflag == 1) { config->baselineflag = 0; }

    //Experimental correction. Not sure why this is necessary.
    if (config->psig < 0) { config->mzsig /= 3; }

    //Sets a threshold for m/z values to check. Things that are far away in m/z space don't need to be considered in the iterations.
    config->psmzthresh = config->psthresh * fabsf(config->mzsig);
}

Config LoadConfig(Config config, const char *filename) {
    // We assume argv[1] is a filename to open
    FILE *file;
    // Select the workflow's widths after reading its mode flags.
    float ccssig = config.csig, cd_width = config.csig;
    float cd_smoothing = config.zsig, legacy_width = config.csig, chrom_width = config.chromsig;
    int has_ccssig = 0, has_zsig = 0, has_cdzsig = 0;
    int has_endz = 0, legacy_numz = 0;
    int has_psfunz = 0, has_aggressiveflag = 0, has_tnaught = 0;
    int has_nativeccsub = 0, has_nativeccslb = 0;
    file = fopen(filename, "r");
    if (file == 0) {
        UD_PRINTF("Error Opening Configuration File: %s\n", filename);
        UD_EXIT(1);
    }

    //Read parameters from configuration file
    //Configuration file should be formatted: name value
    else {
        char x[501] = {0};
        char y[501] = {0};
        char * endptr;
        //printf("\nRead from file:");
        char line[1024];
        while (fgets(line, sizeof(line), file) != NULL) {
            if (sscanf(line, "%500s %500[^\n]", x, y) != 2 || x[0] == '#') { continue; }
            // Linux text streams retain the carriage return in CRLF config files.
            const size_t length = strlen(y);
            if (length > 0 && y[length - 1] == '\r') { y[length - 1] = '\0'; }
            //printf( "read in: %s %s \n", x,y );
            if (strcmp(x, "input") == 0) { strcpy(config.infile, y); } // printf(" input");
            else if (strcmp(x, "output") == 0) { strcpy(config.outfile, y); } //printf(" %s output\n", config.outfile); }
            else if (strcmp(x, "mfile") == 0) { strcpy(config.mfile, y); }
            else if (strcmp(x, "mfileflag") == 0) { config.mflag = strtol(y, &endptr, 10); }
            else if (strcmp(x, "fwhmfile") == 0) { strcpy(config.fwhmfile, y); }
            else if (strcmp(x, "numit") == 0) { config.numit = strtol(y, &endptr, 10); } // printf(" numit"); }
            else if (strcmp(x, "numz") == 0) { legacy_numz = strtol(y, &endptr, 10); }
            else if (strcmp(x, "startz") == 0) { config.startz = strtol(y, &endptr, 10); } // printf(" startz"); }
            else if (strcmp(x, "endz") == 0) { config.endz = strtol(y, &endptr, 10); has_endz = 1; } // printf(" endz"); }
            else if (strcmp(x, "zzsig") == 0) { config.zsig = strtof(y, &endptr); } // printf(" zzsig"); }
            else if (strcmp(x, "psig") == 0) { config.psig = strtof(y, &endptr); } // printf(" psig"); }
            else if (strcmp(x, "beta") == 0) { config.beta = strtof(y, &endptr); } // printf(" beta"); }
            else if (strcmp(x, "mzsig") == 0) { config.mzsig = strtof(y, &endptr); } // printf(" mzsig"); }
            else if (strcmp(x, "msig") == 0) { config.msig = strtof(y, &endptr); } // printf(" msig"); }
            else if (strcmp(x, "molig") == 0) { config.molig = strtof(y, &endptr); } // printf(" molig"); }
            else if (strcmp(x, "massub") == 0) { config.massub = strtof(y, &endptr); } // printf(" massub"); }
            else if (strcmp(x, "masslb") == 0) { config.masslb = strtof(y, &endptr); } // printf(" masslb"); }
            else if (strcmp(x, "psfun") == 0) { config.psfun = strtol(y, &endptr, 10); } // printf(" psfun"); }
            else if (strcmp(x, "psfunz") == 0 || (!has_psfunz && strcmp(x, "zpsfn") == 0)) {
                config.zpsfun = strtol(y, &endptr, 10);
                has_psfunz = strcmp(x, "psfunz") == 0;
            }
            else if (strcmp(x, "variablepw") == 0) { config.variablepw = strtol(y, &endptr, 10); }
            else if (strcmp(x, "minratio") == 0) { config.minratio = strtof(y, &endptr); }
            else if (strcmp(x, "mtabsig") == 0) { config.mtabsig = strtof(y, &endptr); } // printf(" mtabsig"); }
            else if (strcmp(x, "massbins") == 0) { config.massbins = strtof(y, &endptr); } // printf(" massbins"); }
            else if (strcmp(x, "psthresh") == 0) { config.psthresh = strtof(y, &endptr); } // printf(" psthresh"); }
            else if (strcmp(x, "aggressiveflag") == 0 || (!has_aggressiveflag && strcmp(x, "aggressive") == 0)) {
                config.aggressiveflag = strtol(y, &endptr, 10);
                has_aggressiveflag = strcmp(x, "aggressiveflag") == 0;
            }
            else if (strcmp(x, "adductmass") == 0) { config.adductmass = strtof(y, &endptr); } //  printf(" adductmass"); }
            else if (strcmp(x, "rawflag") == 0) { config.rawflag = strtol(y, &endptr, 10); } // printf(" rawflag"); }
            else if (strcmp(x, "rescale_newblur") == 0) { config.rescale_newblur = strtol(y, &endptr, 10); }
            else if (strcmp(x, "nativezub") == 0) { config.nativezub = strtof(y, &endptr); } // printf(" nativezub"); }
            else if (strcmp(x, "nativezlb") == 0) { config.nativezlb = strtof(y, &endptr); } // printf(" nativezlb"); }
            else if (strcmp(x, "poolflag") == 0) { config.poolflag = strtol(y, &endptr, 10); } // printf(" poolflag"); }
            else if (strcmp(x, "manualfile") == 0) { strcpy(config.manualfile, y); }
            else if (strcmp(x, "manualfileflag") == 0) { config.manualflag = strtol(y, &endptr, 10); }
            else if (strcmp(x, "intthresh") == 0) { config.intthresh = strtof(y, &endptr); } // printf(" intthresh"); }
            else if (strcmp(x, "isotopemode") == 0) { config.isotopemode = strtol(y, &endptr, 10); } // printf(" isotopemode"); }
            else if (strcmp(x, "orbimode") == 0) { config.orbimode = strtol(y, &endptr, 10); } // printf(" orbimode"); }
            else if (strcmp(x, "datanorm") == 0) { config.datanorm = strtol(y, &endptr, 10); } // printf(" datanorm"); }
            else if (strcmp(x, "imflag") == 0) { config.imflag = strtol(y, &endptr, 10); } // printf(" imflag"); }
            else if (strcmp(x, "cdmsflag") == 0) { config.cdmsflag = strtol(y, &endptr, 10); } // printf(" imflag"); }
            else if (strcmp(x, "linflag") == 0) { config.linflag = strtol(y, &endptr, 10); } // printf(" linflag"); }

            //IM Parameters
            else if (strcmp(x, "ccssig") == 0) { ccssig = strtof(y, &endptr); has_ccssig = 1; }
            else if (strcmp(x, "dtsig") == 0) { config.dtsig = strtof(y, &endptr); }
            else if (strcmp(x, "zsig") == 0) { cd_width = strtof(y, &endptr); has_zsig = 1; }
            else if (strcmp(x, "csig") == 0) { legacy_width = strtof(y, &endptr); }
            else if (strcmp(x, "cdzsig") == 0) { cd_smoothing = strtof(y, &endptr); has_cdzsig = 1; }
            else if (strcmp(x, "chromsig") == 0) { chrom_width = strtof(y, &endptr); }
            else if (strcmp(x, "ccsub") == 0) { config.ccsub = strtof(y, &endptr); } // printf(" ccsub"); }
            else if (strcmp(x, "ccslb") == 0) { config.ccslb = strtof(y, &endptr); } // printf(" ccslb"); }
            else if (strcmp(x, "ccsbins") == 0) { config.ccsbins = strtof(y, &endptr); } // printf(" ccsbins"); }
            else if (strcmp(x, "temp") == 0) { config.temp = strtof(y, &endptr); } // printf(" temp"); }
            else if (strcmp(x, "pressure") == 0) { config.press = strtof(y, &endptr); } // printf(" pressure"); }
            else if (strcmp(x, "volt") == 0) { config.volt = strtof(y, &endptr); } // printf(" volt"); }
            else if (strcmp(x, "gasmass") == 0) { config.hmass = strtof(y, &endptr); } // printf(" gasmass"); }
            else if (strcmp(x, "tnaught") == 0 || (!has_tnaught && strcmp(x, "to") == 0)) {
                config.tnaught = strtof(y, &endptr);
                has_tnaught = strcmp(x, "tnaught") == 0;
            }
            else if (strcmp(x, "tcal1") == 0) { config.tcal1 = strtof(y, &endptr); } // printf(" tcal1"); }
            else if (strcmp(x, "tcal2") == 0) { config.tcal2 = strtof(y, &endptr); } // printf(" tcal2"); }
            else if (strcmp(x, "tcal3") == 0) { config.tcal3 = strtof(y, &endptr); } // printf(" tcal3"); }
            else if (strcmp(x, "tcal4") == 0) { config.tcal4 = strtof(y, &endptr); } // printf(" tcal4"); }
            else if (strcmp(x, "edc") == 0) { config.edc = strtof(y, &endptr); } // printf(" edc"); }
            else if (strcmp(x, "zout") == 0) { config.zout = strtol(y, &endptr, 10); } // printf(" zout"); }
            else if (strcmp(x, "twaveflag") == 0) { config.twaveflag = strtol(y, &endptr, 10); } // printf(" twaveflag"); }
            else if (strcmp(x, "nativeccsub") == 0 || (!has_nativeccsub && strcmp(x, "ubnativeccs") == 0)) {
                config.nativeccsub = strtof(y, &endptr);
                has_nativeccsub = strcmp(x, "nativeccsub") == 0;
            }
            else if (strcmp(x, "nativeccslb") == 0 || (!has_nativeccslb && strcmp(x, "lbnativeccs") == 0)) {
                config.nativeccslb = strtof(y, &endptr);
                has_nativeccslb = strcmp(x, "nativeccslb") == 0;
            }
            else if (strcmp(x, "driftlength") == 0) { config.len = strtof(y, &endptr); } // printf(" driftlength"); }
            else if (strcmp(x, "baselineflag") == 0) { config.baselineflag = strtol(y, &endptr, 10); } // printf(" baselineflag"); }
            else if (strcmp(x, "noiseflag") == 0) { config.noiseflag = strtol(y, &endptr, 10); } // printf(" noiseflag"); }
            //Experimental
            else if (strcmp(x, "filterwidth") == 0) { config.filterwidth = strtol(y, &endptr, 10); } // printf(" filterwidth"); }
            else if (strcmp(x, "zerolog") == 0) { config.zerolog = strtof(y, &endptr); } // printf(" zerolog"); }
            //Peak Parameters
            else if (strcmp(x, "peakwindow") == 0) { config.peakwin = strtof(y, &endptr); } // printf(" peakwindow"); }
            else if (strcmp(x, "peakthresh") == 0) { config.peakthresh = strtof(y, &endptr); } // printf(" peakthresh"); }
            else if (strcmp(x, "normthresh") == 0) { config.normthresh = strtol(y, &endptr, 10); }
            else if (strcmp(x, "peaknorm") == 0) { config.peaknorm = strtol(y, &endptr, 10); } // printf(" peaknorm"); }
            // DoubleDec Parameters
            else if (strcmp(x, "doubledec") == 0) { config.doubledec = strtol(y, &endptr, 10); }
            else if (strcmp(x, "kernel") == 0) { strcpy(config.kernel, y); }
            else if (strcmp(x, "suppression_topn") == 0) {config.suppression_topn = strtol(y, &endptr, 10);}
            else if (strcmp(x, "suppression_topx") == 0) {config.suppression_topx = strtof(y, &endptr);}
            else if (strcmp(x, "suppression_percent") == 0) {config.suppression_percent = strtof(y, &endptr);}
            else if (strcmp(x, "suppression_startit") == 0) {config.suppression_startit = strtol(y, &endptr, 10);}
            else if (strcmp(x, "suppression_harmonic") == 0) { config.suppression_harmonic = strtol(y, &endptr, 10); }
            else if (strcmp(x, "suppression_satellite") == 0) { config.suppression_satellite = strtol(y, &endptr, 10); }
            else if (strcmp(x, "netflag") == 0) { config.netflag = strtol(y, &endptr, 10); }
            else if (strcmp(x, "netfile") == 0) { snprintf(config.netfile, sizeof(config.netfile), "%s", y); }
        }
        //printf("\n\n");
    }
    fclose(file);

    if (config.imflag == 1) {
        config.csig = has_ccssig ? ccssig : legacy_width;
    } else if (config.cdmsflag == 1 || config.cdmsflag == 2) {
        config.csig = has_zsig ? cd_width : legacy_width;
        if (has_cdzsig) { config.zsig = cd_smoothing; }
        // Only UCCD uses the chromatographic width from a text config.
        if (config.cdmsflag == 2) { config.chromsig = chrom_width; }
    }

    if (!has_endz && legacy_numz > 0) { config.endz = config.startz + legacy_numz - 1; }
    if (config.mfile[0] == '\0') { config.mflag = 0; }
    if (config.manualfile[0] == '\0') { config.manualflag = 0; }

    char directory[500];
    config_directory(filename, directory, sizeof(directory));
    resolve_config_path(config.infile, sizeof(config.infile), directory, 0);
    resolve_config_path(config.outfile, sizeof(config.outfile), directory, 1);
    if (config.mflag) { resolve_config_path(config.mfile, sizeof(config.mfile), directory, 0); }
    if (config.manualflag) { resolve_config_path(config.manualfile, sizeof(config.manualfile), directory, 0); }
    if (config.variablepw) { resolve_config_path(config.fwhmfile, sizeof(config.fwhmfile), directory, 0); }
    if (config.kernel[0] != '\0') { resolve_config_path(config.kernel, sizeof(config.kernel), directory, 0); }

    PostImport(&config);

    return config;
}


//Gives command line help options
void PrintHelp() {
    UD_PRINTF(
        "\nUniDec: Universal Deconvolution of Mass and Ion Mobility Spectra\n\nWritten by Michael Marty\n\twith contributions from Erik Marklund and Andrew Baldwin\n");
    UD_PRINTF("Copyright University of Oxford 2014-2016 and University of Arizona 2016-2025 and University of Texas at Austin 2025-Present\n");
    UD_PRINTF("\nUniDec runs off a configuration text or hdf5 file.\nExample usage: UniDec.exe conf.txt\n");
    UD_PRINTF("Text configuration file should be written for each line: keyword argument\n");
    UD_PRINTF(
        "HDF5 files should consult the Python API source code for a model of directory and metadata construction.\n");
    UD_PRINTF("File names should include the path if not in the current directory\n");
    UD_PRINTF("\nPossible configuration keywords include:\n");
    UD_PRINTF("\t\"input\" \tInput text file name in x y form (MS) or x y z (IM-MS)\n");
    UD_PRINTF("\t\"output\" \tHeader for output file names\n");
    UD_PRINTF("\t\"numit\" \tNumber of iterations\n");
    UD_PRINTF("\t\"startz\" \tMinimum charge value\n");
    UD_PRINTF("\t\"endz\"   \tMaximum charge value\n");
    UD_PRINTF("\t\"mzsig\" \tPeak Full-Width at Half Max\n");
    UD_PRINTF(
        "\t\"psfun\" \tPeak shape function\n\t\t\t\t0=Gaussian\n\t\t\t\t1=Lorentzian\n\t\t\t\t2=Split Gaussian\\Lorentzian\n");
    UD_PRINTF("\t\"zzsig\" \tCharge state smoothing width parameter\n");
    UD_PRINTF("\t\"psig\" \tPoint smoothing width parameter\n");
    UD_PRINTF("\t\"beta\" \tBoltzman/Softmax factor for charge state distributions.\n");
    UD_PRINTF("\t\"molig\" \tMass to be included in smooth\n");
    UD_PRINTF("\t\"msig\"   \tWidth of mass smoothing\n");
    UD_PRINTF("\t\"mfile\" \tText file list of limiting masses\n");
    UD_PRINTF("\t\"mtabsig\" \tWindow on mass limitations from mfile in Da\n");
    UD_PRINTF("\t\"massub\" \tUpper bound on mass\n");
    UD_PRINTF("\t\"masslb\" \tLower bound on mass\n");
    UD_PRINTF("\t\"massbins\" \tSize of output mass bin in Da\n");
    UD_PRINTF("\t\"adductmass\" \tMass of electrospray adduct in Da, usually 1\n");
    UD_PRINTF("\t\"rawflag\" \tTurns on convolution before transformation\n");
    UD_PRINTF("\t\t\t\t0=Deconvolved outputs\n");
    UD_PRINTF("\t\t\t\t1=Outputs reconvolved with peak shape\n");
    UD_PRINTF("\t\"nativezub\" \tLimits to native charge + this upper bound.\n");
    UD_PRINTF("\t\"nativezlb\" \tLimits to native charge - this lower bound.\n");
    UD_PRINTF("\t\"manualfile\" \tManual assignments file: M/Zvalue window charge\n");
    UD_PRINTF("\t\"intthresh\" \tLimits to m/z values with intensities > threshold \n");
    // printf(
    //     "\t\"isotopemode\" \t0=off 1=monoisotopic 2=average: Uses isotope distributions in deconvolution (MS Only)\n");
    UD_PRINTF("\t\"orbimode\" \t0=off 1=on: Uses charge scaling by 1/z to scale intensities based on charge (MS Only)\n");
    UD_PRINTF("\t\"poolflag\" \tSpecifies how to transform from m/z to mass axis\n");
    UD_PRINTF("\t\t\t\t0=Integration\n");
    UD_PRINTF("\t\t\t\t1=Interpolation\n");
    UD_PRINTF("\t\t\t\t2=Smart blend of interpolation and integration\n");
    UD_PRINTF("\nEnjoy! Please report bugs to Michael Marty (mtmarty@utexas.edu) build date " __DATE__ "\n");
    //printf("\nsize of: %d",sizeof(char));

    /*
    float a = 119.528155;
    float b = 0.32967;
    float c = -0.000115585597;
    float d = 2.4120647e-8;
    float mass = 760;
    float z = 1;

    float edc = 0;
    float dt = 778;
    float ccs = 310;
    float hmass = 28;

    a = 153.38;
    b = 0.58873;
    c = -3.4613e-4;
    d = 1.2183e-7;


    mass = 50000;
    z = 15;
    dt = 350;
    ccs = 4755;

    UD_PRINTF("Mass: %f Charge: %f GasM: %f\n", mass, z, hmass);
    UD_PRINTF("a=%f b=%f c=%f d=%e\n", a, b, c, d);


    float test2 = calcCCSSLIMpoly2(mass, z, dt, a, b, c, hmass, edc);
    UD_PRINTF("Test 2nd Order DT: %f => CCS: %f\n", dt, test2);
    test2 = calcDtSLIMpoly2(mass, z, ccs, a, b, c, hmass, edc);
    UD_PRINTF("Test 2nd Order CCS: %f => DT: %f\n", ccs, test2);

    float test=calcCCSSLIMpoly3(mass, z, dt, a, b, c, d, hmass, edc);
    UD_PRINTF("Test 3rd Order DT: %f => CCS: %f\n", dt, test);
    test = calcDtSLIMpoly3(mass, z, ccs, a, b, c, d, hmass, edc);
    UD_PRINTF("Test 3rd Order CCS: %f => Dt: %f\n", ccs, test);*/
}

// Unused. Commented out in case it is needed again.
// void PrintConfig(Config config) {
//     UD_PRINTF("infile: %s\n", config.infile);
//     UD_PRINTF("outfile: %s\n", config.outfile);
//     UD_PRINTF("mfile: %s\n", config.mfile);
//     UD_PRINTF("numit: %d\n", config.numit);
//     UD_PRINTF("startz: %d\n", config.startz);
//     UD_PRINTF("endz: %d\n", config.endz);
//     UD_PRINTF("zsig: %f\n", config.zsig);
//     UD_PRINTF("psig: %f\n", config.psig);
//     UD_PRINTF("beta: %f\n", config.beta);
//     UD_PRINTF("mzsig: %f\n", config.mzsig);
//     UD_PRINTF("msig: %f\n", config.msig);
//     UD_PRINTF("molig: %f\n", config.molig);
//     UD_PRINTF("massub: %f\n", config.massub);
//     UD_PRINTF("masslb: %f\n", config.masslb);
//     UD_PRINTF("psfun: %d\n", config.psfun);
//     UD_PRINTF("zpsfun: %d\n", config.zpsfun);
//     UD_PRINTF("mtabsig: %f\n", config.mtabsig);
//     UD_PRINTF("massbins: %f\n", config.massbins);
//     UD_PRINTF("psthresh: %f\n", config.psthresh);
//     UD_PRINTF("speedyflag: %d\n", config.speedyflag);
//     UD_PRINTF("aggressiveflag: %d\n", config.aggressiveflag);
//     UD_PRINTF("netflag: %d netfile:%s\n", config.netflag, config.netfile);
//     UD_PRINTF("adductmass: %f\n", config.adductmass);
//     UD_PRINTF("rawflag: %d\n", config.rawflag);
//     UD_PRINTF("nativezub: %f\n", config.nativezub);
//     UD_PRINTF("nativezlb: %f\n", config.nativezlb);
//     UD_PRINTF("poolflag: %d\n", config.poolflag);
//     UD_PRINTF("manualflag: %d manualfile:%s \n", config.manualflag, config.manualfile);
//     UD_PRINTF("intthresh:%f \n", config.intthresh);
//     //IM Parameters
//     if (config.imflag == 1) {
//         UD_PRINTF("\nIM-MS Parameters:\n");
//         UD_PRINTF("\tcsig:%f \n\tdtsig:%f \n\tccsub:%f \n\tccslb:%f \n\tccsbins:%f \n",
//                config.csig, config.dtsig, config.ccsub, config.ccslb, config.ccsbins);
//
//         UD_PRINTF("\ttemp:%f \n\tpress:%f \n\tvolt:%f \n\ttnaught:%f \n",
//                config.temp, config.press, config.volt, config.tnaught);
//
//         UD_PRINTF("\ttcal1:%f \n\ttcal2:%f \n\ttcal3:%f \n\ttcal4:%f \n",
//                config.tcal1, config.tcal2, config.tcal3, config.tcal4);
//
//         UD_PRINTF("\thmass:%f \n\tedc:%f \n", config.hmass, config.edc);
//
//         UD_PRINTF("\ttwaveflag:%d \n\tubnativeccs:%f \n\tlbnativeccs:%f \n",
//                config.twaveflag, config.nativeccsub, config.nativeccslb);
//     }
//
//     UD_PRINTF("isotopemode: %d\n", config.isotopemode);
//     UD_PRINTF("orbimode: %d\n", config.orbimode);
//     UD_PRINTF("imflag: %d\n", config.imflag);
//     UD_PRINTF("cdmsflag: %d\n", config.cdmsflag);
//     UD_PRINTF("linflag: %d\n", config.linflag);
//     UD_PRINTF("fixedmassaxis: %d\n", config.fixedmassaxis);
//     UD_PRINTF("filetype: %d\n", config.filetype);
//     //Experimental
//     UD_PRINTF("\nExperimental Parameters:\n");
//     UD_PRINTF("\tfilterwidth: %d \n\tzerolog: %.1e \n\tlengthmz: %d \n\tmfilelen: %d \n\tisolength: %d \n",
//            config.filterwidth, config.zerolog, config.lengthmz, config.mfilelen, config.isolength);
//     UD_PRINTF("\tdoubledec:%d \n", config.doubledec);
//     UD_PRINTF("\tkernel:%s \n", config.kernel);
//     UD_PRINTF("\tsilent:%d \n", config.silent);
//     UD_PRINTF("\tbaselineflag: %d \n", config.baselineflag);
//     UD_PRINTF("\tnoiseflag: %d \n", config.noiseflag);
//     UD_PRINTF("\tmetamode: %d \n", config.active_index);
//     UD_PRINTF("\tminmz: %f \n", config.minmz);
//     UD_PRINTF("\tmaxmz: %f \n", config.maxmz);
//     UD_PRINTF("\tmzres: %f \n", config.mzres);
//     UD_PRINTF("\tmzbins: %f \n", config.mzbins);
//     UD_PRINTF("\tbsub: %f \n", config.bsub);
//     UD_PRINTF("\tdatareduction: %f \n", config.datareduction);
//     UD_PRINTF("\tpeakwin: %f \n", config.peakwin);
//     UD_PRINTF("\tpeakthresh: %.2f \n", config.peakthresh);
//     UD_PRINTF("\texchoice: %d \n", config.exchoice);
//     UD_PRINTF("\texchoicez: %d \n", config.exchoicez);
//     UD_PRINTF("\texthresh: %f \n", config.exthresh);
//     UD_PRINTF("\texnorm: %d \n", config.exnorm);
//     UD_PRINTF("\texnormz: %d \n", config.exnormz);
//     UD_PRINTF("\tnormthresh: %d \n", config.normthresh);
//     UD_PRINTF("\texwindow: %f \n", config.exwindow);
//     UD_PRINTF("\tdatanorm: %d \n", config.datanorm);
//     UD_PRINTF("\tsilent: %d \n", config.silent);
//     UD_PRINTF("\n");
// }

Spectrum InitSpectrum() {
    Spectrum spec;

    // Allocate Config on heap
    spec.config = (Config *)malloc(sizeof(Config));
    if (spec.config == NULL) {
        UD_EPRINTF("Error: Failed to allocate memory for Config\n");
        UD_EXIT(1);
    }
    SetDefaultConfig(spec.config);

    // Allocate Input on heap
    spec.inp = (Input *)malloc(sizeof(Input));
    if (spec.inp == NULL) {
        UD_EPRINTF("Error: Failed to allocate memory for Input\n");
        free(spec.config);
        UD_EXIT(1);
    }
    *spec.inp = InitInputs();

    // Allocate Decon on heap
    spec.decon = (Decon *)malloc(sizeof(Decon));
    if (spec.decon == NULL) {
        UD_EPRINTF("Error: Failed to allocate memory for Decon\n");
        free(spec.config);
        free(spec.inp);
        UD_EXIT(1);
    }
    *spec.decon = InitDecon();

    // Allocate IntraDecon on heap
    spec.intra = (IntraDecon *)malloc(sizeof(IntraDecon));
    if (spec.intra == NULL) {
        UD_EPRINTF("Error: Failed to allocate memory for IntraDecon\n");
        free(spec.config);
        free(spec.inp);
        free(spec.decon);
        UD_EXIT(1);
    }
    *spec.intra = InitIntraDecon();

    return spec;
}

void FreeSpectrum(const Spectrum spec) {
    if (spec.inp != NULL) {
        FreeInputs(*spec.inp);
        free(spec.inp);
    }
    if (spec.decon != NULL) {
        FreeDecon(*spec.decon);
        free(spec.decon);
    }
    if (spec.intra != NULL) {
        FreeIntraDecon(*spec.intra);
        free(spec.intra);
    }
    if (spec.config != NULL) {
        free(spec.config);
    }
}

// Size of Config, so bindings can check their copy of its layout.
int ConfigSize(void) { return (int)sizeof(Config); }

const char *ConfigFieldLayout(const int index, int *offset)
{
    static const struct {
        const char *name;
        int offset;
    } fields[] = {
#define CONFIG_OFFSET(type, name) {#name, offsetof(Config, name)},
#define CONFIG_ARRAY_OFFSET(type, name, size) CONFIG_OFFSET(type, name)
        UNIDEC_CONFIG_FIELDS(CONFIG_OFFSET, CONFIG_ARRAY_OFFSET)
#undef CONFIG_OFFSET
#undef CONFIG_ARRAY_OFFSET
    };
    if (index < 0 || (size_t) index >= sizeof(fields) / sizeof(fields[0])) { return NULL; }
    *offset = fields[index].offset;
    return fields[index].name;
}
