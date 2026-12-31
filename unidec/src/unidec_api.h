//
// unidec_api.h
//
// Entry points for calling the UniDec 1D deconvolution core from other
// programs (the Python ctypes wrapper, or bindings for other languages
// such as R). This header declares nothing new; it gathers the headers
// that declare these functions and documents how to use them.
//
// Typical call sequence
// ---------------------
//
//   Config config;
//   SetDefaultConfig(&config);          // 1. defaults for every field
//   config.startz = 1;                  // 2. set options as needed
//   config.endz = 50;
//   config.lengthmz = n;                //    number of m/z points (required)
//   PostImport(&config);                // 3. derive dependent fields
//
//   Input inp = InitInputs();           // 4. all pointers NULL
//   inp.dataMZ = mz;                    //    float arrays of length n,
//   inp.dataInt = intensity;            //    m/z sorted, increasing
//   SetupZtab(config, &inp);            // 5. allocates inp.nztab
//
//   Decon decon = InitDecon();
//   run_unidec_core(config, inp, &decon, 0);   // 6. deconvolve
//
//   // ... read decon.massaxis / decon.massaxisval (length decon.mlen),
//   //     decon.peakx / decon.peaky / decon.dscores (length decon.plen),
//   //     decon.uniscore, decon.rsquared, decon.error, decon.iterations
//
//   FreeDecon(decon);                   // 7. release the results
//   free(inp.nztab);                    //    and the charge table
//
// Notes
// -----
//
// - SetDefaultConfig(Config *config)
//     Fills every field with its default value. Call it first; Config has
//     no other initialiser.
//
// - PostImport(Config *config)
//     Converts and derives fields from the user-facing options, for
//     example numz from startz/endz and Gaussian FWHM to sigma. It is not
//     idempotent: call it exactly once per Config, after the options are
//     set and before SetupZtab().
//
// - SetupZtab(Config config, Input *inp)
//     Allocates inp->nztab (numz charge states) with calloc() and checks
//     that no charge is zero and that no two m/z values are identical.
//     The caller frees inp->nztab.
//
// - run_unidec_core(Config config, Input inp, Decon *decon, int verbose)
//     Runs the deconvolution, peak detection and scoring. Config and
//     Input are passed by value; the caller keeps ownership of
//     inp.dataMZ, inp.dataInt and inp.nztab. Working arrays the core
//     allocates for itself (mass table, mask) are freed before it
//     returns. All Decon arrays are allocated by the core and must be
//     released with FreeDecon(). Returns 0 on success. verbose = 1
//     prints progress messages.
//
// - LoadConfig(Config config, const char *filename)
//     Reads options from a UniDec text configuration file (as written by
//     the Python package) into a copy of config and returns it. Call
//     PostImport() afterwards.
//
// - Errors
//     Invalid input or a failed allocation stops through UD_EXIT() (see
//     udcompat.h) rather than returning an error code. In normal builds
//     that ends the process with exit() and a non-zero code; built with
//     UNIDEC_R it raises an R error instead. Either way, memory already
//     allocated is not released.
//
// - Building without HDF5
//     With UNIDEC_NO_HDF5 defined, the entry points above work without
//     the HDF5 library. Reading or writing HDF5 files then stops with
//     error code 15.
//
// - Building without FFTW
//     With UNIDEC_NO_FFTW defined, everything except DoubleDec works.
//     Switching DoubleDec on then stops with error code 16.
//

#ifndef UNIDEC_API_H
#define UNIDEC_API_H

#include "udstruct.h"   // Config, Input, Decon, SetDefaultConfig, PostImport,
                        // LoadConfig, InitInputs, InitDecon, FreeDecon
#include "udio.h"       // SetupZtab
#include "udmain.h"     // run_unidec_core

#endif //UNIDEC_API_H
