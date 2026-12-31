//
// udcompat.h
//
// Output and error macros for the UniDec C core.
//
// By default they map to the C standard library, so the command-line
// program and the shared library behave exactly as before. When the core
// is compiled inside an R package (define UNIDEC_R), they map to R's API:
// R packages must not write to stdout/stderr or call exit(), because that
// would bypass the R console or terminate the user's R session.
//
//   UD_PRINTF(...)   formatted output     printf()          / Rprintf()
//   UD_EPRINTF(...)  formatted errors     fprintf(stderr)   / REprintf()
//   UD_EXIT(code)    stop with an error   exit(code)        / Rf_error()
//
// Under UNIDEC_R, UD_EXIT() raises an R error instead of ending the
// process. Rf_error() does not return, so memory allocated before the call
// is not freed. UD_EXIT() must not be reached from inside an OpenMP
// parallel region in that mode.
//

#ifndef UDCOMPAT_H
#define UDCOMPAT_H

#include <stdio.h>
#include <stdlib.h>

// The single-spectrum CLI wrote blank outputs for an all-zero input.
#define UNIDEC_EXIT_NO_SIGNAL 51
#define UNIDEC_EXIT_NO_SMOOTHING 52

#ifdef UNIDEC_R
    #include <R_ext/Print.h>
    #include <R_ext/Error.h>
    #define UD_PRINTF Rprintf
    #define UD_EPRINTF REprintf
    #define UD_EXIT(code) Rf_error("UniDec stopped with error code %d", (int)(code))
#else
    #define UD_PRINTF printf
    #define UD_EPRINTF(...) fprintf(stderr, __VA_ARGS__)
    #define UD_EXIT(code) exit(code)
#endif

#endif //UDCOMPAT_H
