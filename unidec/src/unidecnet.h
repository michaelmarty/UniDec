//
// unidecnet.h
//
// Interface for netflag 1, which replaces UniDec's iterative fit with an m/z x charge matrix in the units
// of the input data; the normal SmartTransform, peak picking and scores follow.
//
// The implementation is optional (CMake UNIDEC_NET_DIR). Without it, unidecnet_stub.c stops with UDNET_ERROR.
//

#ifndef UNIDECNET_H
#define UNIDECNET_H

#include "udstruct.h"

// Exit code for a missing, unreadable or unsupported weights file, or input the net cannot use.
#define UDNET_ERROR 60

// Fills decon->blur and decon->newblur (lengthmz x numz, index2D) with the net's matrix.
// barr marks the allowed cells (UniDec's input mask: nonzero intensity, mass limits, manual assignments). Stops with UD_EXIT(UDNET_ERROR) on error.
void NetDeconvolution(const Config *config, const Input *inp, Decon *decon, const char *barr, int silent);

// Fit from the net's matrix: fitdat is its sum over charges. Returns the squared error; sets *rsquared.
float NetFitError(const Config *config, Decon *decon, const float *dataInt, float *rsquared);

// Path of the default weights file (unidecnet.udnet beside this module). Returns 0 on success.
UDSTRUCT_EXPORTS int UDNetDefaultPath(char *path, size_t size);

#endif //UNIDECNET_H
