//
// unidecnet_stub.c
//
// Built when CMake's UNIDEC_NET_DIR is empty. The net is not included, so netflag 1 stops with UDNET_ERROR.
//

#include <stdio.h>

#include "unidecnet.h"
#include "udcompat.h"

void NetDeconvolution(const Config *config, const Input *inp, Decon *decon, const char *barr, const int silent)
{
	(void)config; (void)inp; (void)decon; (void)barr; (void)silent;
	UD_EPRINTF("netflag 1 is not available in this build.\n");
	UD_EXIT(UDNET_ERROR);
}

float NetFitError(const Config *config, Decon *decon, const float *dataInt, float *rsquared)
{
	(void)config; (void)decon; (void)dataInt;
	*rsquared = 0;
	return 0;
}

int UDNetDefaultPath(char *path, const size_t size)
{
	if (size > 0) { path[0] = '\0'; }
	return 1;
}
