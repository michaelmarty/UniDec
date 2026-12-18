// Universal Deconvolution of Mass Spectra
//
// Written by Michael Marty with Erik Marklund and Andrew Baldwin
//
// Copyright University of Oxford 2015
// Copyright University of Arizona 2016
//

#include "UniDec.h"



Config ImportConfig(int argc, char * argv[], Config config, int *collection)
{
	//Check for config file.
	if (argc >= 2)
	{
		if (strstr(argv[1], ".hdf5")) {
			hid_t file_id;
			config.filetype = 1;
			file_id = H5Fopen(argv[1], H5F_ACC_RDWR, H5P_DEFAULT);
			if (file_id < 0) { exit(2); }
			*collection = H5Lexists(file_id, "/ms_dataset", H5P_DEFAULT) > 0;
			config = mh5LoadConfig(config, file_id);
			//printf("Using HDF5 mode\n");
			H5Fclose(file_id);
		}
		else {
			//printf("Loading Config File: %s\n", argv[1]);
			config.filetype = 0;
			config = LoadConfig(config, argv[1]);
		}
	}
	else {
		//If no config file, print help page
		PrintHelp();
		exit(88);
	}
	return config;
}

int main(int argc, char *argv[])
{

	int result = 0;

	if (argc > 2)
	{
		if (strcmp(argv[2], "-nthreads") == 0) {
#ifdef _OPENMP
			omp_set_num_threads(atoi(argv[3]));
			printf("Number of Threads: %d\n", atoi(argv[3]));
#else
			printf("OpenMP is unavailable; -nthreads is ignored.\n");
#endif
		}
	}

	int collection = 0;
	Config config;
	SetDefaultConfig(&config);

	config=ImportConfig(argc, argv, config, &collection);

	if (argc > 2)
	{
		if (strcmp(argv[2], "-conv") == 0) { conv_main(argc, argv, config); return 0; }
	}

	if (config.netflag == 1 && (collection || config.imflag == 1 || config.cdmsflag != 0)) {
		fprintf(stderr, "netflag 1 supports single MS spectra only.\n");
		return 60;
	}

	if (collection)
	{
		if (config.chromsig > 0 && isfinite(config.chromsig)) {
			const char* command = argc > 2 ? argv[2] : NULL;
			if (command != NULL &&
				(strcmp(command, "-proc") == 0 || strcmp(command, "-extract") == 0 ||
				 strcmp(command, "-peaks") == 0)) {
				return run_metaunidec(argc, argv, config);
			}
			if (command != NULL &&
				(strcmp(command, "-ultraextract") == 0 || strcmp(command, "-charges") == 0 ||
				 strcmp(command, "-scanpeaks") == 0)) {
				fprintf(stderr, "UniChrom does not provide the charge-resolved per-scan outputs required by %s.\n",
						command);
				return 12;
			}
			/* A grid refresh consumes the coupled outputs; it must not run
			 * chromatographic deconvolution a second time. */
			if (command != NULL && strcmp(command, "-grids") == 0) {
				if (config.exchoice == 6 || config.exchoice == 7) {
					fprintf(stderr, "UniChrom charge extraction requires charge-resolved outputs, which are not yet available.\n");
					return 12;
				}
				hid_t file_id = H5Fopen(argv[1], H5F_ACC_RDWR, H5P_DEFAULT);
				if (file_id < 0) { return 2; }
				const int ready = question_grids(file_id);
				H5Fclose(file_id);
				if (!ready) {
					result = run_chromatogram(argc, argv, config);
					if (result != 0) { return result; }
				}
				return run_metaunidec(argc, argv, config);
			}
			if (command != NULL && strcmp(command, "-all") == 0 &&
				(config.exchoice == 6 || config.exchoice == 7)) {
				fprintf(stderr, "UniChrom charge extraction requires charge-resolved outputs, which are not yet available.\n");
				return 12;
			}
			printf("UniChrom Run\n");
			result = run_chromatogram(argc, argv, config);
			if (result == 0 && command != NULL &&
				(strcmp(command, "-all") == 0 || strcmp(command, "-newgrids") == 0)) {
				argv[2] = "-grids";
				result = run_metaunidec(argc, argv, config);
			}
		} else {
			printf("MetaUniDec Run\n");
			result = run_metaunidec(argc, argv, config);
		}
		return result;
	}


	if (config.imflag == 1)
	{
		printf("UniDec Ion Mobility Run\n");
		result = run_unidec_IM(argc, argv, config);
	}
	else if (config.cdmsflag == 2)
	{
		printf("UniDec Chromatographic CDMS Run\n");
		result = run_unidec_UCCD(argc, argv, config);
	}
	else if (config.cdmsflag == 1)
	{
		printf("UniDecCD Run\n");
		result = run_unidec_CD(argc, argv, config);
	}
	else
	{
		printf("UniDec Run\n");
		result = run_unidec(argc, argv, config);
	}

	return result;

}
//
