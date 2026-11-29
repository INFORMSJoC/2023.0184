#include <cstdlib>
#include "Parameters.h"

// Sets all parameters from the command line (see docs/parameters.md for the
// argument positions) and the constants of the paper runs.
Parameters::Parameters(int argc, char ** argv)
{
	// CORT prostate (argv[2] = 5) and head-and-neck (argv[2] = 6).
	// All values below are those used for the paper; see docs/parameters.md.


	doseRate_MAX = 1;

	if (atof(argv[2]) == 5)
		doseRate_MAX2 = 1800;
	else if (atof(argv[2]) == 6)
		doseRate_MAX2 = 20;


	initialAggregTumorRate = 1; // 0.4;
	initialAggregNormRate = 1; // 0.1;




	argum_series = 999;				// only to differentiate different runs of the problem.

	itsStrategy = atof(argv[3]);// 11
	arcLength = atof(argv[4]); //12

	probNum = atof(argv[5]);//13
	argum_series = atof(argv[6]);//14


	itsMaxRadPerFrac = 2;

	itsMaxIter = 50000;
	itsMAxNNZcol = 50000;

	itsMaxCol_Initial = 1000;
	itsMaxIter_PS = 2000;


	firstDegree = 0;           		//Initial degree in read data is considered as 0


	itsNbThreads = 5;				// number of threads used in the whole algorithm; it should be equal what is mentioned in the script


	flag_Agg_Generate = 0; // 0: reads a stored voxel sample if present; 1: generates the sample from scratch

	/*BCG parameters */
	lineSearch_tolerance_base = 0.9;
	lineSearch_tolerance_power = 10;
	lineSearch_tolerance_min = 0.05;

	if (atof(argv[2]) == 5)
		lineSearch_alpha = 0.7;
	else if(atof(argv[2]) == 6)
		lineSearch_alpha = 0.1;

	bcg_tolerance1 = 1;
	bcgFinalObjCalculIter = 1;

	flag_FW_LS_strategy = 1;

	flag_ParetoSurface = 1; 		// flag for doing Pareto Surface
	flag_lowerParetoFront = 1;      // 0: without horizental and vertical axes and (1,1) 1: with horizental and vertical axes and (1,1)

	max_nonColumnIterations = 50;

	itsEpsilon_PS = atof(argv[8]);
	itsEpsilon_Percent_PS = 2;
	itsPhi_initial_PS = atof(argv[9]);

	its_PS_MaxTime = 3600;	 		// Maximum time (stop criterion)
	its_PS_PCG_reduceRatio = atof(argv[10]);

	// Optional run controls (not on the original command line):
	//   argv[12]  wall-clock limit in seconds (paper: 3600 for PCG, 180 for the single-objective runs)
	//   argv[13]  number of OpenMP threads (paper: 5)
	//   argv[14]  limit on the column-generation iterations over the whole run (0: no limit)
	if (argc > 12) its_PS_MaxTime = atof(argv[12]);
	if (argc > 13) itsNbThreads = (unsigned short int) atoi(argv[13]);
	itsMaxCGIterations = (argc > 14) ? atol(argv[14]) : 0;
}

Parameters::~Parameters(void)
{
}
