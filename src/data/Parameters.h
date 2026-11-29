// Problem and algorithm parameters: command-line arguments (algorithm, PCG
// strategy, epsilon, phi0, rho, time limit, threads) and constants of the paper
// runs (penalties, line-search settings, column limits). See docs/parameters.md.

#ifndef PARAMETERS_H
#define PARAMETERS_H

#include <vector>			/* Need for vector */
using std::vector;
#include <math.h>
#include <iostream>

class Parameters
{
public:

	// Constructive
	Parameters(int argc, char ** argv);
	~Parameters(void);

	// accessors
	const double get_doseRate_MAX() const { return doseRate_MAX; }
	const double get_doseRate_MAX2() const { return doseRate_MAX2; }

	const double get_penaltyUnderDose() const { return penaltyUnderDose; }
	const double get_penaltyOverDose() const { return penaltyOverDose; }
	const double get_penaltyOverDoseTumor() const { return penaltyOverDoseTumor; }


	const double get_initialAggregTumorRate() const { return initialAggregTumorRate;}
	const double get_initialAggregNormRate() const { return initialAggregNormRate;}


	const unsigned short int get_itsMaxRadPerFrac() const {return itsMaxRadPerFrac;}
	const int				 get_itsMaxIter() const {return itsMaxIter;}
	const int 				 get_itsMAxNNZcol() const {return itsMAxNNZcol;}
	const int 				 get_itsMaxCol_Initial() const {return itsMaxCol_Initial;}

	const unsigned short int get_firstDegree() const { return firstDegree; }
	const unsigned short int get_arcLength() const { return arcLength; }
	const unsigned short int get_itsNbThreads() const { return itsNbThreads; }

	const unsigned short int get_argum_series() const { return argum_series; }


	const bool get_flag_Agg_Generate() const {return flag_Agg_Generate;}

	const int get_probNum() const {return probNum;}

	const int get_itsStrategy() const {return itsStrategy;}

	const double get_lineSearch_tolerance_base() const {return lineSearch_tolerance_base;}
	const int get_lineSearch_tolerance_powere() const {return lineSearch_tolerance_power;}
	const double get_lineSearch_alpha() const {return lineSearch_alpha;}
	const double get_lineSearch_tolerance_min() const {return lineSearch_tolerance_min;}
	const double get_bcg_tolerance1() const {return bcg_tolerance1;}

	const int get_bcgFinalObjCalculIter() const {return bcgFinalObjCalculIter;}

	const bool get_flag_FW_LS_strategy() const {return flag_FW_LS_strategy;}
	const bool get_flag_ParetoSurface() const {return flag_ParetoSurface;}
	void set_flag_ParetoSurface(bool v) {flag_ParetoSurface = v;}
	const bool get_flag_lowerParetoFront() const {return flag_lowerParetoFront;}

	const int get_itsMaxIter_PS() const {return itsMaxIter_PS;}
	const int get_max_nonColumnIterations() const {return max_nonColumnIterations;}

	const bool get_itsPhi_initial_PS() const {return itsPhi_initial_PS;}
	const double get_itsEpsilon_PS() const {return itsEpsilon_PS;}
	const double get_itsEpsilon_Percent_PS() const {return itsEpsilon_Percent_PS;}
	const double get_its_PS_MaxTime() const {return its_PS_MaxTime;}
	const long get_itsMaxCGIterations() const {return itsMaxCGIterations;}
	const double get_its_PS_PCG_reduceRatio() const {return its_PS_PCG_reduceRatio;}

	// Set methods
	void set_penaltyUnderDose(double v) { penaltyUnderDose = v; }
	void set_penaltyOverDose(double v) { penaltyOverDose = v; }
	void set_penaltyOverDoseTumor(double v) { penaltyOverDoseTumor = v; }

private:

	//Algorithm Parameters
	double 				penaltyUnderDose;			// penalty of under dose in tumor voxels in the objective function; e.g. 30
	double 				penaltyOverDose;			// penalty of over dose in normal voxels in the objective function; e.g. 1
	double 				penaltyOverDoseTumor;		// penalty of over dose in tumor voxels in the objective function; e.g. 10
	int				 	itsMaxIter;  				// maximum iteration per column-generation run
	int				 	itsMAxNNZcol;				// CG stops when this many columns have positive weight
	unsigned short int 	firstDegree;           		// Initial degree in reading data is considered as 0
	double 				initialAggregTumorRate;		// the initial percentage of tumor voxels which would be selected as representative voxels
	double 				initialAggregNormRate;		// the initial percentage of normal-tissue voxels which would be selected as representative voxels
	unsigned short int 	arcLength;           		// legacy argument 4 (fixed at 1)
	unsigned short int 	itsNbThreads;          		// OpenMP threads (data reading, pricing)

	int 				itsMaxCol_Initial;			// max number of columns generated for one plan

	/* Problem parameters */
	double 				doseRate_MAX;				// sum of column weights in the master problem (unit simplex: 1)
	double 				doseRate_MAX2;				// intensity scale of a column (1800 prostate, 20 H&N), see docs/parameters.md

	short int 			itsMaxRadPerFrac; 			// dose per fraction (Gy); nb fractions = ceil(max prescription / itsMaxRadPerFrac)




	bool 	flag_Agg_Generate; 			// 1: generate the voxel sample from the sampling rates; 0: read a stored sample file if present

	/* strategy */
	unsigned short int itsStrategy; 	// legacy argument 3 (fixed at 0)

	/* other */
	unsigned short int	argum_series;			// series label (argument 6) used in output file names
	int probNum;							// algorithm (argument 5): 1 = CG-FW, 2 = CG-BCG, 3 = CG with CPLEX


	/*BCG parameters */
	double 	lineSearch_tolerance_base;	// line-search tolerance = base^(iteration mod power), at least min
	int 	lineSearch_tolerance_power;
	double 	lineSearch_tolerance_min;
	double 	bcg_tolerance1;				// gradient-norm tolerance of CG-BCG
	double 	lineSearch_alpha;			// initial step of the line search

	int bcgFinalObjCalculIter;

	int	 max_nonColumnIterations;		// max consecutive CG-BCG iterations without pricing

	bool flag_FW_LS_strategy;			// CG-FW step: 1 = bisection line search; 0 = 2/(t+2)

	/*PS parameters */
	bool 	flag_ParetoSurface; 		// 1: to do pareto surface
	int 	itsMaxIter_PS;				// max number of PCG iterations
	bool 	flag_lowerParetoFront; // 0: without horizental and vertical axes and (1,1) 1: with horizental and vertical axes and (1,1)

	double	itsEpsilon_PS;			// target approximation error epsilon
	double	itsEpsilon_Percent_PS;	// relative gap tolerance in percent
	double	itsPhi_initial_PS;		// initial target distance phi0

	double  its_PS_MaxTime;			// Maximum time (stop criterion)
	long    itsMaxCGIterations;		// limit on CG iterations over the whole run (0: none)
	double  its_PS_PCG_reduceRatio; // reduction rate rho of the target distance (breadth strategy)
};

#endif
