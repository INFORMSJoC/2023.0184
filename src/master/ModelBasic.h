// Base class of the restricted master problem (BCG): copies problem sizes,
// structure weights, dose-rate scaling and run parameters from MyData, and
// holds the run labels (argum*) used in output file names.

#ifndef ModelBasic_H
#define ModelBasic_H

#include "MyData.h"
#include <iostream>
#include <vector>
#include <limits>
#include "Position.h"
#include "EigenTypes.h"
#include "DualValues.h"
#include "Object.h"

const double doubleInfinitePos = 9999999999;

class ModelBasic
{
public:

	// constructive
	ModelBasic(MyData & itsData);
	~ModelBasic(void);


protected:
	MyData & myData;

#ifdef PCG_WITH_CPLEX
	IloEnv env;						// CPLEX environment (CPLEX restricted master problem only)
#endif

	long nbT;						// nb of tissues (structures)
	long nbO;						// nb of objectives
	std::vector<long> nbVox;		// nb of voxels in each tissue
	long nbS;						// number of sectors (beam angles)
	double RMAX;					// max dose rate
	double RMAX2;					// intensity scale of a column (doseRate_MAX2, see docs/parameters.md)

	int nbFrac;					    // nb fractions (days) for radiotherpy sessions max 2 Gy per day is considered e.g. 68 / 2 = 34
	double minTumorTreshold;		// upper bound of the dose-violation variables in the CPLEX RMP (100, i.e. not binding)
	int nbTotalVox;					// nb total voxels
	int nbTumorVox;					// nb tumor voxels
	int nbNormalVox;				// nb normal voxels
	double InstanceParam_over, InstanceParam_lower; // to be used in name of files when the results should be written

	double initialAggregTumorRate;	// the initial percentage of tumor voxels which would be selected as representative voxels
	double initialAggregNormRate;	// the initial percentage of normal-tissue voxels which would be selected as representative voxels


	double 	argum1;
	double 	argum2;
	double 	argum3;
	double 	algorithmId;
	double 	argum5;
	double 	argum6;
	double 	argum7;
	double 	argum8;

	int		argum_series;
	int 	probNum;



	int 	itscaseIdx;
	double  epsilon;
	int 	maxIter;

};

#endif
