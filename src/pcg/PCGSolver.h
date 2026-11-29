// Driver of the method. solve draws the voxel sample, builds the restricted master problem
// (BCG) and the pricing problem (AperturePricing), runs column generation for the initial plans
// (initial weight vectors) and then the PCG loop (Algorithm 1 of the paper): upper and lower
// Pareto fronts, point and facet gaps, dominated edges, choice of the next weight vector or plan,
// and continued column generation (continueColumnGeneration). It also keeps the plans (each with its own
// RMP state, copied to and from BCG) and writes the output files.

#ifndef PCGSOLVER_H
#define PCGSOLVER_H

#include "TwoInt.h"
#include <set>
#include <queue>
#include <numeric>

#include "AperturePricing.h"
#include "Pareto_MOCG.h"
#include "Facet.h"
#include "BCG.h"
#include "LowerParetoFront.h"

using namespace std;

class PCGSolver
{
public:
	PCGSolver(MyData & myData);
	~PCGSolver();
	void initial_dualValues_dense(double pNormal, double pTumor, MyData & myData, BCG & mrBCG);
	void setInitialArguments(MyData & myData);

	// Main entry point (column generation for the initial plans and PCG loop), pricing call,
	// lower-bound points of the facets, facets and their weight vectors
	bool solve(MyData & myData, bool & Quality, vector < DVHobj > & points, double & compTimeMain, int & countPostIterMain, int & main_MOCG_total_extreme_nbPareto, int & main_MOCG_total_extreme_cols, double & main_facet_max_gap ,  double & main_facet_max_gap_percent);
	void pricing_aperture(MyData & myData, int nbIteration, ofstream & IterationFile, ofstream & IterationCompTimeFile, AperturePricing & prProblem, double & timeGradient);
	void computeFacetLowerBoundPoints(vector < Plan > & itsPlans, 	vector < Facet > & itsFacets);
	vector < ColVector_double > computeFacetWeights( vector < Plan > & itsPlans, vector < TwoInt > & vector_I, vector < ColVector_double > & actualWeight);

private:

	vector <Aperture> newApertures;  				// aperture returned by the pricing in the current iteration
	DualValues dualValues; 				// pricing duals (objective gradient per sample voxel) from the RMP


	SpDoubleVec doseValue;

	// run parameters used in the output file names (setInitialArguments)
	double  argum1;
	double  argum2;
	double  argum3;
	double  algorithmId;
	double  argum5;
	double  argum6;
	double  argum7;
	double  argum8;
	double  argum9;
	double  argum10;
	double  argum11;
	double  argum12;
	double  argum13;

	double	argumTime;

	// --max-iterations: CG iterations done so far in the run and their limit (0: no limit)
	long	nbCGIterationsTotal = 0;
	long	maxCGIterations = 0;
	bool	iterationLimitReached() const { return maxCGIterations > 0 && nbCGIterationsTotal >= maxCGIterations; }
	int 	argum_series;

	bool 	flag_pricing;					// 1: first iteration of a plan, price beam angle 0 only

	// voxel doses (voxelDose_Z: dose of every evaluation voxel for the current x)
	SpDoubleVec voxelDose_vUp_Normal;
	SpDoubleVec voxelDose_vLow_Tumor;
	SpDoubleVec voxelDose_Z;

	double compTime;
	int 	itscaseIdx;

	// lower Pareto front
	vector < Vec2 > activePoints ;
	vector < int > activePoints_line1;
	vector < int > activePoints_line2;

	LowerParetoFront 	itsLowerParetoFront;

	vector < Facet> itsFacets;				// facets (edges) of the upper Pareto front
	Plan 			itsBlockedPlan;			// RMP after the first aperture; start of new plans with independent columns
	bool			itsBlockedPlan_flag;

	void transfer_BCG_To_Plan(BCG & mrBCG, Plan & plan);
	void transfer_Plan_TO_BCG(BCG & mrBCG, Plan & plan);

	// Pareto sets: one per plan; all points; ESN points (upper Pareto front); all points with
	// their lower-bound lines
	vector < Pareto_MOCG > pareto_MOCG_plan;

	Pareto_MOCG pareto_MOCG_total;
	Pareto_MOCG pareto_MOCG_total_extreme;
	Pareto_MOCG pareto_MOCG_general;
	void   continueColumnGeneration(int planCounter, MyData & myData, BCG & mrBCG, AperturePricing & prProblem,
							ofstream & BCG_DetailsFile, ofstream & IterationFile,
							ofstream & IterationCompTimeFile,
							ofstream &  CompTimeDetailsFile,
							bool flag_select_new,
							ofstream & PS_DetailsFile, int & continueCG_nbNewColumns, double t_1, double & tTotal_reDefine);
	int checkNewInOld_o(vector < Plan > & itsPlans, ColVector_double & new_Weight, Pareto_MOCG & pareto_MOCG_total_extreme);

	int extremePlan_0, extremePlan_1;		// plans with the smallest / largest f1
	bool 	flag_changeExtremePlan;

	int 	nbO;							// number of objectives

};

#endif
