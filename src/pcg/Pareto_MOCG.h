// A set of points in the bi-objective space (f1, f2), each the objective vector
// of a plan, with its non-dominated subset. PCG keeps several instances: all
// non-dominated points, the ESN points that define the upper Pareto front, the
// lower-bound lines of the lower Pareto front, and one set per plan. It also
// computes the facet normals and the point and facet gaps.

#ifndef PARETO_MOCG_H
#define PARETO_MOCG_H

#include <iostream>			/* Need for printf */
#include <fstream>
#include <vector>			/* Need for vector */
using std::vector;
#include "AdjList.h"
#include "EigenTypes.h"
#include "Plan.h"
#include "LB_struct.h"
#include "Facet.h"
#include "Object.h"
#include "LowerParetoFront.h"

class Pareto_MOCG
{
public:

	//constructor
	Pareto_MOCG(void);
	Pareto_MOCG(int id);
	Pareto_MOCG(int id, int v);

	~Pareto_MOCG(void);

	// Insertion of a new point and update of the non-dominated set (see Pareto_MOCG.cpp)
	bool insertNonDominated(RowVector_double e, int iter, int plan, vector < int > & removedParetoSolution);
	bool insertExtremeSupported(RowVector_double e, int iter, int plan, vector < int > & removedParetoSolution);
	bool check_nondominated(RowVector_double  e, int plan);

	// Accessors
	int get_nbPareto(){ return paretoSolutions.size(); }
	int get_paretoSolutions(int i){ return paretoSolutions[i]; }
	vector < int  > get_paretoSolutions(){ return paretoSolutions; }
	int get_solutions_Plans(int i){ return solutions_Plans[i]; }
	vector < int > get_itsActStructObj(){ return itsActStructObj;}
	LB_struct get_LB_points(int i){return LB_points[i];}
	vector < LB_struct > get_LB_points(){return LB_points;}
	int get_nb_LB_points(){return LB_points.size();}
	void add_LB_Plan(int i, int j){LB_points[i].insert_plan(j);}
	vector < Object >  get_itsObjects(){return itsObjects;}

	void set_itsActStructObj(vector < int > v){itsActStructObj = v;}
	void set_itsObjects(vector < Object > v){ itsObjects = v;}

	// Upper / lower Pareto front operations (see Pareto_MOCG.cpp)
	void findNeighbor_o();
	void printParetoPoints(vector < Plan >  itsPlans, std::ofstream & PS_DetailsFile);
	void writeParetoTable(vector < Plan > itsPlans, std::ofstream & file, int iter);

	void erase(int planCounter);
	void 	sort_solutions_Plans_III();
	void 	sort_solutions_Plans_IV(vector <int> & planSolution_plan, vector < ColVector_double > planSolution_obj);
	int 	findPlanWithLargestCGGap(vector < Plan > & itsPlans, double & maxGap);
	int		findLargestFacetGap(vector < Plan > & itsPlans, vector < Facet> & itsFacets,  LowerParetoFront 	& itsLowerParetoFront, double & maxGap);
	int 	findLargestPointGap(vector < Plan > & itsPlans, LowerParetoFront & itsLowerParetoFront, double & maxPlanGap, double & maxPlanGap_percent);
	ColVector_double 	facetWeightVector(vector < Plan > itsPlans,  int I1, int I2, ColVector_double & actualWeight);
	int 	findLargestFacetGapToLBPoint(vector < Plan > & itsPlans, vector < Facet > & itsFacets);
	void 	insert_LB_o(vector < double > value_LB_o, vector < double > itsWeightsStruct_o , bool flag_lowerParetoFront);
	void 	insert_LB_o(vector < double > value_LB_o, vector < double > itsWeightsStruct_o );
	void 	addFacetLowerBoundLines(vector < Facet> & itsFacets );

	int 	check_extreme(  vector < Plan > &  itsPlans );

private:

	int planID;										// identifier of this set (a plan index, or 1000/2000/3000)

	vector < RowVector_double > sol_ObjObj;		// objective vectors (f1, f2) of all inserted points

	vector < LB_struct > LB_points;				// lower-bound supporting lines

	vector < int > paretoSolutions;					// indices of the non-dominated (or ESN) points
	vector < int > solutions_Iter;					// CG iteration at which each point was inserted
	vector < int > solutions_Plans; 				// plan (weight vector) of each point
	vector < AdjList > paretoNeighbor;				// nearest neighbour of each non-dominated point
	vector < int >  itsActStructObj;
	vector < Object >  itsObjects;

	vector < RowVector_double > paretoSolutions_ActStructObj;
	vector < RowVector_double > paretoSolutions_o;

	bool dominatesPoint(int i, int j);
	bool dominatesVector(int i, RowVector_double & sj);

	int nbO;										// number of objectives (2)

};

#endif
