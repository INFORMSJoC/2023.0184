// A facet of the upper Pareto front: the segment between two adjacent ESN
// points (plans), with its normal (weight) vector, the intersection point of
// the lower-bound lines of its two plans, and its facet gap. The PCG loop
// selects the facet with the largest gap and solves a new CG problem with its
// weight vector.

#ifndef FACET_H
#define FACET_H

#include <vector>			/* Need for vector */
using std::vector;
#include <iostream>			/* Need for printf */

#include "EigenTypes.h"
#include "Aperture.h"
#include "TwoDouble.h"
#include "DualValues.h"
#include "LB_struct.h"

class Facet
{
	int 					facetID;
	vector < int > 			itsPlans;				// indices of the end plans (ESN points)
	vector < double > 	 	itsWeight;				// normal (weight) vector of the facet
	vector < double > 	 	itsActWeight;			// weight vector used for the gap computation
	double 					itsGap;					// facet gap (absolute)
	double 					itsGapPercent;			// facet gap relative to the lower bound (%)
	int 					its_plan_close_to_LB;	// plan used to measure the gap

	ColVector_double		I_point_LB;				// intersection of the lower-bound lines of the end plans

	bool 					isAnalyzed_intersect;	// I_point_LB already computed
	bool 					isAnalyzed_insertLB;	// already added to the lower Pareto front
	bool 					isAnalyzed_findClose;	// gap already computed
	bool 					isActive;				// 0 once the facet is no longer part of the upper front
	bool 					isOptimal;

public:

	Facet(void);
	Facet(int id, int nbPlans, int nbObj_s);
	~Facet(void);

	// Accessors
	int get_facetID(){return facetID;}
	int get_nbPlans(){return itsPlans.size();}
	double 	get_itsGap(){return itsGap;}
	double 	get_itsGapPercent(){return itsGapPercent;}
	int 	get_its_plan_close_to_LB(){return its_plan_close_to_LB;}

	bool get_isAnalyzed_intersect(){return isAnalyzed_intersect;}
	bool get_isAnalyzed_insertLB(){return isAnalyzed_insertLB;}
	bool get_isAnalyzed_findClose(){return isAnalyzed_findClose;}
	bool get_isActive(){return isActive;}
	bool get_isOptimal(){return isOptimal;}

	int get_planID(int i){return itsPlans[i];}
	vector <int> get_planID(){return itsPlans;}

	vector < double > get_itsWeight(){return itsWeight;}
	double get_itsWeight(int i){return itsWeight[i];}

	vector < double > get_itsActWeight(){return itsActWeight;}
	double get_itsActWeight(int i){return itsActWeight[i];}

	ColVector_double get_I_point_LB(){return I_point_LB;}
	double 	get_I_point_LB(int i){return I_point_LB[i];}

	// Set methods
	void set_plan( int i, int j ){ itsPlans[i] = j; }
	void set_weight( int i, double v ){ itsWeight[i] = v; }
	void set_itsActWeight( int i, double v ){ itsActWeight[i] = v; }
	void set_I_point_LB( ColVector_double v ){ I_point_LB = v; }
	void set_itsGap( double v ){ itsGap = v; }
	void set_itsGapPercent( double v ){ itsGapPercent = v; }
	void set_its_plan_close_to_LB( int v ){ its_plan_close_to_LB = v; }

	void set_isAnalyzed_intersect( bool v ){ isAnalyzed_intersect = v; }
	void set_isAnalyzed_insertLB( bool v ){ isAnalyzed_insertLB = v; }
	void set_isAnalyzed_findClose( bool v ){ isAnalyzed_findClose = v; }
	void set_isActive( bool v ){ isActive = v; }
	void set_isOptimal( bool v ){ isOptimal = v; }

};

#endif
