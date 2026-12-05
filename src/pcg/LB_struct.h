// One supporting line of the lower Pareto front (Lemmas 2-3) in the
// bi-objective space: the line {y : w.y = w.p} through a lower-bound point p
// with normal (weight) vector w, where p is the objective vector of a CG lower
// bound (or a facet's lower-bound intersection point) and w its weight vector.

#ifndef LBSTRUCT_H
#define LBSTRUCT_H

#include <vector>			/* Need for vector */
using std::vector;
#include <iostream>			/* Need for printf */
#include <EigenTypes.h>

class LB_struct
{
public:
	LB_struct();
	LB_struct(vector < double > value_LB_s2, vector < double > itsWeightsStruct_s);
	LB_struct(vector < double > value_LB_s2, vector < double > itsWeightsStruct_s, vector < int > itsPlans_s);

	~LB_struct();

	// Accessors
	double get_norm_LB_point1_II(int i) { return(norm_LB_point1_II[i]); }
	vector < double > get_norm_LB_point1_II() { return(norm_LB_point1_II); }

	double get_LB_point_II_1(int i) { return(LB_point_II_1[i]); }

	double get_value_LB_point_II() { return(value_LB_point_II); }
	Vec2 get_norm_vec2() { return(norm_vec2); }

	Line2 get_LB_line_II(){return LB_line_II;}

	void insert_plan(int i){LB_plans.push_back(i);}
	void set_plan(vector < int > a){LB_plans = a;}



private:
	vector < double > 	LB_point_II_1;		// lower-bound point p
	vector < double > 	LB_point_II_2;		// second point on the line (on an axis)
	vector < double > 	norm_LB_point1_II;	// weight (normal) vector w
	vector < int > 		LB_plans;    // included plans for the lower bound intersection

	double value_LB_point_II;	// right-hand side w.p

	Vec2  LB_vec2_1;
	Vec2  LB_vec2_2;
	Vec2  norm_vec2;

	Line2 LB_line_II;			// the supporting line
};

#endif
