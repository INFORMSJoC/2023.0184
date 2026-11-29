#include "LB_struct.h"

LB_struct::LB_struct()
{
	LB_point_II_1.resize(2);
	LB_point_II_2.resize(2);
	norm_LB_point1_II.resize(2);
	LB_plans.clear();

}

// Builds the supporting line through the lower-bound point value_LB_s2 with
// normal vector itsWeightsStruct_s. The axis weights (0,1) and (1,0) give the
// coordinate axes; this case assumes the point is the origin (as used for the
// two initial lines of the lower Pareto front).
LB_struct::LB_struct(vector < double > value_LB_s2, vector < double > itsWeightsStruct_s)
{

	LB_plans.clear();

	LB_point_II_1.resize(2);
	LB_point_II_2.resize(2);
	norm_LB_point1_II.resize(2);

	LB_point_II_1 = value_LB_s2;
	norm_LB_point1_II = itsWeightsStruct_s;

	LB_vec2_1[0] = value_LB_s2 [0];
	LB_vec2_1[1] = value_LB_s2 [1];

	norm_vec2[0] = itsWeightsStruct_s[0];
	norm_vec2[1] = itsWeightsStruct_s[1];

	if (norm_vec2[0] == 0 && norm_vec2[1] == 1)
	{
		value_LB_point_II = 0;
		LB_vec2_2[0] = 1.0;
		LB_vec2_2[1] = 0.0;
	}
	else if (norm_vec2[0] == 1 && norm_vec2[1] == 0 )
	{
		value_LB_point_II = 0.0;
		LB_vec2_2[0] = 0.0;
		LB_vec2_2[1] = 1.0;
	}
	else if (norm_vec2[1] != 0)
	{
		LB_vec2_2[0] = 0;
		value_LB_point_II = (LB_vec2_1.dot(norm_vec2));
		LB_vec2_2[1] = value_LB_point_II / norm_vec2[1] ;
	}
	else{
		LB_vec2_2[1] = 0;
		value_LB_point_II = (LB_vec2_1.dot(norm_vec2));
		LB_vec2_2[0] = value_LB_point_II / norm_vec2[0] ;
	}

	LB_point_II_1[0] = LB_vec2_1[0];
	LB_point_II_1[1] = LB_vec2_1[1];
	LB_point_II_2[0] = LB_vec2_2[0];
	LB_point_II_2[1] = LB_vec2_2[1];

	LB_line_II = Line2::Through(LB_vec2_1,LB_vec2_2);

}

// As above, and also records the plans that define the lower-bound point.
LB_struct::LB_struct(vector < double > value_LB_s2, vector < double > itsWeightsStruct_s, vector < int > itsPlans_s)
{

	LB_plans = itsPlans_s;

	LB_point_II_1.resize(2);
	LB_point_II_2.resize(2);
	norm_LB_point1_II.resize(2);

	LB_point_II_1 = value_LB_s2;
	norm_LB_point1_II = itsWeightsStruct_s;

	LB_vec2_1[0] = value_LB_s2 [0];
	LB_vec2_1[1] = value_LB_s2 [1];

	norm_vec2[0] = itsWeightsStruct_s[0];
	norm_vec2[1] = itsWeightsStruct_s[1];

	if (norm_vec2[0] == 0 && norm_vec2[1] == 1)
	{
		value_LB_point_II = 0;
		LB_vec2_2[0] = 1.0;
		LB_vec2_2[1] = 0.0;
	}
	else if (norm_vec2[0] == 1 && norm_vec2[1] == 0 )
	{
		value_LB_point_II = 0.0;
		LB_vec2_2[0] = 0.0;
		LB_vec2_2[1] = 1.0;
	}
	else if (norm_vec2[1] != 0)
	{
		LB_vec2_2[0] = 0;
		value_LB_point_II = (LB_vec2_1.dot(norm_vec2));
		LB_vec2_2[1] = value_LB_point_II / norm_vec2[1] ;
	}
	else{
		LB_vec2_2[1] = 0;
		value_LB_point_II = (LB_vec2_1.dot(norm_vec2));
		LB_vec2_2[0] = value_LB_point_II / norm_vec2[0] ;
	}

	LB_point_II_1[0] = LB_vec2_1[0];
	LB_point_II_1[1] = LB_vec2_1[1];
	LB_point_II_2[0] = LB_vec2_2[0];
	LB_point_II_2[1] = LB_vec2_2[1];

	LB_line_II = Line2::Through(LB_vec2_1,LB_vec2_2);

}

LB_struct::~LB_struct()
{
}
