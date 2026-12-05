#include "Pareto_MOCG.h"

Pareto_MOCG::Pareto_MOCG(void)
{
}

Pareto_MOCG::Pareto_MOCG(int id)
{
	planID = id;
}

// id: identifier of the set; v: number of objectives.
Pareto_MOCG::Pareto_MOCG(int id, int v)
{
	planID = id;
	nbO = v;
}

Pareto_MOCG::~Pareto_MOCG(void)
{
}

// Inserts the objective vector e of plan `plan` (CG iteration iter). Returns 0 if
// e is dominated by a current non-dominated point; otherwise removes the points
// e dominates (their plans are returned in removedParetoSolution) and returns 1.
bool Pareto_MOCG::insertNonDominated(RowVector_double  e, int iter, int plan, vector < int > & removedParetoSolution)
{
	int objidx;

	removedParetoSolution.clear();

	sol_ObjObj.push_back(e);

	solutions_Iter.push_back(iter);
	solutions_Plans.push_back(plan);

	int last_index = sol_ObjObj.size() - 1;

	vector < int > removable;

    for (int k = 0; k < paretoSolutions.size(); ++k) {

		if (dominatesPoint(last_index, paretoSolutions.at(k))) {  // if e dominates i

			removable.push_back(k);

		} else if (dominatesPoint(paretoSolutions.at(k), last_index)) {
            return 0;
        }
    }

	std::sort(removable.rbegin(), removable.rend());

	for (int l = 0; l < removable.size(); l++)
	{

		int k = removable[l];
		int deleteIdx = paretoSolutions.at(k);

		removedParetoSolution.push_back(solutions_Plans[deleteIdx]);

		paretoSolutions.erase(paretoSolutions.begin() + k ); // remove element i  remove(paretoSolutions.at(i))
	}

    paretoSolutions.push_back(last_index);

	return 1;

}

// Returns 1 if new_solution is not dominated by any current non-dominated point.
bool Pareto_MOCG::check_nondominated(RowVector_double  new_solution, int plan)
{

	bool flag_domination;
	int old_solution;

    for (int k = 0; k < paretoSolutions.size(); ++k) {

		old_solution = paretoSolutions.at(k);

		flag_domination = dominatesVector(old_solution, new_solution);

		if ( flag_domination == 1) {
            return 0;
        }
    }

	std::cout << "\n \t \t \t \t domination check :  " << flag_domination << std::endl;

	return 1;
}

// Inserts e into the set of ESN points (upper Pareto front) as insertNonDominated does, then
// removes points that lie above the segment joining their two neighbours (sorted
// by f1), so that only extreme supported points remain. The plans of all removed
// points are returned in removedParetoSolution. Expects at least two points.
bool Pareto_MOCG::insertExtremeSupported(RowVector_double  e, int iter, int plan, vector < int > & removedParetoSolution)
{
	std::cout << "\t \t \t insertExtremeSupported " << std::endl;
	bool isdominating = 0;

	removedParetoSolution.clear();

	vector < int > removedParetoSolution2;

	sol_ObjObj.push_back(e);
	solutions_Iter.push_back(iter);
	solutions_Plans.push_back(plan);

	int last_index = sol_ObjObj.size() - 1;

	int  deleteIdx;

    for (int k = 0; k < paretoSolutions.size(); ++k) {
        if (dominatesPoint(last_index, paretoSolutions.at(k))) {  // if e dominates i

			 deleteIdx = paretoSolutions.at(k);

			removedParetoSolution2.push_back(k);
			removedParetoSolution.push_back(solutions_Plans[deleteIdx]);
			isdominating = 1;

		} else if (dominatesPoint(paretoSolutions.at(k), last_index)) {

			return 0;
        }
    }

	std::sort(removedParetoSolution2.begin(), removedParetoSolution2.end());  // Make sure the container is sorted
	for (auto ii = removedParetoSolution2.rbegin(); ii != removedParetoSolution2.rend(); ++ ii)
	{
		paretoSolutions.erase(paretoSolutions.begin() + *ii);
	}

	paretoSolutions.push_back(last_index);

	sort_solutions_Plans_III();

	ColVector_double y_e(nbO);
	ColVector_double y_i(nbO);
	ColVector_double y_j(nbO);
	ColVector_double y_k(nbO);

	int i, j, k, lBar;
	double c,d;

	ColVector_double normalVector (nbO);

	bool flag_stop = 0;
	bool flag_change;

	while (!flag_stop)
	{
		flag_change	= 0;

		for (int k1 = 0; k1 < paretoSolutions.size() - 2 ; k1 ++)
		{
			i = paretoSolutions[k1];
			j = paretoSolutions[k1+1];
			k = paretoSolutions[k1+2];

			for (int l = 0 ; l < nbO ; l++)
			{

				y_i[l] = sol_ObjObj[i][l];
				y_j[l] = sol_ObjObj[j][l];
				y_k[l] = sol_ObjObj[k][l];
			}

			normalVector [0] =  -(y_k[1] - y_i[1]);
			normalVector [1] =  (y_k[0] - y_i[0]);

			c = normalVector.transpose() * y_i;

			d = normalVector.transpose() * y_j - c;

			if (d > 0)
			{
				removedParetoSolution.push_back(solutions_Plans[j]);

				paretoSolutions.erase(paretoSolutions.begin() + k1 + 1);
				flag_change = 1;

				break;

			}
		}

		if (flag_change == 0)
			flag_stop = 1;
	}

	return 1;
}

// Re-checks the active plans for convexity: a plan whose point lies above the
// segment joining its two neighbours (sorted by f1) is not an ESN point and is
// deactivated. Returns the number of deactivated plans.
int Pareto_MOCG::check_extreme(  vector < Plan > &  itsPlans )
{
	std::cout << "\t \t \t check_extreme " << std::endl;

	bool isdominating = 0;

	vector < int > removedParetoSolution();
	vector < int > removedParetoSolution2;

	vector < ColVector_double > planSolution_obj;
	vector < ColVector_double > planSolution_obj2( itsPlans.size());
	vector < int > planSolution_plan;
	ColVector_double tempVecDouble(nbO);
	vector < int > removedplanSolution_plan;

	for (int i1 = 0; i1 < itsPlans.size(); i1++)
	{
		if (itsPlans[i1].get_isActive() == 0)
			continue;

		tempVecDouble[0] = itsPlans[i1].get_its_obj_o(0);
		tempVecDouble[1] = itsPlans[i1].get_its_obj_o(1);
		planSolution_obj.push_back(tempVecDouble);
		planSolution_obj2[i1] = tempVecDouble;
		planSolution_plan.push_back(i1);
	}

	sort_solutions_Plans_IV(planSolution_plan, planSolution_obj);

	ColVector_double y_e(nbO);
	ColVector_double y_i(nbO);
	ColVector_double y_j(nbO);
	ColVector_double y_k(nbO);

	int i, j, k, lBar;
	double c,d;

	ColVector_double normalVector (nbO);

	bool flag_stop = 0;
	bool flag_change;

	while (!flag_stop)
	{
		flag_change	= 0;

		for (int k1 = 0; k1 < planSolution_plan.size() - 2 ; k1 ++)
		{
			i = planSolution_plan[k1];
			j = planSolution_plan[k1+1];
			k = planSolution_plan[k1+2];

			y_i = planSolution_obj2[i];
			y_j = planSolution_obj2[j];
			y_k = planSolution_obj2[k];

			normalVector [0] =  -(y_k[1] - y_i[1]);
			normalVector [1] =  (y_k[0] - y_i[0]);

			c = normalVector.transpose() * y_i;

			d = normalVector.transpose() * y_j - c;

			if (d > 0)
			{
				removedplanSolution_plan.push_back(j);
				planSolution_plan.erase(planSolution_plan.begin() + k1 + 1);
				flag_change = 1;

				break;

			}
		}

		if (flag_change == 0)
			flag_stop = 1;
	}

	for (int i = 0; i < removedplanSolution_plan.size(); i++)
	{
		itsPlans[removedplanSolution_plan[i]].set_isActive(0);
	}

	for ( int iii=0; iii< itsPlans.size(); iii++)
	{
		if (itsPlans[iii].get_isActive() == 0)
		{
			continue;
		}

	}

	return removedplanSolution_plan.size();
}

// Facet gap (Step 4): for each active facet with non-negative weight w, the gap is
// max over the LPF vertices v of w.(y - v), where y is the objective vector of the
// facet's first plan. Stores gap and gap % in the facets, returns the index of the
// facet with the largest gap and that gap in maxGap.
int Pareto_MOCG::findLargestFacetGap(vector < Plan > & itsPlans, vector < Facet> & itsFacets,  LowerParetoFront 	& itsLowerParetoFront, double & maxGap)
{
	std::cout <<"\n \t findLargestFacetGap "<< std::endl;

	double 				tempDouble;
	vector < double > 	facetLB (itsFacets.size());
	vector < double > 	facetGapPercent (itsFacets.size());
	int 				planId;
	vector < double > 	facet_weight;
	vector < double > 	facet_point;
	Vec2 			 	tempNorm;
	Vec2 			 	tempPoint;
	double				maxGap_Percent;

	vector < Vec2 > LPF_points = itsLowerParetoFront.get_its_LPF_Points();

	vector < double > facets_gap (itsFacets.size(), -999999999);
	maxGap = -999999999;
	int maxGap_idx = -1;

 	for (int facetIdx = 0; facetIdx < itsFacets.size(); facetIdx++)
	{
		if (itsFacets[facetIdx].get_isActive() == 0){

			std::cout << "\t \t facet" << itsFacets[facetIdx].get_facetID() << " is not active. "  << std::endl;

			continue;
		}

		facet_weight = itsFacets[facetIdx].get_itsWeight();

		if (facet_weight[0] < 0 || facet_weight[1] < 0)
		{
			std::cout << "\t \t facet" << itsFacets[facetIdx].get_facetID() << " has at least one negative weight. "  << std::endl;

			continue;
		}

		planId = itsFacets[facetIdx].get_planID(0);
		facet_point = itsPlans[planId].get_its_obj_o();

		for (int oIdx = 0 ;oIdx < facet_weight.size(); oIdx++ )
		{
			tempNorm [oIdx] = facet_weight[oIdx];
			tempPoint [oIdx] = facet_point[oIdx];
		}

		for (int pIdx = 0; pIdx < LPF_points.size(); pIdx++)
		{
			tempDouble = double(tempPoint.dot(tempNorm)) - double(LPF_points[pIdx].dot(tempNorm));

			if (tempDouble > facets_gap[facetIdx])
			{
				facets_gap[facetIdx] = tempDouble;
				facetLB[facetIdx] = double(LPF_points[pIdx].dot(tempNorm));
				facetGapPercent[facetIdx]  = facets_gap[facetIdx] / facetLB[facetIdx] *100;
			}
		}

		if (facets_gap[facetIdx] > maxGap)
		{
			maxGap = facets_gap[facetIdx];
			maxGap_idx = facetIdx;
			maxGap_Percent = facetGapPercent[facetIdx];
		}

		itsFacets[facetIdx].set_itsGap(facets_gap[facetIdx]);
		itsFacets[facetIdx].set_itsGapPercent(facetGapPercent[facetIdx]);
		itsFacets[facetIdx].set_its_plan_close_to_LB(planId);

		itsFacets[facetIdx].set_isAnalyzed_findClose(1);

	}

	std::cout << "\t \t facet maxGap= " << maxGap
					<< "\t facet maxGap_idx = " <<  maxGap_idx
					<< "\t facet maxGap_Percent = " <<  maxGap_Percent
					<< std::endl;

	return maxGap_idx;
}

// Point gap (Step 4): for each active plan with non-negative weight w and objective
// vector y, the gap is max over the LPF vertices v of w.(y - v). Stores gap and
// gap % in the plans, returns the index of the plan with the largest gap and that
// gap (absolute and %) in maxPlanGap / maxplanGap_Percent.
int Pareto_MOCG::findLargestPointGap(vector < Plan > & itsPlans, LowerParetoFront & itsLowerParetoFront, double & maxPlanGap, double & maxplanGap_Percent)
{
	std::cout <<"\n \t findLargestPointGap "<< std::endl;

	double 				tempDouble;
	vector < double > 	planLB (itsPlans.size());
	vector < double > 	planGapPercent (itsPlans.size());
	int 				planId;
	vector < double > 	plan_weight;
	vector < double > 	plan_point;
	Vec2 			 	tempNorm;
	Vec2 			 	tempPoint;

	vector < Vec2 > LPF_points = itsLowerParetoFront.get_its_LPF_Points();

	vector < double > plans_gap (itsPlans.size(), -999999999);
	maxPlanGap = -999999999;
	int maxPlanGap_idx = -1;

 	for (int planIdx = 0; planIdx < itsPlans.size(); planIdx++)
	{
		if (itsPlans[planIdx].get_isActive() == 0){

			std::cout << "\t \t Plan" << itsPlans[planIdx].get_planID() << " is not active. "  << std::endl;

			continue;
		}

		plan_weight = itsPlans[planIdx].get_itemWeight_o();

		if (plan_weight[0] < 0 || plan_weight[1] < 0)
		{
			std::cout << "\t \t Plan" << itsPlans[planIdx].get_planID() << " has at least one negative weight. "  << std::endl;

			continue;
		}

		plan_point = itsPlans[planIdx].get_its_obj_o();

		for (int oIdx = 0 ;oIdx < plan_weight.size(); oIdx++ )
		{
			tempNorm [oIdx] = plan_weight[oIdx];
			tempPoint [oIdx] = plan_point[oIdx];
		}

		for (int pIdx = 0; pIdx < LPF_points.size(); pIdx++)
		{
			tempDouble = double(tempPoint.dot(tempNorm)) - double(LPF_points[pIdx].dot(tempNorm));

			if (tempDouble > plans_gap[planIdx])
			{
				plans_gap[planIdx] = tempDouble;
				planLB[planIdx] = double(LPF_points[pIdx].dot(tempNorm));
				planGapPercent[planIdx]  = plans_gap[planIdx] / planLB[planIdx] *100;
			}
		}

		if (plans_gap[planIdx] > maxPlanGap)
		{
			maxPlanGap = plans_gap[planIdx];
			maxPlanGap_idx = planIdx;
			maxplanGap_Percent = planGapPercent[planIdx];
		}

		itsPlans[planIdx].set_itsGap_LPF(plans_gap[planIdx]);
		itsPlans[planIdx].set_itsGapPercent_LPF(planGapPercent[planIdx]);

	}

	std::cout << "\t \t maxPlanGap= " << maxPlanGap
					<< "\t maxPlanGap_idx = " <<  maxPlanGap_idx
					<< "\t maxplanGap_Percent = " <<  maxplanGap_Percent
					<< std::endl;

	return maxPlanGap_idx;
}

// Adds the lower-bound line through the objective-wise lower bound value_LB_o
// with normal itsWeightsStruct_o (only if flag_lowerParetoFront is set).
void Pareto_MOCG::insert_LB_o(vector < double > value_LB_o, vector < double > itsWeightsStruct_o , bool flag_lowerParetoFront)
{
	vector < double > tempDoubleVec (nbO);

	if (flag_lowerParetoFront == 1)
	{

		for (int objidx2 = 0 ;objidx2 < nbO; objidx2++)
		{
			tempDoubleVec[objidx2] = value_LB_o[objidx2];
		}

		LB_points.push_back(LB_struct(tempDoubleVec, itsWeightsStruct_o));

	}

}

// Adds the lower-bound line through value_LB_s2 with normal itsWeightsStruct_o.
void Pareto_MOCG::insert_LB_o(vector < double > value_LB_s2, vector < double > itsWeightsStruct_o )
{
	vector < double > tempDoubleVec (value_LB_s2.size());

	for (int objidx2 = 0 ;objidx2 < tempDoubleVec.size(); objidx2++)
	{
		tempDoubleVec[objidx2] = value_LB_s2[objidx2];
	}

	LB_points.push_back(LB_struct(tempDoubleVec, itsWeightsStruct_o));

}

// For each active facet not yet processed, adds the lower-bound line through the
// facet's lower-bound intersection point with the facet's weight vector.
void Pareto_MOCG::addFacetLowerBoundLines(vector < Facet> & itsFacets )
{
	std::cout << "\t insert_LB 50 o" << std::endl;

	vector < double > tempDoubleVec1 (nbO);
	vector < double > tempDoubleVec2 (nbO);

	for (int facetIdx = 0; facetIdx < itsFacets.size(); facetIdx++)
	{
		if (itsFacets[facetIdx].get_isActive() == 0 || itsFacets[facetIdx].get_isAnalyzed_insertLB() == 1)
			continue;

		for (int i = 0 ;i < nbO; i++)
		{
			tempDoubleVec1[i] = itsFacets[facetIdx].get_I_point_LB(i);
			tempDoubleVec2[i] = itsFacets[facetIdx].get_itsWeight(i);

		}

		LB_points.push_back(LB_struct(tempDoubleVec1, tempDoubleVec2));
		LB_points[LB_points.size()-1].set_plan ( itsFacets[facetIdx].get_planID() );
		itsFacets[facetIdx].set_isAnalyzed_insertLB(1);

	}

}

// Among the plans of the current non-dominated points, returns the plan with the
// largest CG optimality gap (objective - lower bound) and that gap in
// existing_Extreme_maxGap (-1 and 0 if all gaps are <= 0).
int Pareto_MOCG::findPlanWithLargestCGGap(vector < Plan > & itsPlans, double & existing_Extreme_maxGap)
{
	int 	planIdx;
	double	maxGapmValue = 0;
	int 	maxGapmIdx = -1;
	int objidx ;

	double gapValue;

	for (int exIdx = 0 ; exIdx < paretoSolutions.size(); exIdx++)
	{
		planIdx = solutions_Plans[paretoSolutions [exIdx]];

		gapValue = itsPlans[planIdx].get_itsGap() ;

		if (gapValue > maxGapmValue)
		{
			maxGapmValue = gapValue;
			maxGapmIdx = planIdx;
		}
	}

	existing_Extreme_maxGap = maxGapmValue;
	return maxGapmIdx;
}

// Normal (weight) vector of the facet between plans I1 and I2: the vector
// orthogonal to y(I1) - y(I2), scaled to unit L1 norm. Returned and also
// written to actualWeight.
ColVector_double Pareto_MOCG::facetWeightVector(vector < Plan > itsPlans,  int I1, int I2, ColVector_double & actualWeight)
{
	int i,j;
	int objidx;

	std::cout << "\n\t\t determineInterval_51 _o" << std::endl;

	ColVector_double tempNormalVector(nbO);
	ColVector_double y_I1_I2;

	ColVector_double old_Weight_I1(nbO);
	ColVector_double old_Weight_I2(nbO);

	ColVector_double y_I1(nbO);
	ColVector_double y_I2(nbO);

	bool	check_newW_in_OldWeights;

	for (int objidx = 0 ; objidx < nbO; objidx++)
	{

		y_I1[objidx] = itsPlans[I1].get_its_obj_o(objidx);
		y_I2[objidx] = itsPlans[I2].get_its_obj_o(objidx);

		old_Weight_I1[objidx] = itsPlans[I1].get_ItemWeight(objidx);
		old_Weight_I2[objidx] = itsPlans[I2].get_ItemWeight(objidx);
	}

	y_I1_I2 = (y_I1 - y_I2);
	y_I1_I2[0] *= (-1);

	y_I1_I2 /= (y_I1 - y_I2).cwiseAbs().sum();

	tempNormalVector[0] = y_I1_I2[1];
	tempNormalVector[1] = y_I1_I2[0];

	actualWeight = tempNormalVector;

	check_newW_in_OldWeights = 1;
	for (int objidx2 = 0 ; objidx2 < nbO; objidx2++)
	{
		if (tempNormalVector[objidx2] < std::min(old_Weight_I1[objidx2], old_Weight_I2[objidx2]) ||
			tempNormalVector[objidx2] > std::max(old_Weight_I1[objidx2], old_Weight_I2[objidx2]))
			{
				check_newW_in_OldWeights = 0;
				break;
			}
	}

	return tempNormalVector;
}

// Facet gap with respect to the facet's own lower-bound intersection point I: for
// each active facet not yet analysed, gap = w.y - w.I, with w the facet weight
// and y the objective vector of the facet's first plan. Stores gap and gap % in
// the facets and returns the index of the facet with the largest gap.
int Pareto_MOCG::findLargestFacetGapToLBPoint(vector < Plan > & itsPlans, vector < Facet > & itsFacets)
{

	int		p_close;
	int 	final_pClose;
	int 	selected_facet;
	double 	distance;
	double 	distance2;
	double 	value;
	double 	v;
	double 	value2;
	double 	v2;
	int 	objidx;
	int		planIdx;

	double final_gap_close = -9999999999;
	double final_gap_close_percent = -9999999999;

	ColVector_double Obj_Point (nbO);
	ColVector_double LB_Point (nbO);
	ColVector_double W_Point (nbO);
	vector <int> plans_point;

	std::cout << "\n \t findClosest 50 o" << std::endl;

	for (int facetIdx = 0 ; facetIdx < itsFacets.size(); facetIdx++)
	{

		if (itsFacets[facetIdx].get_isActive() == 0 )
		{
			std::cout << "\t \t facet" << itsFacets[facetIdx].get_facetID() << " is not active. "  << std::endl;

			continue;
		}

		if (itsFacets[facetIdx].get_isAnalyzed_findClose() == 1)
		{
			if (itsFacets[facetIdx].get_itsGap() > final_gap_close)
			{
				final_pClose = itsFacets[facetIdx].get_its_plan_close_to_LB();
				selected_facet = facetIdx;
				final_gap_close = itsFacets[facetIdx].get_itsGap();
				final_gap_close_percent = itsFacets[facetIdx].get_itsGapPercent();
			}

			std::cout << "\t \t facet" << itsFacets[facetIdx].get_facetID() << " is analized befor. "  << std::endl;

			continue;
		}

		distance = 999999999999;
		distance2 = 999999999999;

		W_Point[0] = itsFacets[facetIdx].get_itsActWeight(0);
		W_Point[1] = itsFacets[facetIdx].get_itsActWeight(1);

		if (W_Point[0] < 0 || W_Point[1] < 0)
		{

			continue;
		}

		std::cout << "\t \t Calculaitng gap for facet "   << itsFacets[facetIdx].get_facetID() << " as follow: "  << std::endl;

		plans_point.clear();
		plans_point = itsFacets[facetIdx].get_planID();

		LB_Point = itsFacets[facetIdx].get_I_point_LB();

			planIdx = plans_point[0];

			for (int objidx2 = 0; objidx2 < nbO; objidx2++)
			{
				Obj_Point [objidx2] = itsPlans[planIdx].get_its_obj_o(objidx2);

			}

			value = std::max( Obj_Point.dot(W_Point), 0.0) -  std::max( LB_Point.dot(W_Point), 0.0)  ;
			value2 = value / std::max( LB_Point.dot(W_Point), 0.00000000000001) *  100 ;

			if (value < distance)
			{
				p_close = planIdx;
				distance = value;
				distance2 = value2;

			}

		itsFacets[facetIdx].set_itsGap(distance);
		itsFacets[facetIdx].set_itsGapPercent(distance2);
		itsFacets[facetIdx].set_its_plan_close_to_LB(p_close);

		itsFacets[facetIdx].set_isAnalyzed_findClose(1);

		if (distance > final_gap_close)
		{
			final_pClose = p_close;
			selected_facet = facetIdx;
			final_gap_close = distance;
			final_gap_close_percent = distance2;
		}

	}

	return selected_facet;
}

// Sorts the non-dominated points by increasing f1.
void Pareto_MOCG::sort_solutions_Plans_III()
{

	vector < double > sort_vector (solutions_Plans.size()) ;

	for (int i = 0; i < solutions_Plans.size(); i++)
	{
		sort_vector[i] = sol_ObjObj[i][0];
 	}

	std::sort(paretoSolutions.begin(), paretoSolutions.end(),
		[&](int lhs, int rhs) {
		return sort_vector.at(lhs) < sort_vector.at(rhs); });

}

// Sorts the plan indices planSolution_plan by increasing f1 of planSolution_obj.
void Pareto_MOCG::sort_solutions_Plans_IV(vector <int> & planSolution_plan, vector < ColVector_double > planSolution_obj)
{

	vector < double > sort_vector (planSolution_plan.size()) ;
	vector < int > sort_Idx (planSolution_plan.size()) ;

	for (int i = 0; i < planSolution_obj.size(); i++)
	{
		sort_vector[i] = planSolution_obj[i][0];
		sort_Idx[i] = i;

 	}

	std::sort(sort_Idx.begin(), sort_Idx.end(),
		[&](int lhs, int rhs) {
		return sort_vector.at(lhs) < sort_vector.at(rhs); });

	vector < int > planSolution_Idx (planSolution_plan.size()) ;

	for (int i = 0; i < planSolution_Idx.size(); i++)
	{
		planSolution_Idx[i] = planSolution_plan[sort_Idx[i]];
 	}

	planSolution_plan = planSolution_Idx;

}

// True if stored point i dominates the vector sj (exact comparison).
bool Pareto_MOCG::dominatesVector(int i, RowVector_double & sj)
{
	RowVector_double si = sol_ObjObj[i];
	int objidx;

	for (int objidx2 = 0 ; objidx2 < nbO ; objidx2 ++)	{

		if ( si[objidx2] > sj[objidx2] )
		{
			return false;
		}
	}

	bool isequal =1;
	for (int objidx2 = 0 ; objidx2 < nbO ; objidx2 ++)	{

		if ( si[objidx2] != sj[objidx2] )
		{
			isequal = 0;
			break;
		}
	}

	if (isequal == 1)
		return false;

	return true;
}

// True if stored point i dominates stored point j (tolerance 1e-7).
bool Pareto_MOCG::dominatesPoint(int i, int j)
{
	int objidx;
	bool flag_less = 1;
	double epsilon = 0.0000001;

	RowVector_double si = sol_ObjObj[i];
	RowVector_double sj = sol_ObjObj[j];

	for (int objidx = 0 ; objidx < nbO ; objidx ++)	{

		if ( (si[objidx] - sj[objidx]) > epsilon )
		{
			flag_less = 0;
			break;
		}
	}

	bool isequal =1;
	for (int objidx = 0 ; objidx < nbO ; objidx++)	{

		if ( std::abs(si[objidx] - sj[objidx]) > epsilon )
		{
			isequal = 0;
			break;
		}
	}

	if (isequal == 0 && flag_less ==1)
		return true;
	else
		return false;
}

// Writes the non-dominated points (plan, #apertures, objective, lower bounds, DVH)
// to stdout and to the Pareto-surface detail log.
void Pareto_MOCG::printParetoPoints(vector < Plan > itsPlans, std::ofstream & PS_DetailsFile)
{
	std::cout << "\n \t *** MOCG pareto solution in plan " << planID << "\t size = " << paretoSolutions.size() << std::endl;

	int i;
	int plan_id;
	int objidx;

	PS_DetailsFile	<< "\t" << paretoSolutions.size() ;

	for (int k = 0 ; k < paretoSolutions.size() ; k++)	{

		i = paretoSolutions[k];
		plan_id = solutions_Plans[i];

		std::cout << "\t " << k << "\t id = " << i;
		std::cout << "\t plan = " << solutions_Plans[i];
		std::cout << "\t iter = " << solutions_Iter[i];
		std::cout << "\t Nb Apertures = " << itsPlans[plan_id].get_nb_itsApertures();
		std::cout << "\t Total Objective = " << itsPlans[plan_id].get_its_obj();
		std::cout << "\t LB = " << itsPlans[plan_id].get_its_LB();
		std::cout << "\n";

		PS_DetailsFile	<< "\t" << solutions_Plans[i]
						<< "\t" << itsPlans[plan_id].get_nb_itsApertures()
						<< "\t" << itsPlans[plan_id].get_its_obj()
						<< "\t" << itsPlans[plan_id].get_its_LB();

		for (int objidx2 = 0; objidx2 < nbO; objidx2++)
		{

			std::cout << "\t\t\t" << objidx2 << "\t weight = " << itsPlans[plan_id].get_itemWeight_o(objidx2) << "\t obj = "<< sol_ObjObj[i][objidx2]
						<< "\t LB = "<< itsPlans[plan_id].get_its_LB_o(objidx2)
						<< "\n ";

			PS_DetailsFile	<< "\t" << sol_ObjObj[i][objidx2]
						<< "\t" << itsPlans[plan_id].get_its_LB_o(objidx2);

		}
		PS_DetailsFile << "\t \t DVH \t ";

		vector < DVHobj > planDVH = itsPlans[plan_id].get_itsDVHObj();
		for (int pDVH_Id = 0; pDVH_Id < planDVH.size(); pDVH_Id++ )
			PS_DetailsFile << planDVH[pDVH_Id].get_itsActFrac() << "\t";

	}
	std::cout << "\n" << std::endl;

}

// Writes a table of the non-dominated points at PCG iteration iter to file.
void Pareto_MOCG::writeParetoTable(vector < Plan > itsPlans, std::ofstream & file, int iter)
{
	file << "\n \n *** MOCG pareto solution in iter " << iter << "\t plan = " << planID << "\t size = " << paretoSolutions.size() << std::endl;

	int i;
	int plan_id;

	file << "No. \t id \t Plan \t W1 \t W2 \t iter \t #Apertures \t Total Obj \t Total LB \t Obj 1 \t Obj 2 \t LB 1 \t LB 2 \t DVH 1 \t DVH 2  "<< std::endl;

	for (int k = 0 ; k < paretoSolutions.size() ; k++)	{

		i = paretoSolutions[k];
		plan_id = solutions_Plans[i];

		file	<< k << "\t id = " << i
						<< "\t" << solutions_Plans[i];

		for (int objidx2 = 0; objidx2 < nbO; objidx2++)
		{
			file	<< "\t" << itsPlans[plan_id].get_itemWeight_o(objidx2);
		}

		file			<< "\t" << solutions_Iter[i]
						<< "\t" << itsPlans[plan_id].get_nb_itsApertures()
						<< "\t" << itsPlans[plan_id].get_its_obj()
						<< "\t" << itsPlans[plan_id].get_its_LB();

		for (int objidx2 = 0; objidx2 < nbO; objidx2++)
		{

			file	<< "\t" << sol_ObjObj[i][objidx2];

		}

		for (int objidx2 = 0; objidx2 < nbO; objidx2++)
		{

			file	<< "\t" << itsPlans[plan_id].get_its_LB_o(objidx2);

		}

		vector < DVHobj > planDVH = itsPlans[plan_id].get_itsDVHObj();
		for (int pDVH_Id = 0; pDVH_Id < planDVH.size(); pDVH_Id++ )
			file << "\t" << planDVH[pDVH_Id].get_itsActFrac();

		file << "\n";

	}

}

// Removes the non-dominated points of plan planCounter (a deactivated plan, or a
// continued plan before its new point is inserted).
void Pareto_MOCG::erase(int planCounter)
{
	int plan_prev;

	for (int i = 0; i < paretoSolutions.size(); i++)
	{

		plan_prev = solutions_Plans[paretoSolutions[i]];

		if (plan_prev == planCounter)
		{

			paretoSolutions.erase(paretoSolutions.begin()+i);

		}
	}
}

// Computes the nearest neighbour (squared Euclidean distance) of each non-dominated point.
void Pareto_MOCG::findNeighbor_o()
{
	if (paretoSolutions.size() < 1 )
	{
		std::cout << "No neighbor finding because size is < 1. " << std::endl;
		return;
	}

	double dist;
	int i, j;
	paretoNeighbor.clear();

	for (int k = 0; k < paretoSolutions.size(); k++ )
	{
		paretoNeighbor.push_back( AdjList(-1, INFINITY) );
	}

	for (int k = 0; k < paretoSolutions.size(); k++ )
	{
		i = paretoSolutions[k];

		for (int l = k+1; l < paretoSolutions.size(); l++ )
		{
			if (l == k)
				continue;

			j = paretoSolutions[l];

			dist = (sol_ObjObj[i]-sol_ObjObj[j]).squaredNorm();

			if (dist < paretoNeighbor[k].getWeight())
			{
				paretoNeighbor[k].set_weight(dist);
				paretoNeighbor[k].set_v(j);
			}
			if (dist < paretoNeighbor[j].getWeight())
			{
				paretoNeighbor[j].set_weight(dist);
				paretoNeighbor[j].set_v(k);
			}
		}
	}
}
