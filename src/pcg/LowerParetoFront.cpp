#include "LowerParetoFront.h"

LowerParetoFront::LowerParetoFront(void)
{
}

// Initial front from two supporting lines (in PCG: the two coordinate axes);
// its single vertex is their intersection.
LowerParetoFront::LowerParetoFront(LB_struct v1, LB_struct v2)
{
	Line2 	tempLine1, tempLine2;
	Vec2 	point_intersect;

	its_LB_Points.push_back(v1);
	its_LB_Points.push_back(v2);

	tempLine1 = its_LB_Points[0].get_LB_line_II();
	tempLine2 = its_LB_Points[1].get_LB_line_II();

	point_intersect = tempLine1.intersection(tempLine2);

	its_LPF_Points.push_back(point_intersect);

	its_LPF_Lines.push_back(tempLine1);
	its_LPF_Lines.push_back(tempLine2);

	its_LPF_Points_line1.push_back(0);
	its_LPF_Points_line2.push_back(1);

	itsLines_points.resize(2);
	itsLines_points	[0]++;
	itsLines_points	[1]++;

}

LowerParetoFront::~LowerParetoFront(void)
{
}

// Adds the supporting line of new_LB_point. If it cuts off part of the current
// front, its intersections with the existing lines become new vertices, the
// cut-off vertices and lines without vertices are removed, and 1 is returned;
// otherwise the front is unchanged and 0 is returned.
bool LowerParetoFront::insert(LB_struct new_LB_point)
{

	std::cout << "\t LowerParetoFront insert" << std::endl;

	Vec2 	point_intersect;
	Line2 	tempLine1, tempLine2;

	Vec2 tempNorm;
	vector < int > removable2;
	int lprim1;
	bool flag_newActive;
	bool flag_LB;
	double tempDouble1;

	tempLine1 = new_LB_point.get_LB_line_II();

	if ( (new_LB_point.get_LB_point_II_1(0) == 0.1 && new_LB_point.get_LB_point_II_1(1) == 0.1) ||
		 (new_LB_point.get_LB_point_II_1(0) == 1 && new_LB_point.get_LB_point_II_1(1) == 1)
	)
	{
		return 0;

	}

	flag_LB = 0;

	int primal_its_LPF_Lines_size  =  its_LPF_Lines.size();
	int primal_its_LPF_Points_size  =  its_LPF_Points.size();

	for (int l1 = 0 ; l1 < primal_its_LPF_Lines_size ; l1++)
	{
		tempLine2 = its_LPF_Lines[l1];

		point_intersect = tempLine1.intersection(tempLine2);

		for (int l3 = 0 ; l3 < point_intersect.size(); l3++)
		{
			if ( point_intersect[l3] <= 0 && point_intersect[l3] >= -0.00001 )
			{
				point_intersect[l3] = 0;
			}
		}

		flag_newActive = 1;

		for (int l3 = 0 ; l3 < primal_its_LPF_Lines_size; l3++)
		{
			tempNorm = its_LB_Points[l3].get_norm_vec2();

			if ( double(point_intersect.dot(tempNorm) + 0.00000001) < its_LB_Points[l3].get_value_LB_point_II())
			{
				flag_newActive = 0;
				break;
			}
		}

		if (flag_newActive == 0)
			continue;

		if (flag_LB == 0)
		{
			flag_LB = 1;
			its_LB_Points.push_back(new_LB_point);
			its_LPF_Lines.push_back(tempLine1);
			itsLines_points.push_back(0);
		}

		its_LPF_Points.push_back(point_intersect);

		its_LPF_Points_line1.push_back(l1);
		its_LPF_Points_line2.push_back(primal_its_LPF_Lines_size);

		itsLines_points	[l1]++;
		itsLines_points	[itsLines_points.size() - 1]++;

	}

	if (primal_its_LPF_Points_size  == its_LPF_Points.size())
	{
		return 0;
	}
	removable2.clear();

	tempNorm = new_LB_point.get_norm_vec2();

	for (int l4 = 0; l4 < primal_its_LPF_Points_size  ; l4++)
	{

		tempDouble1 = double(its_LPF_Points[l4].dot(tempNorm));

		if ( ( new_LB_point.get_value_LB_point_II() - tempDouble1 ) > 0.00000001 )
		{
			removable2.push_back(l4);
			continue;
		}
	}

	std::sort(removable2.rbegin(), removable2.rend());

	for (int l5 = 0; l5 < removable2.size(); l5++)
	{

		its_LPF_Points.erase(its_LPF_Points.begin() + removable2[l5]);

		itsLines_points	[its_LPF_Points_line1[removable2[l5]]]--;

		its_LPF_Points_line1.erase(its_LPF_Points_line1.begin() + removable2[l5]);

		itsLines_points	[its_LPF_Points_line2[removable2[l5]]]--;

		its_LPF_Points_line2.erase(its_LPF_Points_line2.begin() + removable2[l5]);

	}

	removable2.clear();
	for (int l6 = 0; l6 < itsLines_points.size(); l6++)
	{
		if (itsLines_points[l6] == 0)
		{
			removable2.push_back(l6);
		}
	}
	std::sort(removable2.rbegin(), removable2.rend());

	for (int l5 = 0; l5 < removable2.size(); l5++)
	{
		itsLines_points.erase(itsLines_points.begin() + removable2[l5]);

		for (int l8 = 0; l8 < its_LPF_Points_line1.size(); l8++)
		{
			if (its_LPF_Points_line1[l8] > removable2[l5])
				its_LPF_Points_line1[l8]--;
			if (its_LPF_Points_line2[l8] > removable2[l5])
				its_LPF_Points_line2[l8]--;
		}

		its_LB_Points.erase(its_LB_Points.begin() + removable2[l5]);
		its_LPF_Lines.erase(its_LPF_Lines.begin() + removable2[l5]);
	}

	return 1;
}

// Prints the LPF vertices to stdout (print(file): to a log file).
void LowerParetoFront::print()
{
	std::cout << "\t Lower Pareto points: "   << std::endl;
	for ( int l1 = 0 ; l1 <its_LPF_Points.size(); l1++)
	{
		std::cout << "\t \t " << l1 << ": \t " << its_LPF_Points[l1][0] << "\t" << its_LPF_Points[l1][1]<< std::endl;
	}

}

void LowerParetoFront::print(std::ofstream &  PS_DetailsFile)
{
	PS_DetailsFile << "\t Lower Pareto points: "   << std::endl;
	for ( int l1 = 0 ; l1 <its_LPF_Points.size(); l1++)
	{
		PS_DetailsFile << "\t \t " << l1 << ": \t " << its_LPF_Points[l1][0] << "\t" << its_LPF_Points[l1][1]<< std::endl;
	}

}
