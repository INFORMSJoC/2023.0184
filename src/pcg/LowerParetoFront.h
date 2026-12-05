// Lower Pareto front (LPF, Lemmas 2-3): the piecewise-linear boundary of the
// region {y : w.y >= w.p for every lower-bound line (w, p) collected during
// PCG} (see LB_struct). Its vertices are used to compute the point and facet
// gaps of the upper Pareto front.

#ifndef LOWERPARETOFRONT_H
#define LOWERPARETOFRONT_H

#include <iostream>			/* Need for printf */
#include <fstream>
#include <vector>			/* Need for vector */
using std::vector;
#include "LB_struct.h"

class LowerParetoFront
{
public:

	//constructor
	LowerParetoFront(void);

	LowerParetoFront(LB_struct v1, LB_struct v2);

	~LowerParetoFront(void);

	// Adds a supporting line; returns 1 if the front changed.
	bool insert(LB_struct v);

	// Accessors
	vector < Vec2 > get_its_LPF_Points (){return its_LPF_Points;}

	// other
	void print();
	void print(std::ofstream &  PS_DetailsFile);

private:
	vector < LB_struct > its_LB_Points;		// active supporting lines (parallel to its_LPF_Lines)

	vector < Vec2 > its_LPF_Points ;		// vertices of the LPF
	vector < int > its_LPF_Points_line1;	// index of the first line through each vertex
	vector < int > its_LPF_Points_line2;	// index of the second line through each vertex

	vector < Line2 > its_LPF_Lines;
	vector < int > itsLines_points;			// number of vertices on each line

};

#endif
