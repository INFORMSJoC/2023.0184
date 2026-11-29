// A pair of integers, used for the two plans spanning a facet of the Pareto front (PCGSolver).

#ifndef TWOINT_H
#define TWOINT_H

#include <iostream>			/* Need for printf */

class TwoInt
{
	int v1;
	int v2;

public:
	TwoInt(int _v1, int _v2);
	TwoInt(void);
	~TwoInt(void);

	int getV1(){return v1;}
	int getV2(){return v2;}

	void setV1(int i) { v1 = i;}


	int get_nbInts() {return 2;}

	void print();
};

#endif
