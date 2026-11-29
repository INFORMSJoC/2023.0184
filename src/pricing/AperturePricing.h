// Pricing subproblem of the column generation (paper Eq. (6), Romeijn et al.
// 2005): for one beam angle, given the voxel dual values (gradient of the
// objective) from the master problem, find the aperture with the most negative
// reduced cost. Each MLC row is solved independently as a minimum-sum run of
// consecutive beamlets.

#ifndef APERTUREPRICING_H
#define APERTUREPRICING_H

#include "MyData.h"
#include "DualValues.h"
#include "Aperture.h"

class AperturePricing
{
public:

	// constructive methods
	AperturePricing(void);
	AperturePricing(MyData & myData);
	~AperturePricing(void);

	// price one aperture for beam angle h and append it to newApertures
	void priceAperture(MyData & myData, int h, DualValues & dualValues, int nbIteration, vector <Aperture> & newApertures, int nbThreadds, int id, double & timeGrad);
	// single-objective pricing: aperture with minimum reduced cost
	unsigned short int generateAperture(MyData & myData, int h, vector <Aperture> & newApertures, 	double & bestObj, DualValues & dualValues, int nbIteration, int threadId, double &  timeGradient);
	// same aperture, also recording the reduced cost per structure and per objective (used by PCG)
	unsigned short int generateAperture_perObjective(MyData & myData, int h, vector <Aperture> & newApertures, 	double & bestObj, DualValues & dualValues, int nbIteration, int threadId, double &  timeGradient);
};

#endif
