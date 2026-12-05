#include "Facet.h"

// Creates an active facet with nbPlans end plans and an nbObj_s-dimensional
// weight vector; the gap is initialised to a large value.
Facet::Facet(int iD, int nbPlans, int nbObj_s)
{
	facetID = iD;
	isAnalyzed_intersect = 0;
	isAnalyzed_insertLB = 0;
	isAnalyzed_findClose = 0;

	itsPlans.resize(nbPlans);
	itsWeight.resize(nbObj_s);
	itsActWeight.resize(nbObj_s);

	itsGap = 99999999999;
	isActive = 1;
}

Facet::Facet(void)
{
	facetID = 99999;
	isAnalyzed_intersect = 0;
	isAnalyzed_insertLB = 0;
	isAnalyzed_findClose = 0;
	itsGap = 99999999999;
	isActive = 1;
}

Facet::~Facet(void)
{
}
