// A dose-volume (DVH) criterion of one structure: the fraction of its voxels
// receiving more (or less) than a given dose, compared with a desired fraction.
// Used only to evaluate and report the DVH statistics of a plan; it is not
// part of the optimization model.

#ifndef DVHOBJ_H
#define DVHOBJ_H

#include <iostream>			/* Need for printf */
#include <fstream>

class DVHobj
{
	int itsTissue;
	bool itsOverLower; // 0: over; 1: lower
	double itsDose;				// dose threshold
	double itsDesireFrac;		// desired fraction of voxels (percent)
	double itsDesireFracFinal;	// desired fraction used in evaluateFinal()
	double itsActFrac;			// fraction achieved by the plan (percent)


public:
	DVHobj(int tissue, bool OL, double dose, double desireFrac, double desireFracFinal);
	DVHobj(void);
	~DVHobj(void);


	// Accessors
	void set_itsActFrac(double v) { itsActFrac = v; }
	void add_itsActFrac(double v) { itsActFrac += v; }


	int  get_itsTissue(){return itsTissue;}
	bool get_itsOverLower(){return itsOverLower;}

	double get_itsActFrac(){return itsActFrac;}


	double calcul_diff();
	void print();
	void print(std::ofstream & BCG_DetailsFile);
	bool evaluateFinal();

};

#endif
