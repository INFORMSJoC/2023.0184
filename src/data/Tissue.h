// One CORT structure (target or organ at risk), as read from the case
// configuration file and its <name>_VOILIST.mat: voxels, target flag, weight,
// sampling rate, dose thresholds, objective group and DVH evaluation criteria.

#ifndef TISSUE_H
#define TISSUE_H

#include <string>
#include <vector>
using std::vector;

#include "Voxel.h"
#include "TwoDouble.h"
#include "AdjList.h"

class Tissue
{
public:
	/* Constructive */
	Tissue();
	Tissue(unsigned short int index, std::string name);
	~Tissue();

	//SET methods
	void set_itsVoxels(int theitem) { itsVoxels.push_back(Voxel(theitem)); }
	void set_itsVoxels(int theitem, int X, int Y, int Z) { itsVoxels.push_back(Voxel(theitem, X, Y, Z)); }
	void set_itsDoseLowerThreshold(double theitem) { itsDoseLowerThreshold = theitem;}
	void set_itsDoseUpperThresold(double theitem) { itsDoseUpperThresold = theitem;}
	void set_itsTumorFlag(bool theitem) { itsTumorFlag = theitem;}
	void set_itsWeight(double theitem) { itsWeight = theitem;}
	void set_itsPercentage(double theitem) { itsPercentage = theitem;}

	void set_itsAutoWeight_Over(double theitem) { itsAutoWeight_Over = theitem;}
	void set_itsAutoWeight_Lower(double theitem) { itsAutoWeight_Lower = theitem;}

	void set_itsObject(int v) { itsObject = v;}

	//GET methods
	const unsigned short int get_itsIndex() const { return itsIndex; }
	const std::string 		get_itsName() const { return(itsName); }

	const Voxel 			get_itsVoxel(int i) const { return(itsVoxels.at(i)); }
		  vector <Voxel> & 	get_itsVoxel() { return(itsVoxels); }
		  vector <AdjList>& get_itsVoxelsActDose() { return(itsVoxelsActDose); }
	const int 				get_itsNbVoxels() const { return(int(itsVoxels.size()));}
	const double 			get_itsDoseLowerThreshold() const {return itsDoseLowerThreshold;}
	const double 			get_itsDoseUpperThresold() const {return itsDoseUpperThresold;}
	const bool 				get_itsTumorFlag() const {return itsTumorFlag;}
	const double 			get_itsWeight() const { return itsWeight;}
	const double 			get_itsPercentage() const { return itsPercentage;}


	vector <TwoDouble>  &	get_itsDVH_Over() {return itsDVH_Over;}
	vector <TwoDouble>  &	get_itsDVH_Lower() {return itsDVH_Lower;}

	bool operator < (const Tissue& str) const {return (itsWeight > str.itsWeight);}	// sorts by decreasing weight

	// add
	void add_itsDVH_Over(TwoDouble theitem) { itsDVH_Over.push_back(theitem);}
	void add_itsDVH_Lower(TwoDouble theitem) { itsDVH_Lower.push_back(theitem);}

	const int 			get_nbDVH() const { return (itsDVH_Over.size() + itsDVH_Lower.size());}

	const int			get_itsObject() const {return itsObject; }

protected:
	unsigned short int itsIndex;		// tissue index
	bool itsTumorFlag;					// 0: if it is a normal tissue ; 1: if it is tumor
	std::string itsName;				// the name of tissue
	double itsWeight;					// structure weight from the configuration file; voxels whose structures all have weight 0 are left out
	double itsPercentage;				// voxel sampling rate of the structure (fraction of voxels kept)
	double itsDoseLowerThreshold;		// prescription (underdose threshold) of a target, from the configuration file, e.g. 68; -1 for a healthy structure
	double itsDoseUpperThresold;		// overdose threshold, from the configuration file
	vector <Voxel> itsVoxels; 			// list of all voxels in this tissue
	vector <AdjList> itsVoxelsActDose;	// (voxel, dose) pairs filled by BCG for DVH evaluation
	double itsAutoWeight_Over;			// weight * overdose penalty (informational only)
	double itsAutoWeight_Lower;			// weight * underdose penalty, -1 for healthy structures (informational only)

	vector <TwoDouble> itsDVH_Over;		// upper DVH criteria: (dose, volume %, index in MyData::itsDVHObj)
	vector <TwoDouble> itsDVH_Lower;	// lower DVH criteria: (dose, volume %, index in MyData::itsDVHObj)

	int		itsObject;					// objective group (1..nbObjects); 0: not in any objective

};

#endif
