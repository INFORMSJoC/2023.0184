// Per-voxel structure membership (MyData::itsVoxelInTissue, indexed by voxel
// index - 1): all structures containing the voxel, the target and the healthy
// structure it is assigned to (a voxel can be in several overlapping
// structures), border flags, and the voxel-sampling bookkeeping used by BCG.

#ifndef VOXELINTISSUE_H
#define VOXELINTISSUE_H

#include <vector>

class VoxelInTissue
{
public:
	VoxelInTissue(void);
	~VoxelInTissue(void);

	//Set methods
	void set_itsId(int i) {itsId = i;}
	void plus_itsNbTissue() {itsNbTissue++;}
	void push_itsTissue(int i){itsTissue.push_back(i);}
	void push_itsBorderInTissue(int i){itsBorderInTissue.push_back(i);}
	void set_itsBorderInTissue(int v, int i){itsBorderInTissue[v] = i;}
	void push_itsOrder(int i){itsOrder.push_back(i);}
	void set_itsTumorTissue(int _v){itsTumorTissue = _v;}
	void set_itsNormalTissue(int _v){itsNormalTissue = _v;}
	void set_itsX(short int _v){itsX = _v;}
	void set_itsY(short int _v){itsY = _v;}
	void set_itsZ(short int _v){itsZ = _v;}
	void set_isNormalBorder(short int _v){isNormalBorder = _v;}
	void set_isTumorInterior(short int _v){isTumorInterior = _v;}

	void set_itsTumorOverWeight(double _v) {itsTumorOverWeight = _v;}



	void add_itsAggGroups(int v){ itsAggGroups.push_back(v);}

	void add_its_Dist_to_Avg(double v){its_Dist_to_Avg.push_back(v);}
	void set_its_Dist_to_Avg(int i, double v){ its_Dist_to_Avg[i] = v;}

	//Get methods
	int get_itsId(){return(itsId);}
	int get_nbTisuue(){return(itsNbTissue);}
	int get_tissue(int i){return(itsTissue[i]);}
	std::vector <int> get_tissue(){return(itsTissue);}

	int get_itsTumorTissue(){return itsTumorTissue;}
	int get_itsNormalTissue(){return itsNormalTissue;}
	short int get_itsX() {return itsX;}
	short int get_itsY() {return itsY;}
	short int get_itsZ() {return itsZ;}

	double get_itsTumorOverWeight(){return itsTumorOverWeight;}



	std::vector < double > get_its_Dist_to_Avg(){return its_Dist_to_Avg;}
	double get_its_Dist_to_Avg(int i){return its_Dist_to_Avg[i];}

	int get_itsAggGroups(int i){return itsAggGroups[i];}
	std::vector < int > & get_itsAggGroups(){return itsAggGroups;}
	int get_nbGroups(){return itsAggGroups.size();}

	// clear
	void clear_its_Dist_to_Avg(){its_Dist_to_Avg.clear();}
	void clear_itsAggGroups(){itsAggGroups.clear();}

private:
	int itsId;						// id
	short int itsX;					// X coordination
	short int itsY;					// Y coordination
	short int itsZ;					// Z coordination
	int itsNbTissue;				// nb tissues the current voxel is in
	int itsTumorTissue;				// target assigned to the voxel (largest weight, then largest prescription); -1: none
	int itsNormalTissue;			// healthy structure assigned to the voxel (largest weight); -1: none
	std::vector <int> itsTissue;	// the indices of all tisses including the current voxel; e.g., if itsTissue[0] =2 i.e. the current voxel is in tissue 2
	std::vector <int> itsOrder;		// the position of the current voxel in the corresponding tissue's voxel list; e.g. if itsTissue[0] = 2 and itsOrder[0] = 100, the voxel is entry 100 of tissue 2
	std::vector < short int > itsBorderInTissue; // Indicates the current voxel is in the border of tissue or not; -1: N.A;  0: interior; 1: border
	short int isNormalBorder;		// Is this voxel border of any normal tisssue?
	short int isTumorInterior;		// IS this voxel the interior voxel of any tumor tissue?

	double  itsTumorOverWeight;		// initialised to 0; not used otherwise

	std::vector < double > its_Dist_to_Avg;	// per voxel group: squared distance of the voxel's D row to the group mean
	std::vector < int > itsAggGroups;		// indices of the voxel groups (VoxelAggregate) the voxel belongs to
};

#endif
