// A group of voxels of one structure represented by a single voxel in the
// optimization model (voxel sampling, Appendix F; built in
// BCG::sampleVoxels). The representative is the member voxel closest
// to the group's average dose-deposition row.

#ifndef VOXELAGGREGATE_H
#define VOXELAGGREGATE_H

#include <vector>
#include "EigenTypes.h"
#include "MyData.h"

class VoxelAggregate
{
public:

	// constructor
	VoxelAggregate();
	VoxelAggregate(int index, int originIndex, int GrandDoseDepos_maxCol, int organ);
	VoxelAggregate(int index, int originIndex, int organ);

	~VoxelAggregate(void);

	// Accessors
	const int get_itsIndex() const {return itsIndex;}
	const int get_nbitsVoxels() const { return itsVoxels.size();}
	const int get_itsOriginIndex() const { return itsOriginIndex;}
	const int get_itsOrgan() const { return itsOrgan;}
	std::vector < int >  & get_itsVoxels(){return itsVoxels;}

	int get_itsVoxel(int i){return itsVoxels[i];}
	double get_itsDisAvg(int i) { return itsDisAvg[i];}

	// ADD method
	void add_VoxelIndex(int v) {itsVoxels.push_back(v); }
	void add_itsDisAvg(double v) {itsDisAvg.push_back(v); }

	// SET methods
	void set_itsIndex(int v){itsIndex = v;}

	void set_itsVoxels(int i, int v){itsVoxels[i] = v;}
	void set_itsDisAvg(int i, double v) { itsDisAvg[i] = v;}

	// Selects the representative voxel (see .cpp)
	int determine_leader(MyData & myData);

	// public feature
	SpDoubleVec itsAverage;		// average dose-deposition row of the member voxels

private:

	int itsIndex;					// group number (from 1)
	int itsOrgan;					// structure index

	int itsOriginIndex;				// voxel index of the representative

	vector < int > itsVoxels;		// member voxel indices
	vector < double > itsDisAvg;	// squared distance of each member to itsAverage

};

#endif
