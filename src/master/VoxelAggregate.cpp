#include "VoxelAggregate.h"

VoxelAggregate::VoxelAggregate()
{
}

VoxelAggregate::VoxelAggregate(int index, int originIndex, int GrandDoseDepos_maxCol, int organ)
{
	itsIndex = index;
	itsOriginIndex = originIndex;
	itsAverage.resize(GrandDoseDepos_maxCol);
	itsOrgan = organ;
}

VoxelAggregate::VoxelAggregate(int index, int originIndex, int organ)
{
	itsIndex = index;
	itsOriginIndex = originIndex;
	itsOrgan = organ;
}

VoxelAggregate::~VoxelAggregate()
{
}

// Sets the representative (itsOriginIndex) to the member voxel with the smallest
// distance to the group average and returns its index.
int VoxelAggregate::determine_leader(MyData & myData)
{
	int leader;
	double distLederToCentroid = 999999999999999;
	double dist;
	int voxelIdx;

	if (itsVoxels.size() == 1)	{
		itsOriginIndex = itsVoxels[0];
		return itsOriginIndex;
	}

	for ( std::vector <int>::iterator it = itsVoxels.begin(); it != itsVoxels.end(); ++it )		{
		voxelIdx = *it;
		dist = itsDisAvg[it - itsVoxels.begin()];
		if (dist < distLederToCentroid)	{
			distLederToCentroid = dist;
			itsOriginIndex = voxelIdx;
		}
	}

	return itsOriginIndex;
}
