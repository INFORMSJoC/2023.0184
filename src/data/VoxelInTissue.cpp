#include "VoxelInTissue.h"

VoxelInTissue::VoxelInTissue(void)
{
	itsNbTissue = 0;
	itsTumorTissue = -1;
	itsNormalTissue = -1;
	itsX = -1;
	itsY = -1;
	itsZ = -1;
	isNormalBorder = -1;
	isTumorInterior = -1;

	itsTumorOverWeight = 0;



}

VoxelInTissue::~VoxelInTissue(void)
{
}
