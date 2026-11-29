#include "Voxel.h"

Voxel::Voxel()
{
}

Voxel::Voxel(int index)
{
	itsIndex = index;
	isBorder = -1;
}

Voxel::Voxel(int index, int X, int Y, int Z)
{
	itsIndex = index;
	itsX = X;
	itsY = Y;
	itsZ = Z;
	isBorder = -1;
}

Voxel::~Voxel()
{
}
