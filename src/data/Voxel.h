// One voxel of a structure: its 1-based CORT voxel index, its (x, y, z) grid
// position and whether it lies on the border of that structure.

#ifndef VOXEL_H
#define VOXEL_H

class Voxel
{
public:
	Voxel();
	Voxel(int index);
	Voxel(int index, int X, int Y, int Z);
	~Voxel();

	//GET methods
	int get_VoxelIndex() const { return(itsIndex); }
	int get_VoxelX() const { return(itsX); }
	int get_VoxelY() const { return(itsY); }
	int get_VoxelZ() const { return(itsZ); }

	//Set Methods
	void set_isBorder(short int _v){isBorder = _v;}

private:
	int itsIndex;			// 1-based voxel index in the CORT grid
	int itsX;
	int itsY;
	int itsZ;
	short int isBorder;		// -1: not determined; 0: interior; 1: border of the structure

};

#endif
