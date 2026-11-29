// Voxel prices passed from the restricted master problem to the aperture
// pricing problem: for each (representative) voxel, the derivative of the
// penalty objective with respect to its dose (CG-FW / CG-BCG) or the LP dual
// (CPLEX RMP); voxelDuals_dense_s holds the same per structure for PCG.

#ifndef DUALVALUES_H
#define DUALVALUES_H

#include <vector>			/* Need for vector */
using std::vector;

#include <fstream>
#include <iostream>

#include "EigenTypes.h"

class DualValues
{
public:

	// constructive methods
	DualValues(void);
	~DualValues(void);

	// Accessors
	void set_voxelDuals(RowVector_double _v){ voxelDuals = _v;}
	void set_voxelDuals_dense(ColVector_double _v){ voxelDuals_dense = _v;}
	void set_voxelDuals(int i, double _v){ voxelDuals(i) = _v;}
	void set_voxelDuals_dense(int i, double _v){ voxelDuals_dense(i) = _v;}
	void set_voxelDuals_dense_s(int i, ColVector_double _v){ voxelDuals_dense_s[i] = _v;}


	double 				get_voxelDuals(int i){ return voxelDuals(i);}
	double 				get_voxelDuals_dense(int i){ return voxelDuals_dense(i);}
	RowVector_double & 	get_voxelDuals(){ return voxelDuals;}
	ColVector_double & 	get_voxelDuals_dense(){ return voxelDuals_dense;}
	int  	get_voxelDuals_dense_size(){ return voxelDuals_dense.size();}


	ColVector_double get_voxelDuals_dense_s(int i){ return voxelDuals_dense_s[i];}

	// resize
	void resize_voxelDuals_dense(int newSize){voxelDuals_dense.resize(newSize);}
	void resize_voxelDuals_dense_s(int nbObj){voxelDuals_dense_s.resize(nbObj);}
	void resize_voxelDuals_dense_s(int i, int v){voxelDuals_dense_s[i].resize(v);}

	// setzero
	void setZero_voxelDuals(){voxelDuals.setZero();}
	void setZero_voxelDuals_dense(){voxelDuals_dense.setZero();}
	void setZero_voxelDuals_dense_s(int i){voxelDuals_dense_s[i].setZero();}




private:
	RowVector_double voxelDuals;				// price of voxel j
	ColVector_double voxelDuals_dense;			// price of voxel j (representative voxels)
	vector < ColVector_double > voxelDuals_dense_s;			// price of voxel j per structure
};

#endif
