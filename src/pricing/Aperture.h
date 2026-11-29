// One aperture (column of the master problem) for beam angle itsSec: the
// left/right leaf positions in every MLC row (itsPath), the reduced cost found
// by the pricing (total, per structure and per objective), and the dose it
// delivers per unit intensity to the sampled voxels (itsVoxelEffect_dense)
// or to all voxels (itsVoxelEffect).

#ifndef APERTURE_H
#define APERTURE_H

#include <iostream>			/* Need for printf */
#include <vector>			/* Need for vector */
using std::vector;
#include <limits>			/* Need for infinity */
#include <fstream>

#include "Sector.h"
#include "Position.h"
#include "EigenTypes.h"			/* Definition of eigen vectors and matrices */

class Aperture
{
public:

	// constructor
	Aperture(int m);
	~Aperture();

	// Set Methods
	void set_itsIndex(int index) { itsIndex = index; }
	void set_itsObj(double _Obj) { itsObj = _Obj; }
	void set_itsIntensity(double intensity) { itsIntensity = intensity; }
	void set_path( vector < Position > path){itsPath = path;}
	void set_itsSec(int sec) { itsSec = sec; }
	void set_itsIterGen(short int _v){itsIterGen = _v;}
	void set_itsVoxelEffect_dense(ColVector_double _v){itsVoxelEffect_dense = _v;}
	void set_itsObj_s(vector < double > _v ) {itsObj_s = _v;}
	void set_itsObj_o(vector < double > _v ) {itsObj_o = _v;}

	// accessors
	const int 		get_itsIndex (){return itsIndex;}
	const double 	get_itsObj (){return itsObj;}
	const double 	get_itsIntensity() const { return itsIntensity; }

	Position  				get_itsPath (int m){return(itsPath[m]);}
	vector <Position>   	get_itsPath (){return(itsPath);}



	vector <double >  				get_itsObj_s() {return itsObj_s ;}
	double 			  				get_itsObj_s(int i) {return itsObj_s[i] ;}

	vector <double >  				get_itsObj_o() {return itsObj_o ;}
	double 			  				get_itsObj_o(int i) {return itsObj_o[i] ;}



	int 					get_itsSec (){return(itsSec);}
	Position  & 			get_pointer_itsPath (int m){return(itsPath[m]);}
	vector <Position>   & get_pointer_itsPath (){return(itsPath);}

	SpDoubleVec  get_itsVoxelEffect (){return(itsVoxelEffect);}

	ColVector_double  get_tsVoxelEffect_dense (){return(itsVoxelEffect_dense);}


	// print the aperture / leaf positions / aperture shape to stdout or a log file
	void present_path();
	void present_aperture();
	void present_path_shape(int nbCols);

	void present_path(std::ofstream & BCG_DetailsFile);
	void present_aperture(std::ofstream & BCG_DetailsFile);
	void present_path_shape(int nbCols, std::ofstream & BCG_DetailsFile);

	// dose of the aperture (unit intensity) to all voxels, from the full D of the sector
	void calcul_itsVoxelEffect_Total( Sector & itsSector );

protected:
	int itsIndex;			// 1-based position of the aperture in the vector it was generated into
	double itsObj;			// reduced cost of the aperture obtained in the pricing
	vector < double > itsObj_s;			// reduced-cost contribution of each structure obtained in the pricing
	vector < double > itsObj_o;			// reduced-cost contribution of each objective obtained in the pricing

	double itsIntensity;	// intensity (weight x_k) of the aperture; set only by the CPLEX baseline
	short int itsIterGen;	// iteration in which the aperture was generated
	int itsSec;							// the beam angle (sector)

	vector < Position > itsPath;						// for each MLC row m: (h, t, l) = (sector, left leaf, right leaf)

	SpDoubleVec				itsVoxelEffect;				// dose of the aperture (unit intensity) to all voxels
	ColVector_double			itsVoxelEffect_dense;				// dose of the aperture (unit intensity) to the sampled voxels

};

#endif
