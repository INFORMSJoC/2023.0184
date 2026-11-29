// One beam angle of the IMRT plan. "Sector" (index h) is the name used throughout the code
// for a beam angle (gantry angle at couch 0); it holds:
//   gantry/couch angle;
//   active beamlets and their layout on the common beamlet grid
//   (itsMatBeam, itsRowActive), used by the pricing to build apertures;
//   dose-influence matrix D of the angle (sparse, with and without
//   zero-weight voxels) and its dense restriction to the sampled voxels.

#ifndef SECTOR_H
#define SECTOR_H

#include <iostream>			/* Need for printf */
#include <fstream>				/* Needed for ofstream and writing to files */
#include "wallTime.h"			/* Needed for time containing */

#include "Beam.h"
#include "BeamList.h"
#include "EigenTypes.h"
#include <vector>
using std::vector;

class Sector
{
public:

	// Constructive
	Sector();
	Sector(unsigned short int Index);
	~Sector();
	void deletePointers();

	// Set methods
	void set_itsGantryAngle(unsigned short int GantryAngle) { itsGantryAngle = GantryAngle; }
	void set_itsCouchAngle(unsigned short int CouchAngle) { itsCouchAngle = CouchAngle; }

	void set_itsNbBeamlets(unsigned short int nbBeamlets) { itsNbBeamlets = nbBeamlets; }
	void set_itsNonZeroDoseDepos(unsigned long int nonZeroDoseDepos) { itsNonZeroDoseDepos = nonZeroDoseDepos; }
	void set_itsNonZeroDoseDeposTotal(unsigned long int nonZeroDoseDeposTotal) { itsNonZeroDoseDeposTotal = nonZeroDoseDeposTotal; }





	// Get Methods
	const unsigned short int			get_itsGantryAngle() const { return(itsGantryAngle); }
	const unsigned short int 			get_itsCouchAngle() const { return(itsCouchAngle); }


	const unsigned short int 			get_itsNbBeamlets() const { return(itsNbBeamlets); }
	const vector <unsigned short int> 	get_itsNbBeamCols() const { return(itsNbBeamCols); }
	const unsigned short int 			get_itsNbBeamCols(int i) const { return(itsNbBeamCols[i]); }
	const unsigned long int 			get_itsNonZeroDoseDeposTotal() const { return(itsNonZeroDoseDeposTotal); }
	const int 							get_MatBeam(int m, int i) {return(itsMatBeam[m][i].get_itsIndex());}
	vector < vector <Beamlet> > &		get_MatBeam() {return itsMatBeam;}


		  bool 							get_itsRowActive(int m) {return(itsRowActive[m]);}

	// D matrices: pDoseDepos (voxels of weighted structures), pDoseDeposTotal (all voxels),
	// pDoseDepos_dense (sampled voxels x beamlets, used by the master problem and pricing)
	BeamList & 			get_itsBeamlist(){return(itsBeamList);}

	DoseMatrix ** 	get_pointerTopDoseDepos() { return(&pDoseDepos); }
	DoseMatrix * 	get_pDoseDepos() { return(pDoseDepos); }
	densMatrix_double * 	get_pDoseDepos_dense() { return(pDoseDepos_dense); }
	DoseMatrix ** 	get_pointerTopDoseDeposTotal() { return(&pDoseDeposTotal); }
	DoseMatrix * 	get_pDoseDeposTotal() { return(pDoseDeposTotal); }






	// Place the active beamlets on the common grid (row_coord, col_coord): fills
	// itsMatBeam (beamlet index or -1 per grid cell) and itsRowActive
	void fill_itsMatBeam(vector <double> &, vector <double> &);

	// Sort the active beamlets row-major and count active rows / beamlets per row
	void calcul_nbRowColBeamletMat();

	// nb of non-zeros of pDoseDepos
	void update_itsNonZeroDoseDepos(){ set_itsNonZeroDoseDepos( (*pDoseDepos).nonZeros() ) ; }


	// Build pDoseDepos_dense: rows of D for the nbVoxelAgg sampled voxels
	void update_pDoseDepos_dense(int nbVoxelAgg, SpIntVec & voxelOriginRepresentative_Int_j);

protected:

	/* sector info. */
	unsigned short int itsIndex;				// this sector : index int
	unsigned short int itsGantryAngle;			// this sector : gantry angle int
	unsigned short int itsCouchAngle;			// this sector : couch angle int


	/* beam info. */
	unsigned short int itsNbBeamlets;			// this sector : number of active beamlet int
	unsigned short int itsNbBeamRows;			// this sector : number of rows containing active beamlets
	vector <unsigned short int> itsNbBeamCols;	// this sector : number of active beamlets in each such row

	BeamList itsBeamList;						// active beamlet list in a vector
	vector < vector <Beamlet> > itsMatBeam;		// Beam matrix including active and inactive
	vector < bool > itsRowActive;				// per grid row: true if the row has at least one active beamlet

	/* D info */
	unsigned long int itsNonZeroDoseDepos;		// number of non zero elemens in D matrix of this sector
	unsigned long int itsNonZeroDoseDeposTotal;	// number of non zero elemens in the full D matrix (from BEAMINFO)



	DoseMatrix *pDoseDepos;						// D matrix in the current sector excluding body tissue
	DoseMatrix *pDoseDeposTotal;				// D matrix in the current sector including all tissues

	densMatrix_double *pDoseDepos_dense;		// D restricted to the sampled voxels (rows) x beamlets



};

#endif
