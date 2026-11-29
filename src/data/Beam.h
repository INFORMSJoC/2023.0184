// Common beamlet grid shared by all beam angles: bounding box of the beamlet
// (x, y) positions read from the CORT BEAMINFO files, grid spacing, number of
// rows and columns, and the y (row) / x (column) coordinate of each grid line.
// Sector::itsMatBeam maps each beam angle's active beamlets onto this grid.

#ifndef BEAM_H
#define BEAM_H

#include <vector>

#include "Beamlet.h"

class Beam
{
public:

	// constructive methods
	Beam(void);
	~Beam(void);

	// SET methods
	void set_itsXMax(double XMax){itsXMax = XMax;}
	void set_itsXMin(double XMin){itsXMin = XMin;}
	void set_itsYMax(double YMax){itsYMax = YMax;}
	void set_itsYMin(double YMin){itsYMin = YMin;}

	// GET methods
	double get_itsXMax(){return(itsXMax);}
	double get_itsXMin(){return(itsXMin);}
	double get_itsYMax(){return(itsYMax);}
	double get_itsYMin(){return(itsYMin);}

	double get_BeamletDeltaD(void) const { return itsBeamletDeltaD; }

	const int get_itsNbRow() const {return(itsNbRow);}
	const int get_itsNbCol() const {return(itsNbCol);}

	std::vector <double> & get_row_coord(){return(row_coord);}
	std::vector <double> & get_col_coord(){return(col_coord);}

	// SET methods
	void  set_BeamletDeltaD(double deltaD) { itsBeamletDeltaD = deltaD; }
	void  update_coord(void);	// fill row_coord / col_coord from the bounding box and spacing
	void  updateBeamParam (); 	// compute nb of rows/cols of the grid

private:
	double 	itsXMax;				// maximum x (column) scale
	double 	itsXMin;				// minimum x (column) scale
	double 	itsYMax;				// maximum y (row) scale
	double 	itsYMin;				// minimum y (row) scale
	int 	itsNbRow;				// nb row
	int 	itsNbCol;				// nb columns
	double 	itsBeamletDeltaD;		// beamlet grid spacing (read from the case configuration file)

	std::vector <double> row_coord, col_coord;		// y coordinate of each grid row (top to bottom) and x coordinate of each grid column
};

#endif
