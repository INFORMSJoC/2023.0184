// One beamlet (bixel) of a beam angle: its 1-based index (column of the
// dose matrix D of that angle, or -1 for an inactive grid position in
// Sector::itsMatBeam) and its (x, y) position in the beam's eye view.

#ifndef BEAMLET_H
#define BEAMLET_H

#include <iostream>

class Beamlet
{
public:

	// Constructive methods
	Beamlet();
	Beamlet(int Index, double CoordX, double CoordY);
	~Beamlet();

	// SET methods
	void set_itsIndex(int Index) { itsIndex = Index; }

	// GET methods
	const int 		get_itsIndex(){return(itsIndex);}
	const double 	get_itsCoordX() const{return(itsCoordX);}
	const double 	get_itsCoordY() const{return(itsCoordY);}

private:
	int itsIndex;		// 1-based beamlet index; -1: inactive grid position
	double itsCoordX;	// x (column direction)
	double itsCoordY;	// y (row direction)

};

#endif
