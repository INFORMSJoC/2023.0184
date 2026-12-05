// List of the active beamlets of one beam angle (index and (x, y) position,
// as read from its BEAMINFO file), with a sort into row-major order
// (top row first, left to right) used to build Sector::itsMatBeam.

#ifndef BEAMLIST_H
#define BEAMLIST_H

#include <vector>
#include <algorithm>    		/* Needed for std::sort */

#include "BeamletSorter.h"

class BeamList
{
public:

	// constructive methods
	BeamList(void);
	~BeamList(void);

	// Get methods
	const 	int 		get_itsBeamList_size() const {return(int(myBeamList.size()));}
	const 	double 		get_itsBeamCoordX(int i)  {return(myBeamList[i].get_itsCoordX());}
	const 	double 		get_itsBeamCoordY(int i)  {return(myBeamList[i].get_itsCoordY());}
			Beamlet 	get_beamlet(int i) {return(myBeamList[i]);}

	// add a beamlet; sort by row (decreasing y) then column (increasing x)
	void add_beamlet(int index, double coordX, double coordY) {myBeamList.push_back(Beamlet(index, coordX, coordY));}
	void beamlet_sort () {std::sort(myBeamList.begin(), myBeamList.end(), beamSorter);}

private:
	std::vector <Beamlet> 	myBeamList;		// list of active beamlets
	BeamletSorter 			beamSorter;		// comparison used by beamlet_sort
};

#endif
