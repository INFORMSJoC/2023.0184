// Comparison function for std::sort:
//   BeamletSorter: row-major order of beamlets (decreasing y, then increasing x),
//                  used by BeamList::beamlet_sort.

#ifndef BeamletSorter_H
#define BeamletSorter_H

#include"Beamlet.h"

// to compare the row of two beamlet in sorting the beamlets in BeamList
struct BeamletSorter{
	bool operator()( const Beamlet & s1, const Beamlet & s2)
	{
	if (s1.get_itsCoordY() != s2.get_itsCoordY())
		return s1.get_itsCoordY() > s2.get_itsCoordY();

	return s1.get_itsCoordX() < s2.get_itsCoordX();
	}
};

#endif
