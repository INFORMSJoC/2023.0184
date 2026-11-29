// Leaf positions (t, l) of one MLC row together with a reference r:
// the open beamlets are the 1-based grid columns t+1 .. l-1. In
// Aperture::itsPath (one Position per row) r is the beam angle h.

#ifndef POSITION_H
#define POSITION_H

class Position
{
	unsigned short int itsRef;					// reference (beam angle h in apertures)
	unsigned short int itsTrailingPosition;		// t: last closed column on the left
	unsigned short int itsLeadingPosition;		// l: first closed column on the right

public:
	Position();
	Position(int r, int t, int l);
	~Position(void);

	unsigned short int get_itsRef(){return  itsRef;}
	unsigned short int get_trailing(){return  itsTrailingPosition;}
	unsigned short int get_leading(){return  itsLeadingPosition;}


};

#endif
