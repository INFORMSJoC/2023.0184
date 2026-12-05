#include "Position.h"

Position::Position()
{
}

Position::Position(int r, int t, int l)
{
	itsRef = r;
	itsTrailingPosition = t;
	itsLeadingPosition = l;
}

Position::~Position(void)
{
}
