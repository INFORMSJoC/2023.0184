#include "outMat.h"

outMat::outMat(const double *thelist, std::size_t ncols, std::size_t mrows, const std::string & name)
	: myname(name), myncols(int(ncols)), mymrows(int(mrows))
{
	mylist.assign(thelist, thelist + ncols * mrows);
}
