#ifndef OUTMAT_H
#define OUTMAT_H

// One dense numeric variable read from a MATLAB .mat file (column-major).
// Filled by MyData::readMat (MatFileReader.cpp), which uses the open-source
// matio library. The original 2019-2023 code used the MATLAB MAT-file API
// (mat.h / libmat); both give identical values for the CORT files.

#include <string>
#include <vector>
#include <cstddef>

class outMat
{
public:
	outMat() : myncols(0), mymrows(0) {}
	outMat(const double *thelist, std::size_t ncols, std::size_t mrows, const std::string & name);

	std::string myname;          // variable name in the .mat file
	int myncols;                 // number of columns
	int mymrows;                 // number of rows
	std::vector <double> mylist; // values, column-major (MATLAB order)
};

#endif
