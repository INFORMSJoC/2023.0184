#include "Beam.h"

// Bounding box starts empty (min > max); it is enlarged by MyData::calcul_XYMinMax.
Beam::Beam(void)
{
	itsXMax = -9999;
	itsXMin = 9999;
	itsYMax = -9999;
	itsYMin = 9999;

}

Beam::~Beam(void)
{
}

// Number of grid rows and columns from the bounding box and the spacing.
// Called once after all BEAMINFO files are read.
void Beam::updateBeamParam()
{
	itsNbRow = int ((itsYMax - itsYMin + 1) / itsBeamletDeltaD);
	itsNbCol = int ((itsXMax - itsXMin + 1) / itsBeamletDeltaD);

	std::cout << "itsNbRow = " << itsNbRow << "\t itsNbCol = " << itsNbCol << std::endl;

}

// Coordinates of the grid lines: rows from itsYMax downwards, columns from itsXMin upwards.
void Beam::update_coord(void)
{
	row_coord.resize(itsNbRow);
	col_coord.resize(itsNbCol);

	std::cout << "itsXMin = " << itsXMin <<  "\t itsYMax = " << itsYMax << "\t itsBeamletDeltaD = " << itsBeamletDeltaD << std::endl;

	std::cout << "Y \n ---------" << std::endl;

	for (int temp_index = 0; temp_index < itsNbRow; temp_index ++)
	{
		row_coord[temp_index] = itsYMax - temp_index * itsBeamletDeltaD;
		std::cout << "temp_index = " << temp_index <<  "\t row_coord[temp_index] = " << row_coord[temp_index] << std::endl;
	}

	std::cout << "X \n ---------" << std::endl;

	for (int temp_index = 0; temp_index < itsNbCol; temp_index ++)
	{
		col_coord[temp_index] = itsXMin + temp_index * itsBeamletDeltaD;
		std::cout << "temp_index = " << temp_index <<  "\t col_coord[temp_index] = " << col_coord[temp_index] << std::endl;
	}
}
