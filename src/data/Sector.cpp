#include "Sector.h"

Sector::Sector()
{
	pDoseDepos = NULL;
	pDoseDeposTotal = NULL;

	pDoseDepos_dense = NULL;

}

Sector::Sector(unsigned short int Index)
{
	pDoseDepos = NULL;
	pDoseDeposTotal = NULL;

	pDoseDepos_dense = NULL;


	itsIndex = Index;
}

Sector::~Sector()
{
}

// Free the dose matrices owned by this sector (called from MyData::delete_pointers).
void Sector::deletePointers()
{
	delete pDoseDepos;
	delete pDoseDepos_dense;

	delete pDoseDeposTotal;
}

// Map the (sorted) active beamlets onto the common grid given by the row and
// column coordinates of Beam; requires calcul_nbRowColBeamletMat to have sorted itsBeamList.
void Sector::fill_itsMatBeam(vector <double> & row_coord, vector <double> & col_coord)
{
	/* In this function, we fill matrix matBeam.
		this matrix is content of all active and inactive beamlets in the form of
		(row, col).
		if the beamlet index at (row, col) is -1 the position is inactive in this sector,
		otherwise it is the (1-based) index of the beamlet. */

	int k = 0;
	bool flagActiveRow;

	itsRowActive.resize(row_coord.size());

	itsMatBeam.resize(row_coord.size());

	for (int i = 0; i < row_coord.size(); i ++)  	{
		itsMatBeam[i].resize(col_coord.size());
		flagActiveRow = 0;
		for (int j = 0 ; j < col_coord.size(); j++)	   {

			if (k < itsBeamList.get_itsBeamList_size() &&
				itsBeamList.get_itsBeamCoordX(k) == col_coord[j] && itsBeamList.get_itsBeamCoordY(k) == row_coord[i])	{
				itsMatBeam[i][j] = itsBeamList.get_beamlet(k);

				flagActiveRow = 1;
				k++;
			}
			else
				itsMatBeam[i][j] = Beamlet((-1),col_coord[j], row_coord[i]);
		}

		/* To know a row in the sector is active or not.
		Non-active means no beamlet could be open in this row.
		Active means at least one beamlet can be open.
		*/
		if (flagActiveRow == 1)
			itsRowActive[i] = 1;
		else
			itsRowActive[i] = 0;

	}
}

// Sort the active beamlets row-major and count the rows and the beamlets per row.
void Sector::calcul_nbRowColBeamletMat()
{
	/* regarding active beamlets in the current sector calculate nb of rows and
	also nb cols at each row.
	*/

	/* sorting the beamlist based on Y first and then X */
	itsBeamList.beamlet_sort();

	itsNbBeamRows = 1;
	itsNbBeamCols.push_back(1);

	/* a change of y between two consecutive beamlets starts a new row;
	otherwise the beamlet is one more column of the current row */

	for (int beamIndex = 1; beamIndex < itsBeamList.get_itsBeamList_size(); beamIndex++)	{
		if (itsBeamList.get_itsBeamCoordY(beamIndex - 1) != itsBeamList.get_itsBeamCoordY(beamIndex)) 	{ // new row
			itsNbBeamRows ++ ;
			itsNbBeamCols.push_back(1);
		}
		else	// the same row
			itsNbBeamCols[itsNbBeamRows - 1] ++;

	}
}

// Dense D of the sampled voxels: row (k-1) is the row of D of the voxel whose
// entry in voxelOriginRepresentative_Int_j is k (sampled voxel k, 1-based).
void Sector::update_pDoseDepos_dense(int nbVoxelAgg, SpIntVec & voxelOriginRepresentative_Int_j)
{

	pDoseDepos_dense = new densMatrix_double(nbVoxelAgg, itsNbBeamlets);
	pDoseDepos_dense->setZero();

	DoseMatrixRoWMajor	pDoseDepos_rowMajor(*pDoseDepos);

	for (SpIntVec::InnerIterator it(voxelOriginRepresentative_Int_j); it; ++it)
	{
		int voxIdx = it.index();
		int denseIdx = it.value() - 1;

		pDoseDepos_dense->row(denseIdx) = RowVector_double(pDoseDepos_rowMajor.row(voxIdx));

	}

}
