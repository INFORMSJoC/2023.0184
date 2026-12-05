#include "Aperture.h"

// Empty aperture: unset indices are -1, reduced cost +infinity. m (number of MLC rows) is not used.
Aperture::Aperture(int m)
{
	itsSec = (-1) ;
	itsIterGen = (-1);
	itsIndex = (-1);
	itsObj = std::numeric_limits<double>::infinity();
	itsIntensity = (-1);

}

Aperture::~Aperture()
{
}

// Print the aperture's indices and reduced cost.
void Aperture::present_aperture()
{
	std::cout << "\t \t \t Aperture itsIndex = " << itsIndex  << "\t itsSec = "
			<< itsSec  << "\t itsObj = "  << itsObj << std:: endl;
	std::cout << " \t \t \t itsIterGen = " << itsIterGen
				<< "\n" ;

	std::cout << std::endl;
}

void Aperture::present_aperture(std::ofstream & BCG_DetailsFile)
{
	BCG_DetailsFile << "\t \t \t Aperture itsIndex = " << itsIndex  << "\t itsSec = "
			<< itsSec  << "\n \t itsObj = "  << itsObj
				<<  "\t itsIntensity = " << itsIntensity
				 << "\n \t itsIterGen = " << itsIterGen
				<< "\n" ;

	BCG_DetailsFile << "\n";
}

// Print the leaf positions (sector, left leaf, right leaf) of every MLC row.
void Aperture::present_path()
{
	for (int m = 0; m < itsPath.size(); m++)
	{
		printf("\t\t\t m = %d : ", m);
		printf("(%3d, %2d,%2d) \t",
				itsPath[m].get_itsRef(),
				itsPath[m].get_trailing(),
				itsPath[m].get_leading());
		printf("\n");
	}
}

void Aperture::present_path(std::ofstream & BCG_DetailsFile)
{
	for (int m = 0; m < itsPath.size(); m++)
	{
		BCG_DetailsFile << "m = " <<  m << " : ";
		BCG_DetailsFile << "(" << itsPath[m].get_itsRef() << ", "
						<< itsPath[m].get_trailing() << ", "
						<< itsPath[m].get_leading() << " ) \n";

	}
}

// Draw the aperture: '|' for blocked columns, ' ' for open beamlets, one line per row.
void Aperture::present_path_shape(int nbCols)
{
	for (int m = 0; m < itsPath.size(); m++)
	{
		printf("\t\t\t");

		for (int c = 0; c <= nbCols+1 ; c++)
		{
			if (c <= itsPath[m].get_trailing() || c >= itsPath[m].get_leading())
				printf("|");
			else
				printf(" ");
		}

		printf("\n");
	}
}

void Aperture::present_path_shape(int nbCols, std::ofstream & BCG_DetailsFile)
{
	for (int m = 0; m < itsPath.size(); m++)
	{
		for (int c = 0; c < nbCols ; c++)
		{
			if (c <= itsPath[m].get_trailing() || c >= itsPath[m].get_leading())
				BCG_DetailsFile << "|";
			else
				BCG_DetailsFile << " ";
		}

		BCG_DetailsFile << "\n";
	}
}

// Dose of the aperture at unit intensity to all voxels: sum of the columns of
// the sector's full D for the open beamlets (columns t+1 .. l-1 of each row).
void Aperture::calcul_itsVoxelEffect_Total(Sector & itsSector )
{
	DoseMatrix * pDoseDepos_Total;
	pDoseDepos_Total = itsSector.get_pDoseDeposTotal();

	vector < vector <Beamlet> > itsMatBeam = itsSector.get_MatBeam();
	int beamId;

	itsVoxelEffect = SpDoubleVec(pDoseDepos_Total->rows());
	itsVoxelEffect.setZero();

	for (int beamRowIdx = 0; beamRowIdx < itsPath.size(); beamRowIdx++)
	{
		for (int beamColIdx = itsPath[beamRowIdx].get_trailing() + 1; beamColIdx < itsPath[beamRowIdx].get_leading(); beamColIdx++ )
		{

			beamId =  itsMatBeam[beamRowIdx][beamColIdx - 1].get_itsIndex() - 1;

			itsVoxelEffect = itsVoxelEffect + pDoseDepos_Total->col(beamId);
		}
	}

}
