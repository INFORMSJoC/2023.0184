#include "MyData.h"
#include <stdexcept>

// Reads the case index and the PCG arguments (strategy, epsilon, phi0, optional
// configuration file) from the command line; the data are read by readMyData_MOCG.
MyData::MyData(int argc, char ** argv) : parameter(argc, argv)
{
	itscaseIdx = atof(argv[2]);

	itsNbMaxTomorVoxels = 0;
	itsNbMaxNormalVoxels = 0;
	itsNbFractions = 0;

	GrandDoseDepos_maxCol = -1;
	GrandDoseDepos_reserve = -1;
	pGrandDoseDepos_Row = NULL;

	its_PS_surf_strategy = atof(argv[7]);
	itsConfigFile = (argc > 11) ? std::string(argv[11]) : std::string();
	itsEpsilon_PS = atof(argv[8]);
	itsPhi_initial_PS = atof(argv[9]);

}

MyData::~MyData()
{
}

// Free the grand dose matrix and the dose matrices of all beam angles.
void 	MyData::delete_pointers()
{
	delete pGrandDoseDepos_Row;

	for (int h = 0; h < itsSector.size(); h++)
	{
		itsSector[h].deletePointers();
	}

}

// Clear the voxel-group memberships and distances of all voxels (voxel sampling).
void 	MyData::clear_AlgParam()
{
	for (vector <VoxelInTissue>::iterator itVoxelInTissue = itsVoxelInTissue.begin(); itVoxelInTissue != itsVoxelInTissue.end(); ++itVoxelInTissue)	{

		itVoxelInTissue -> clear_its_Dist_to_Avg();
		itVoxelInTissue -> clear_itsAggGroups();
	}

}

// Reset the achieved fraction of every DVH criterion.
void 	MyData::clearDVH()
{
	for (int p = 0; p < itsDVHObj.size(); p++)	{

		itsDVHObj[p].set_itsActFrac(0);
	}

}

// Read all data of a CORT case from folder_name: the case configuration file,
// CTVOXEL_INFO.txt, the structure voxel lists, the beamlet information and the
// dose matrices of every beam angle; then build the grand (summed) dose matrix.
void MyData::readMyData_MOCG(const std::string & folder_name)
{

	double tempDouble;			// temporary double

	itsFolderName = folder_name;

	std::string file_name(folder_name);		// file name

	vector <outMat> myOutmat;	// vector of .mat matrix reading
	int ndir;
	int voxIdx, voxIdx2, X, Y, Z;

	/* Case configuration file (structures, objectives, sampling rates, plans).
	   Given as the 11th command-line argument; otherwise the file name used in
	   the paper runs is looked up in the data folder. See data/configs/README.md. */
	if (!itsConfigFile.empty())
		file_name = itsConfigFile;
	else if (itscaseIdx == 5)
		file_name.append("/GeneralInfo_MOCG_93_3O.txt");
	else
		file_name.append("/GeneralInfo_MOCG_29_general.txt");

	std::cout << "Reading Data" << std::endl;
	std::cout << file_name << std::endl;
	std::cout << "**************************************" << std::endl;

	/* reading general information file including sector numbers and and tissues info */
	read_GeneralInfo_MOCG (file_name);

	/*	Openning CTVOXEL_INFO text file
	Reading General VOXEL INFO		*/

	std::cout << "\t Reading CTVOXEL_INFO" << std::endl;

	file_name = folder_name;
	file_name.append("/CTVOXEL_INFO.txt");

	/* reading CTVOXEL information file including voxel
	nb in each direction and voxel positions*/
	read_CTVOXEL_Info(file_name);
	/* Openning {Tissue}_VOILIST */
	std::cout << "\t Reading tissues" << std::endl;

	// Innitialize itsVoxelInPosXYZ to -1
	itsVoxelInPosXYZ.resize(itsNbDimVoxels[0]);
	for (X = 0 ; X < itsNbDimVoxels[0]; X++) {
		itsVoxelInPosXYZ[X].resize(itsNbDimVoxels[1]);
		for (Y = 0 ; Y < itsNbDimVoxels[1]; Y++)	{
			itsVoxelInPosXYZ[X][Y].resize(itsNbDimVoxels[2]);
			std::fill(itsVoxelInPosXYZ[X][Y].begin(), itsVoxelInPosXYZ[X][Y].end(), -2);
		}
	}

	for (int i = 0; i < itsNbTissues; i++) {
		file_name = folder_name;
		file_name.append("/" + itsTissue[i].get_itsName() + "_VOILIST.mat");
		myOutmat.clear();
		ndir = readMat(file_name, myOutmat);
		if (ndir < 1)
			throw std::runtime_error("no variable in " + file_name);

		// voxel list may be stored as a column (Nx1) or a row (1xN) vector
		const int nbListed = myOutmat[0].mymrows * myOutmat[0].myncols;
		for (int j = 0; j < nbListed; j++)
		{
			voxIdx = int(myOutmat[0].mylist.at(j));
			Z = (voxIdx - 1) / ( itsNbDimVoxels[0] * itsNbDimVoxels[1] );
			voxIdx2 = voxIdx - Z * ( itsNbDimVoxels[0] * itsNbDimVoxels[1] );
			X = (voxIdx2 - 1) / itsNbDimVoxels[1];
			Y = voxIdx2 - X * itsNbDimVoxels[1] - 1;

			itsVoxelInPosXYZ[X][Y][Z] = voxIdx;
			itsTissue[i].set_itsVoxels(voxIdx, X, Y, Z);

		}

		std::cout << "\t \t " << itsTissue[i].get_itsWeight() << "\t" << itsTissue[i].get_itsPercentage() << " \t "  << itsTissue[i].get_itsNbVoxels()  << " \t" << itsTissue[i].get_itsName() << std::endl;

		if ( (itsTissue[i].get_itsObject() - 1) >= 0)
		{
			itsObjects[itsTissue[i].get_itsObject() - 1].add_its_nb_voxels(itsTissue[i].get_itsNbVoxels());
		}

	}
	std::cout << "\t Total number of Voxels = " << itsNbVoxels << std::endl;

	/* Openning Gantry?_Couch?_BEAMINFO mat file
	Reading beamlet INFO at each sector angle and couch angle
	1. total number of beamlets
	2. number of non zero elements in D matrix of the sector
	3. (x,Y) coordinates of beamlets   	*/

	std::cout << "\t Reading BEAMINFO" << std::endl;

	int totalBeamlets = 0 ;

	for (int curr_sector = 0; curr_sector < itsNbSectors; curr_sector++)	{

		std::string file_name = folder_name + "/Gantry" + std::to_string((long long)itsSector[curr_sector].get_itsGantryAngle()) +
	    "_Couch" + std::to_string((long long)itsSector[curr_sector].get_itsCouchAngle()) + "_BEAMINFO.mat";

		std::cout << file_name << std::endl;

		myOutmat.clear();

		ndir = readMat(file_name, myOutmat);
		if (ndir < 6)	// variables 0, 3, 4 and 5 are read below
			throw std::runtime_error(file_name + " has " + std::to_string(ndir) + " variables, expected at least 6");
		itsSector[curr_sector].set_itsNbBeamlets(int(myOutmat[0].mylist.at(0)));			// 1. total number of beamlets

		totalBeamlets += itsSector[curr_sector].get_itsNbBeamlets();

		itsSector[curr_sector].set_itsNonZeroDoseDeposTotal(int(myOutmat[5].mylist.at(0)));	// 2. number of non zero elements in D matrix of the sector

		if ( itsSector[curr_sector].get_itsNbBeamlets() > GrandDoseDepos_maxCol )
			GrandDoseDepos_maxCol = itsSector[curr_sector].get_itsNbBeamlets();

		if ( itsSector[curr_sector].get_itsNonZeroDoseDeposTotal() * 1.8 > GrandDoseDepos_reserve )
			GrandDoseDepos_reserve = int(itsSector[curr_sector].get_itsNonZeroDoseDeposTotal() * 1.8);

		/* calculate X and Y - min and max  of the beam
		useful for row and column characters of the beam. */
		calcul_XYMinMax(curr_sector, myOutmat);
	}
	itsBeam.updateBeamParam();		// updat nb of row and col of the beam
	itsBeam.update_coord();			// updat row and col coordinations of the beam

	std::cout << "totalBeamlets = " << totalBeamlets << std::endl;

	/* Constructing and calculating the number of rows and columns of Beamlet Matrix */
	for (int curr_sector = 0; curr_sector < itsNbSectors; curr_sector++)	{

		std::cout << "fill_itsMatBeam sector  "  << curr_sector << std::endl;


		/* regarding active beamlets in the current sector calculate nb of rows and cols*/
		itsSector[curr_sector].calcul_nbRowColBeamletMat();

		/* place the active beamlets of the current sector on the common beamlet grid */
		itsSector[curr_sector].fill_itsMatBeam(itsBeam.get_row_coord(), itsBeam.get_col_coord());

	}

	std::cout << "calcul_nbTumNorVox = " << std::endl;

	/* calculate nb tumor and normal voxels */
	calcul_nbTumNorVox();

	/* fill VoxelInTissue indicatin each voxel is in which tissues
	and it is normal or cancerous */
	std::cout << "fill_VoxelInTissue = "<< std::endl;

	fill_VoxelInTissue();
	/* Determining the voxel in each tissue is border or not */
	calcul_borderOfVoxelInTissue();

	/* Openning Gantry?_Couch?_D mat file Reading D */
	std::cout << "\t Reading dosimetry matrices : \t " << itsNbSectors << std::endl;


	int nbThreads = parameter.get_itsNbThreads();
	std::cout << "nbThreads = " << nbThreads << std::endl;

	// exceptions cannot leave an OpenMP region: keep the first error and rethrow after the loop
	std::string readError;
	omp_set_num_threads( nbThreads );
	#pragma omp parallel for
	for (int curr_sector = 0; curr_sector < itsNbSectors; curr_sector++)	{

		int id = omp_get_thread_num();

		std::cout << "\t \t " << "Gantry: " << itsSector[curr_sector].get_itsGantryAngle()
			<< " \t Couch:" << itsSector[curr_sector].get_itsCouchAngle()  << " \t id = " << id << "\n" ;

		std::string file_name = folder_name + "/Gantry" + std::to_string((long long)itsSector[curr_sector].get_itsGantryAngle()) +
		  "_Couch" + std::to_string((long long)itsSector[curr_sector].get_itsCouchAngle()) + "_D.mat";

		// read sparse .mat matrix D
		try {
			readSparseMat(file_name, std::size_t(itsSector[curr_sector].get_itsNonZeroDoseDeposTotal()), itsSector[curr_sector].get_pointerTopDoseDepos(),
										    itsSector[curr_sector].get_pointerTopDoseDeposTotal());
			itsSector[curr_sector].update_itsNonZeroDoseDepos();
		}
		catch (const std::exception & e) {
			#pragma omp critical(readSparseMatError)
			if (readError.empty()) readError = e.what();
		}
	}
	if (!readError.empty())
		throw std::runtime_error(readError);

	std::cout << " begin calcul pGrandDoseDepos" << std::endl;

	// pGrandDoseDepos = sum over the sectors of their D (beamlet j of every sector added into column j); per-thread partial sums
	DoseMatrix 	 *pGrandDoseDepos; 		// sum of the DoseDepos in all sectors  col major
	pGrandDoseDepos = new DoseMatrix(itsNbVoxels, GrandDoseDepos_maxCol);
	pGrandDoseDepos->reserve(GrandDoseDepos_reserve);

	vector <DoseMatrix *>  pGrandDoseDeposThread(nbThreads);
	for (int threadId = 0;threadId < nbThreads; threadId++ )
	{
		pGrandDoseDeposThread[threadId] =  new DoseMatrix(itsNbVoxels, GrandDoseDepos_maxCol);
		pGrandDoseDeposThread[threadId]->reserve(GrandDoseDepos_reserve);
	}

	omp_set_num_threads( nbThreads );
	#pragma omp parallel for
	for (int curr_sector = 0; curr_sector < itsNbSectors; curr_sector++)	{

		int id = omp_get_thread_num();

		std::cout << " \t sector = " << curr_sector << "\t id = " << id << std::endl;

		DoseMatrix *A;
		A = itsSector[curr_sector].get_pDoseDepos();
		pGrandDoseDeposThread[id]->middleCols(0, A->cols()) += (*A);

	}

	for (int threadId = 0; threadId < nbThreads; threadId++)	{

		pGrandDoseDepos->middleCols(0, pGrandDoseDeposThread[threadId]->cols()) += (*pGrandDoseDeposThread[threadId]);

	}

	std::cout << " end calcul pGrandDoseDepos" << std::endl;

	pGrandDoseDepos_Row = new DoseMatrixRoWMajor(itsNbVoxels, GrandDoseDepos_maxCol);
	*pGrandDoseDepos_Row = *pGrandDoseDepos;
	std::cout << pGrandDoseDepos_Row->rows() << "\t" << pGrandDoseDepos_Row->cols() << "\t" << pGrandDoseDepos_Row->nonZeros() << "\t" << GrandDoseDepos_reserve << std::endl;

	delete pGrandDoseDepos;

}

// Mark every voxel of every structure (except structure 1, the body) as interior
// (all 6 face neighbours in the same structure) or border, in both
// Tissue::itsVoxels and itsVoxelInTissue; also sets isTumorInterior / isNormalBorder.
void MyData::calcul_borderOfVoxelInTissue()
{

	int voxIdx;  				// voxel index
	int currX, currY, currZ;
	int interiorFlag;
	int neighborVoxIdx;

	for (int i = 0; i < itsNbTissues; i++)	{

		if ( i == 1 )  // non considering body voxels
			continue;

		for (int j = 0; j < itsTissue[i].get_itsNbVoxels(); j++)	{

			voxIdx = itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1;

			currX = itsVoxelInTissue[voxIdx].get_itsX();
			currY = itsVoxelInTissue[voxIdx].get_itsY();
			currZ = itsVoxelInTissue[voxIdx].get_itsZ();

			if (currX == 0 || currY == 0 || currZ == 0 || currX == (itsNbDimVoxels[0] - 1) || currY == (itsNbDimVoxels[1] - 1) || currZ == (itsNbDimVoxels[2] - 1))
				interiorFlag = 6;
			else
				interiorFlag = 0;

			if (interiorFlag == 0)
				for (int neigh = 0; neigh < 6; neigh ++)	{
					switch (neigh) {
					  case 0:
						neighborVoxIdx = itsVoxelInPosXYZ[currX][currY][currZ - 1] - 1 ;
						break;
					  case 1:
						neighborVoxIdx = itsVoxelInPosXYZ[currX][currY][currZ + 1] - 1;
						break;
					  case 2:
						neighborVoxIdx = itsVoxelInPosXYZ[currX][currY - 1][currZ] - 1;
						break;
					  case 3:
						neighborVoxIdx = itsVoxelInPosXYZ[currX][currY + 1][currZ] - 1;
						break;
					  case 4:
						neighborVoxIdx = itsVoxelInPosXYZ[currX - 1][currY][currZ] - 1;
						break;
					  case 5:
						neighborVoxIdx = itsVoxelInPosXYZ[currX + 1][currY][currZ] - 1;
						break;
					  default:
						std::cout << "\n Wrong Neighborhood !! \n";
						exit(1);
					}

					if ( neighborVoxIdx < 0 )
						continue;

					for (int tissIdx = 0 ; tissIdx < itsVoxelInTissue[neighborVoxIdx].get_nbTisuue() ; tissIdx++)	{

						if ( itsVoxelInTissue[neighborVoxIdx].get_tissue(tissIdx) == i )
							interiorFlag ++;
					}
				}

			for (int tissIdx = 0; tissIdx < itsVoxelInTissue[voxIdx].get_nbTisuue(); tissIdx++)
				if (itsVoxelInTissue[voxIdx].get_tissue(tissIdx) == i)		{

					if (interiorFlag == 6)  {
						itsVoxelInTissue[voxIdx].set_itsBorderInTissue(tissIdx, 0);
						itsTissue[i].get_itsVoxel()[j].set_isBorder(0);

						if (itsTissue[i].get_itsTumorFlag() == 1)
						{
							itsVoxelInTissue[voxIdx].set_isTumorInterior(1);
						}

					}
					else  {
						itsVoxelInTissue[voxIdx].set_itsBorderInTissue(tissIdx, 1);
						itsTissue[i].get_itsVoxel()[j].set_isBorder(1);
						if (i != 1 && itsTissue[i].get_itsTumorFlag() == 0)
							itsVoxelInTissue[voxIdx].set_isNormalBorder(1);
					}
				}
		}
	}
}

// Fill itsVoxelInTissue: for every voxel, the structures containing it, its
// position in each structure's voxel list, its grid position, and the target and
// healthy structure it is assigned to (largest weight; for targets ties are
// broken by the larger prescription).
void MyData::fill_VoxelInTissue()
{

	int i_prev ;

	itsVoxelInTissue.resize(itsNbVoxels);
	itsVoxelNormalTissueWeight.resize(itsNbVoxels);
	for (int i = 0; i < itsNbTissues; i++)	{

		std::cout << "i = " << i << "\t name = " << itsTissue[i].get_itsName()  << "\t nb voxels = " << itsTissue[i].get_itsNbVoxels() << std::endl;

		for (int j = 0; j < itsTissue[i].get_itsNbVoxels(); j++)	{
			itsVoxelInTissue[itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1].set_itsId(itsTissue[i].get_itsVoxel(j).get_VoxelIndex() );
			itsVoxelInTissue[itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1].plus_itsNbTissue();
			itsVoxelInTissue[itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1].push_itsTissue(i);
			itsVoxelInTissue[itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1].push_itsOrder(j);
			itsVoxelInTissue[itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1].push_itsBorderInTissue(-1);

			if (itsTissue[i].get_itsTumorFlag() == 1 &&
				(itsVoxelInTissue[itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1].get_itsTumorTissue() == (-1) ||
				(itsTissue[i].get_itsWeight() > itsTissue[itsVoxelInTissue[itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1].get_itsTumorTissue()].get_itsWeight() ||
				(itsTissue[i].get_itsDoseLowerThreshold() > itsTissue[itsVoxelInTissue[itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1].get_itsTumorTissue()].get_itsDoseLowerThreshold() &&
				itsTissue[i].get_itsWeight() == itsTissue[itsVoxelInTissue[itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1].get_itsTumorTissue()].get_itsWeight()
				)
				)
				)
				)
			{
					itsVoxelInTissue[itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1].set_itsTumorTissue(i);
			}
			else if (itsTissue[i].get_itsTumorFlag() == 0 &&
						((itscaseIdx == 5 && i != 1) || itscaseIdx == 6)
						)  // prostate: the body (structure index 1 in the prostate configuration) is not a "normal tissue" of a voxel
			{
				i_prev = itsVoxelInTissue[itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1].get_itsNormalTissue();
				if ( i_prev == -1 || itsTissue[i].get_itsWeight() > itsTissue[i_prev].get_itsWeight() )
				{
					itsVoxelInTissue[itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1].set_itsNormalTissue(i);
					itsVoxelNormalTissueWeight.insert(itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1) = itsTissue[i].get_itsWeight();
				}
			}

			if (itsVoxelInTissue[itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1].get_itsX() < 0)	{ // it's not seen before
				itsVoxelInTissue[itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1].set_itsX(itsTissue[i].get_itsVoxel(j).get_VoxelX());
				itsVoxelInTissue[itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1].set_itsY(itsTissue[i].get_itsVoxel(j).get_VoxelY());
				itsVoxelInTissue[itsTissue[i].get_itsVoxel(j).get_VoxelIndex() - 1].set_itsZ(itsTissue[i].get_itsVoxel(j).get_VoxelZ());
			}
		}
	}
}

// Sum the voxel counts of the targets and of the healthy structures (body,
// structure 1, excluded). Overlapping voxels are counted once per structure.
void MyData::calcul_nbTumNorVox()
{

	for (int i = 0; i < itsNbTissues; i++)	{
		//exclude body organ (i = 1)
		if (i != 1 && itsTissue[i].get_itsTumorFlag() == 1)   		// if  tumor
			itsNbMaxTomorVoxels += itsTissue[i].get_itsNbVoxels();
		else if (i != 1 && itsTissue[i].get_itsTumorFlag() == 0)	// if  normal
			itsNbMaxNormalVoxels += itsTissue[i].get_itsNbVoxels();
	}
}

// Add the beamlets of a beam angle (BEAMINFO variables 3 and 4 = x and y) to
// its beamlet list and enlarge the bounding box of the common beamlet grid.
void MyData::calcul_XYMinMax(int curr_sector, vector <outMat> & myOutmat)
{

	for (int beamIndex = 0; beamIndex <  myOutmat[3].mylist.size(); beamIndex++)	{
		itsSector[curr_sector].get_itsBeamlist().add_beamlet(beamIndex + 1, myOutmat[3].mylist.at(beamIndex), myOutmat[4].mylist.at(beamIndex));

		if (itsBeam.get_itsXMax() < myOutmat[3].mylist.at(beamIndex)) itsBeam.set_itsXMax(myOutmat[3].mylist.at(beamIndex));
		if (itsBeam.get_itsYMax() < myOutmat[4].mylist.at(beamIndex)) itsBeam.set_itsYMax(myOutmat[4].mylist.at(beamIndex));
		if (itsBeam.get_itsXMin() > myOutmat[3].mylist.at(beamIndex)) itsBeam.set_itsXMin(myOutmat[3].mylist.at(beamIndex));
		if (itsBeam.get_itsYMin() > myOutmat[4].mylist.at(beamIndex)) itsBeam.set_itsYMin(myOutmat[4].mylist.at(beamIndex));
	}
}

// Read the number of voxels of the CORT grid in the X, Y and Z directions
// from CTVOXEL_INFO.txt (fixed token positions).
void MyData::read_CTVOXEL_Info(const std::string & file_name)
{

	std::string 	word;		// any temporary word
	std::ifstream 	fin;		// any temporary fin

	fin.open(file_name);
	if (fin.fail())		{
	  std::cerr << "[read_CTVOXEL_Info] File did not open!  " << file_name << std::endl;
		exit(1);
	}

	for (int i = 0; i < 10; i++) fin >> word;
	itsNbDimVoxels[0] = std::stoi(word);
	for (int i = 10; i < 24; i++) { fin >> word; }
	itsNbDimVoxels[1] = std::stoi(word);
	for (int i = 25; i < 38; i++) { fin >> word; }
	itsNbDimVoxels[2] = std::stoi(word);

	fin.close();
}

// Read the case configuration file (format: data/configs/README.md): beam
// angles, beamlet size, objectives, structures with their weights, sampling
// rates, dose thresholds and DVH criteria, and the initial plans (weight vectors
// and penalties). Creates the Sector, Tissue, Object, DVHobj and Plan objects.
void MyData::read_GeneralInfo_MOCG(const std::string & file_name)
{

	std::string 	word;		// any temporary word
	std::ifstream 	fin;		// any temporary fin
	double tempDouble, tempDouble1, tempDouble2, tempDouble3, tempDouble4;
	int tempInt, tempInt2, tempInt3;
	unsigned short int firstDegree = parameter.get_firstDegree();     //Initial degree is considered as 0

	/* header: nb beams, degrees between beams, beamlet size, nb objectives, nb voxels */
	fin.open(file_name);

	if (fin.fail())    	{
	  std::cerr << "[read_GeneralInfo] File did not open!  " << file_name << std::endl;
		exit(1);
	}

	fin >> itsNbSectors >> itsDiffDegree >> tempDouble  >> nbObjects >> itsNbVoxels;

	itsBeam.set_BeamletDeltaD(tempDouble);
	itsObjects.resize(nbObjects);

	for (int i = 0; i < itsNbSectors; i++) 	{
		itsSector.push_back(Sector(i));

		itsSector[i].set_itsGantryAngle(firstDegree + itsDiffDegree * i);	// equispaced coplanar beams

		itsSector[i].set_itsCouchAngle(0);
	}
	std::cout << "[read_GeneralInfo] Reading sector data " << std::endl;

	/* reading tissues and voxels */

	fin >> itsNbTissues;							// nb tissues

	itsStructObj.resize(itsNbTissues);
	itsStructObj.setZero();
	itsActStructObj.clear();

	for (int i = 0; i < itsNbTissues; i++)	{

		fin >> word;
		std::cout << i << "\t" << word ;
		itsTissue.push_back(Tissue(i, word));		// tissue name

		fin >> tempInt3;							// objective group (0: none)
		if (tempInt3 > 0)
		{
			itsObjects[tempInt3-1].add_structure(i);
			itsActStructObj.push_back(i);
		}

		itsTissue[itsTissue.size() - 1].set_itsObject(tempInt3);
		itsStructObj[i] = tempInt3;

		fin >> tempDouble;

		itsTissue[itsTissue.size() - 1].set_itsWeight(tempDouble);		// tissue weight

		fin >> tempDouble;

		itsTissue[itsTissue.size() - 1].set_itsPercentage(tempDouble);		// sampling rate
		std::cout << "\t Percent = " << tempDouble ;

		fin >> tempDouble;							// lower dose (prescription; <= 0 for a healthy structure)

		/* determining tissue flag; 0: normal; 1: tumor*/
		if (tempDouble <= 0)	{
			itsTissue[itsTissue.size() - 1].set_itsTumorFlag(0);
			itsNormalTissues.push_back(i);

			itsTissue[itsTissue.size() - 1].set_itsAutoWeight_Over(itsTissue[itsTissue.size() - 1].get_itsWeight() * parameter.get_penaltyOverDose());
			itsTissue[itsTissue.size() - 1].set_itsAutoWeight_Lower(-1);

			std::cout << "\t TumorFlag  = " << 0 ;

		}
		else {

			itsTissue[itsTissue.size() - 1].set_itsTumorFlag(1);
			itsTumors.push_back(i);

			// to calculate max fractions based on Max 2 Gy
			if ( itsNbFractions <  ceil( tempDouble / parameter.get_itsMaxRadPerFrac() ) )
				itsNbFractions = ceil( tempDouble / parameter.get_itsMaxRadPerFrac() );

			// (auto weights are informational only; not used by the algorithms)
			itsTissue[itsTissue.size() - 1].set_itsAutoWeight_Over(itsTissue[itsTissue.size() - 1].get_itsWeight() * parameter.get_penaltyOverDoseTumor());
			itsTissue[itsTissue.size() - 1].set_itsAutoWeight_Lower(itsTissue[itsTissue.size() - 1].get_itsWeight() * parameter.get_penaltyUnderDose());

			std::cout << "\t TumorFlag  = " << 1 ;

		}

		itsTissue[itsTissue.size() - 1].set_itsDoseLowerThreshold(tempDouble);
		fin >> tempDouble;
		itsTissue[itsTissue.size() - 1].set_itsDoseUpperThresold(tempDouble);
		fin >> tempInt;								// DVH criteria: type (0 upper / 1 lower), dose, volume %, final volume %
		for (int count = 0 ; count < tempInt ; count++)	{
			fin >> tempDouble1;
			fin >> tempDouble2;
			fin >> tempDouble3;
			fin >> tempDouble4;

			if (tempDouble1 == 0) {
				itsDVHObj.push_back(DVHobj(i, 0, tempDouble2, tempDouble3, tempDouble4));
				itsTissue[itsTissue.size() - 1].add_itsDVH_Over(TwoDouble(tempDouble2,tempDouble3, itsDVHObj.size() - 1 ));
			}
			else {
				itsDVHObj.push_back(DVHobj(i, 1, tempDouble2, tempDouble3, tempDouble4));
				itsTissue[itsTissue.size() - 1].add_itsDVH_Lower(TwoDouble(tempDouble2,tempDouble3, itsDVHObj.size() - 1));
			}
		}

		std::cout << "\n" ;

	}

	/* Reading treatment plan weights */
	fin >> word;

	fin >> nbPlan;

	fin >> word;

	for (int count = 0; count < nbPlan; count++)
	{
		fin >> tempInt;
		fin >> tempInt2;

		itsPlans.push_back( Plan(count, itsNbSectors, itsTissue.size(),tempInt2 ));

		for (int i = 0 ; i < tempInt2; i++)
		{
			fin >> tempDouble1;
			itsPlans[count].addItem(i, tempDouble1);

		}

		fin >> tempDouble1;
		itsPlans[count].set_itsNorOverWeight(tempDouble1);

		fin >> tempDouble1;
		itsPlans[count].set_itsTumorUnderWeight(tempDouble1);

		fin >> tempDouble1;
		itsPlans[count].set_itsTumorOverWeight(tempDouble1);

	}

	for (int count = 0; count < nbPlan; count++)
	{
		itsPlans[count].update_itsWeightsStruct_s_II(itsActStructObj, itsObjects);

		itsPlans[count].print_weights();

	}

	fin.close();

}

// PCG, shared columns (strategies 1x): append a copy of plan plan_close with the
// weight vector new_Weight; its weighted objective and lower bound are recomputed
// from the per-objective values, and its facet lists are cleared.
void MyData::addPlan_sharedColumns(int plan_close, ColVector_double new_Weight)
{
	std::cout << "\n \t addPlan_sharedColumns " << std::endl;
	std::cout << "\n \t \t plan_close = " << plan_close << std::endl;
	Plan selected_Plan = itsPlans[plan_close];

	itsPlans.push_back(selected_Plan);

	itsPlans[itsPlans.size() - 1].set_planID(itsPlans.size() - 1);

	double value_obj = 0;
	double value_LB = 0;
	int objidx;

	for (int objidx2 = 0; objidx2 < nbObjects; objidx2++)
	{
		itsPlans[itsPlans.size() - 1].set_itemWeight_o(objidx2, new_Weight[objidx2]);

		value_obj += new_Weight[objidx2] * itsPlans[itsPlans.size() - 1].get_its_obj_o(objidx2);
		value_LB += new_Weight[objidx2] * itsPlans[itsPlans.size() - 1].get_its_LB_o(objidx2);

	}

	itsPlans[itsPlans.size() - 1].set_its_obj(value_obj);
	itsPlans[itsPlans.size() - 1].set_its_LB(value_LB);
	itsPlans[itsPlans.size() - 1].update_itsWeightsStruct_s_II(itsActStructObj, itsObjects);

	itsPlans[itsPlans.size() - 1].clear_itsFacets_active();
	itsPlans[itsPlans.size() - 1].clear_itsFacets_all();

	std::cout << "\t final obj = " << itsPlans[itsPlans.size() - 1].get_its_obj()
				<< "\t value_LB = " << itsPlans[itsPlans.size() - 1].get_its_LB()
				<< std::endl;
}

// PCG, independent columns (strategies 2x): as addPlan_sharedColumns, but the new
// plan is a copy of blockedPlan (the plan holding only the initial aperture).
void MyData::addPlan_independentColumns(ColVector_double new_Weight, Plan & blockedPlan)
{
	std::cout << "\n \t addPlan_independentColumns " << std::endl;

	itsPlans.push_back(blockedPlan);

	itsPlans[itsPlans.size() - 1].set_planID(itsPlans.size() - 1);

	double value_obj = 0;
	double value_LB = 0;
	int objidx;

	for (int objidx2 = 0; objidx2 < nbObjects; objidx2++)
	{
		itsPlans[itsPlans.size() - 1].set_itemWeight_o(objidx2, new_Weight[objidx2]);

		value_obj += new_Weight[objidx2] * itsPlans[itsPlans.size() - 1].get_its_obj_o(objidx2);
		value_LB += new_Weight[objidx2] * itsPlans[itsPlans.size() - 1].get_its_LB_o(objidx2);

	}

	itsPlans[itsPlans.size() - 1].set_its_obj(value_obj);
	itsPlans[itsPlans.size() - 1].set_its_LB(value_LB);
	itsPlans[itsPlans.size() - 1].update_itsWeightsStruct_s_II(itsActStructObj, itsObjects);

	itsPlans[itsPlans.size() - 1].clear_itsFacets_active();
	itsPlans[itsPlans.size() - 1].clear_itsFacets_all();

}

// Build, in parallel over the beam angles, the dense D restricted to the
// nbVoxelAgg sampled voxels (see Sector::update_pDoseDepos_dense).
void  MyData::update_sector_pDoseDepos_dense(int nbVoxelAgg, SpIntVec & voxelOriginRepresentative_Int_j)
{

	int nbThreads2 = parameter.get_itsNbThreads();
	omp_set_num_threads( nbThreads2 );
	#pragma omp parallel for
	for ( int h = 0; h < itsNbSectors; h++)
	{
		itsSector[h].update_pDoseDepos_dense(nbVoxelAgg, voxelOriginRepresentative_Int_j);
	}

}
