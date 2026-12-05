#include "AperturePricing.h"

AperturePricing::AperturePricing(void)
{
}

AperturePricing::AperturePricing(MyData & myData)
{
}

AperturePricing::~AperturePricing(void)
{
}

// Pricing for beam angle h: calls generateAperture (single objective) or
// generateAperture_perObjective (flag_ParetoSurface = 1) and appends the aperture to newApertures.
void AperturePricing::priceAperture (MyData & myData, int h, DualValues & dualValues, int nbIteration, vector <Aperture> & newApertures, int nbThreads, int id, double & timeGrad)
{
	/*
	h: the sector ;	dualValues: voxel dual values (objective gradient)
				from the master problem, used to price the beamlets
	nbIteration: nb of the current iteration

	output:
	newApertures: all new apertures generated in the current pricing alg.
	*/

	// Definition
	int nbGenPath;																// nb of columns in practice generated

	double bestObj = 0;										// passed to the generators (not used by them)

		/* solve the shortest path alg. in the graph to generate columns*/

		if (myData.get_parameter().get_flag_ParetoSurface() == 0 )
			nbGenPath = generateAperture(myData, h, newApertures, bestObj, dualValues, nbIteration, id, timeGrad);
		else{
			nbGenPath = generateAperture_perObjective(myData, h, newApertures, bestObj, dualValues, nbIteration, id, timeGrad);
		}
}

// Single-objective pricing for beam angle h. Beamlet prices are
// voxelDuals^T * D_dense(h); in each active MLC row the run of consecutive
// active beamlets with the most negative total price is opened (no beamlet if
// none is negative). The aperture (leaf positions, reduced cost = sum over rows,
// dose to the sampled voxels) is appended to newApertures; returns its new size.
unsigned short int AperturePricing::generateAperture(MyData & myData, int h, vector <Aperture> & newApertures, 	double & bestObj, DualValues & dualValues, int nbIteration, int threadId, double & timeGradient)
{

	double t1 , t2 ;

	ColVector_double voxelDuals_dense1 = dualValues.get_voxelDuals_dense();
	densMatrix_double * pDoseDepos_dense1;
	pDoseDepos_dense1 = myData.get_sector(h).get_pDoseDepos_dense();

	ColVector_double voxelEffect_dense (pDoseDepos_dense1->rows());
	voxelEffect_dense.setZero();

	t1 = getWallTime();

	// price of each beamlet of the angle
	ColVector_double beamletValues = voxelDuals_dense1.transpose() * (*pDoseDepos_dense1);

	t2 = getWallTime();
	timeGradient = t2 - t1;

	int nbBeamRow = myData.get_beam().get_itsNbRow();
	int nbBeamCol = myData.get_beam().get_itsNbCol();
	vector < Position > path;

	size_t newApertureIndex = newApertures.size();

	newApertures.push_back(Aperture(nbBeamRow));
	newApertures[newApertureIndex].set_itsIndex(int (newApertureIndex) + 1);
	newApertures[newApertureIndex].set_itsSec(h);

	vector < vector <Beamlet> > itsMatBeam = myData.get_sector(h).get_MatBeam();
	int beamletIdx;

	double apertureObj = 0 ;
	double v, vBar, vStar;
	int cStar1, c1, cStar2, c2;
	int beamId;
	int startcol;
	int endcol;

	for (int beamRowIdx = 0; beamRowIdx < nbBeamRow; beamRowIdx++)
	{

		// leaf positions (1-based columns): open beamlets are cStar1+1 .. cStar2-1; default = closed
		cStar1 = 0;
		cStar2 = 1;

		if (myData.get_sector(h).get_itsRowActive(beamRowIdx) == 0)
		{
			path.push_back(Position(h, cStar1, cStar2));
			continue;
		}

		vStar = 0;
		v = 0; vBar = 0;
		c1 = 0;
		startcol = 0;
		endcol = 1;

		// first active column of the row
		for (int beamColIdx = 0; beamColIdx < nbBeamCol; beamColIdx++)
		{
			beamletIdx = itsMatBeam[beamRowIdx][beamColIdx].get_itsIndex() - 1;

			if (beamletIdx < 0)
			{
				cStar1++;
				c1++;
				cStar2++;
				continue;
			}
			else
			{
				startcol = beamColIdx;
				break;
			}
		}

		// end of the run of consecutive active columns starting at startcol
		endcol = startcol+1;

		for (int beamColIdx = startcol+1; beamColIdx < nbBeamCol; beamColIdx++)
		{
			beamletIdx = itsMatBeam[beamRowIdx][beamColIdx].get_itsIndex() - 1;

			if (beamletIdx < 0)
			{
				break;
			}
			else{
				endcol++ ;
			}
		}

		// minimum-sum run: v = prefix sum, vBar = its maximum so far, vStar = min (v - vBar)
		for (int beamColIdx = startcol; beamColIdx < endcol; beamColIdx++)
		{
			c2 = beamColIdx + 1;

			beamletIdx = itsMatBeam[beamRowIdx][beamColIdx].get_itsIndex() - 1;

			v += beamletValues[beamletIdx];

			if (v >=  vBar)
			{
				vBar = v;
				c1 = c2;
			}

			if (v - vBar < vStar)
			{
				vStar = v - vBar;
				cStar1 = c1;
				cStar2 = c2 + 1;
			}

		}

		path.push_back(Position(h, cStar1, cStar2));
		apertureObj += vStar;

		// dose of the open beamlets to the sampled voxels
		for (int beamColIdx = cStar1 + 1; beamColIdx <  cStar2; beamColIdx++ )
		{

			beamId =  itsMatBeam[beamRowIdx][beamColIdx - 1].get_itsIndex() - 1;

			voxelEffect_dense += pDoseDepos_dense1->col(beamId);
		}

	}

	newApertures[newApertureIndex].set_path(path);
	newApertures[newApertureIndex].set_itsObj(apertureObj);
	newApertures[newApertureIndex].set_itsIterGen(nbIteration);

	newApertures[newApertureIndex].set_itsVoxelEffect_dense(voxelEffect_dense);

	return newApertures.size();
}

// Multi-objective version of generateAperture: the aperture is chosen with the
// total (weighted) duals exactly as there; in addition the reduced cost of the
// chosen rows is split per structure (duals of each structure) and summed per
// objective (itsObj_s, itsObj_o), used by BCG for the per-objective lower bounds.
unsigned short int AperturePricing::generateAperture_perObjective(MyData & myData, int h, vector <Aperture> & newApertures, 	double & bestObj, DualValues & dualValues, int nbIteration, int threadId, double & timeGradient)
{

	double 	t1 , t2 ;
	int 	objidx, objidx4;

	ColVector_double voxelDuals_dense1 = dualValues.get_voxelDuals_dense();
	vector < int > 	itsActStructObj = myData.get_itsActStructObj();

	vector < ColVector_double > voxelDuals_dense1_s( myData.get_itsNbTissues());
	for (int objidx2 = 0; objidx2 < itsActStructObj.size(); objidx2++)
	{
		objidx = itsActStructObj[objidx2];
		voxelDuals_dense1_s[objidx] = dualValues.get_voxelDuals_dense_s(objidx);
	}

	densMatrix_double * pDoseDepos_dense1;
	pDoseDepos_dense1 = myData.get_sector(h).get_pDoseDepos_dense();

	ColVector_double voxelEffect_dense (pDoseDepos_dense1->rows());
	voxelEffect_dense.setZero();

	t1 = getWallTime();

	// price of each beamlet of the angle
	ColVector_double beamletValues = voxelDuals_dense1.transpose() * (*pDoseDepos_dense1);

	vector < ColVector_double > beamletValues_s ( myData.get_itsNbTissues());
	for (int objidx2 = 0; objidx2 < itsActStructObj.size(); objidx2++)
	{
		objidx = itsActStructObj[objidx2];

		beamletValues_s[objidx] = voxelDuals_dense1_s[objidx].transpose() * (*pDoseDepos_dense1);
	}

	t2 = getWallTime();
	timeGradient = t2 - t1;

	int nbBeamRow = myData.get_beam().get_itsNbRow();
	int nbBeamCol = myData.get_beam().get_itsNbCol();
	vector < Position > path;

	size_t newApertureIndex = newApertures.size();

	newApertures.push_back(Aperture(nbBeamRow));
	newApertures[newApertureIndex].set_itsIndex(int (newApertureIndex) + 1);
	newApertures[newApertureIndex].set_itsSec(h);

	vector < vector <Beamlet> > itsMatBeam = myData.get_sector(h).get_MatBeam();
	int beamletIdx;

	double apertureObj = 0 ;
	double v, vBar, vStar;

	vector < double > apertureObj_s ( myData.get_itsNbTissues() ,0);
	vector < double > apertureObj_o ( myData.get_nbObjects() ,0);
	vector < double > v_s (myData.get_itsNbTissues());
	vector < double > vBar_s (myData.get_itsNbTissues());
	vector < double > vStar_s (myData.get_itsNbTissues());

	int cStar1, c1, cStar2, c2;
	int beamId;
	int startcol;
	int endcol;

	for (int beamRowIdx = 0; beamRowIdx < nbBeamRow; beamRowIdx++)
	{
		// leaf positions (1-based columns): open beamlets are cStar1+1 .. cStar2-1; default = closed
		cStar1 = 0;
		cStar2 = 1;

		if (myData.get_sector(h).get_itsRowActive(beamRowIdx) == 0)
		{
			path.push_back(Position(h, cStar1, cStar2));

			continue;
		}

		vStar = 0;
		v = 0; vBar = 0;

		for (int objidx2 = 0; objidx2 < itsActStructObj.size(); objidx2++)
		{
			objidx = itsActStructObj[objidx2];

			v_s[objidx] = 0;
			vBar_s[objidx] = 0;
			vStar_s[objidx] = 0;
		}

		c1 = 0;
		startcol = 0;
		endcol = 1;

		// first active column of the row
		for (int beamColIdx = 0; beamColIdx < nbBeamCol; beamColIdx++)
		{
			beamletIdx = itsMatBeam[beamRowIdx][beamColIdx].get_itsIndex() - 1;

			if (beamletIdx < 0)
			{
				cStar1++;
				c1++;
				cStar2++;

				continue;
			}
			else
			{
				startcol = beamColIdx;
				break;
			}
		}

		// end of the run of consecutive active columns starting at startcol
		endcol = startcol+1;

		for (int beamColIdx = startcol+1; beamColIdx < nbBeamCol; beamColIdx++)
		{
			beamletIdx = itsMatBeam[beamRowIdx][beamColIdx].get_itsIndex() - 1;

			if (beamletIdx < 0)
			{
				break;
			}
			else{
				endcol++ ;
			}
		}

		// minimum-sum run: v = prefix sum, vBar = its maximum so far, vStar = min (v - vBar)
		for (int beamColIdx = startcol; beamColIdx < endcol; beamColIdx++)
		{
			c2 = beamColIdx + 1;

			beamletIdx = itsMatBeam[beamRowIdx][beamColIdx].get_itsIndex() - 1;

			v += beamletValues[beamletIdx];

			for (int objidx2 = 0; objidx2 < itsActStructObj.size(); objidx2++)
			{
				objidx = itsActStructObj[objidx2];

				v_s[objidx] += beamletValues_s[objidx][beamletIdx];

			}

			if (v >=  vBar)
			{
				vBar = v;

				for (int objidx2 = 0; objidx2 < itsActStructObj.size(); objidx2++)
				{
					objidx = itsActStructObj[objidx2];

					vBar_s[objidx] = v_s[objidx];
				}

				c1 = c2;
			}

			if (v - vBar < vStar)
			{
				vStar = v - vBar;

				for (int objidx2 = 0; objidx2 < itsActStructObj.size(); objidx2++)
				{
					objidx = itsActStructObj[objidx2];

					vStar_s[objidx] = v_s[objidx] - vBar_s[objidx];
				}

				cStar1 = c1;
				cStar2 = c2 + 1;
			}

		}

		path.push_back(Position(h, cStar1, cStar2));
		apertureObj += vStar;
		for (int objidx2 = 0; objidx2 < itsActStructObj.size(); objidx2++)
		{
			objidx = itsActStructObj[objidx2];

			apertureObj_s[objidx] += vStar_s[objidx];

			objidx4 = myData.get_tissue(objidx).get_itsObject() - 1;

			apertureObj_o[objidx4] += vStar_s[objidx];

		}

		// dose of the open beamlets to the sampled voxels
		for (int beamColIdx = cStar1 + 1; beamColIdx <  cStar2; beamColIdx++ )
		{

			beamId =  itsMatBeam[beamRowIdx][beamColIdx - 1].get_itsIndex() - 1;

			voxelEffect_dense += pDoseDepos_dense1->col(beamId);
		}
	}

	newApertures[newApertureIndex].set_path(path);
	newApertures[newApertureIndex].set_itsObj(apertureObj);

	newApertures[newApertureIndex].set_itsObj_s(apertureObj_s);
	newApertures[newApertureIndex].set_itsObj_o(apertureObj_o);

	newApertures[newApertureIndex].set_itsIterGen(nbIteration);

	newApertures[newApertureIndex].set_itsVoxelEffect_dense(voxelEffect_dense);

	return newApertures.size();
}
