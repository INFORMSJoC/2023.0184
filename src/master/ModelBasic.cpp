#include "ModelBasic.h"

// Reads the problem sizes and parameters shared by the master-problem solvers from MyData.
ModelBasic::ModelBasic(MyData & itsData):myData(itsData)
{
	itscaseIdx = myData.get_itscaseIdx();

	nbT = myData.get_itsNbTissues();
	nbO = myData.get_nbObjects();
	nbVox.assign(nbT, 0);
	for (int tissue_index = 0 ; tissue_index < nbT; tissue_index++)
		nbVox[tissue_index] = myData.get_tissue(tissue_index).get_itsNbVoxels();
	nbS = myData.get_itsNbSectors();

	RMAX = myData.get_parameter().get_doseRate_MAX();		// max dose rate
	nbFrac = myData.get_itsNbFractions();				    // nb fractions (days) for radiotherpy sessions max 2 Gy per day is considered e.g. 68 / 2 = 34

	minTumorTreshold = 100; // effectively unbounded


	maxIter = myData.get_parameter().get_itsMaxIter();

	nbTotalVox = myData.get_itsNbVoxels();
	nbTumorVox = myData.get_itsNbMaxTomorVoxels();
	nbNormalVox = myData.get_itsNbMaxNormalVoxels();

	InstanceParam_over = myData.get_parameter().get_penaltyOverDose();	// e.g. 1
	InstanceParam_lower = myData.get_parameter().get_penaltyUnderDose();// e.g. 30

	initialAggregTumorRate = myData.get_parameter().get_initialAggregTumorRate(); // e.g. 0.5
	initialAggregNormRate = myData.get_parameter().get_initialAggregNormRate(); // e.g. 0.2

	// Run labels used in output file names; argum1 = case (5 = CORT prostate, 6 = H&N).
	argum1 = double (itscaseIdx);
	argum2 = double (myData.get_parameter().get_itsStrategy());
	argum3 = double (myData.get_parameter().get_arcLength());
	algorithmId = double (myData.get_parameter().get_probNum());
	argum5 = double (myData.get_nbPlan());
	argum6 = double (myData.get_its_PS_surf_strategy());
	argum7 = double (myData.get_itsEpsilon_PS());
	argum8 = double (myData.get_itsPhi_initial_PS());

	RMAX2 = myData.get_parameter().get_doseRate_MAX2();		// max dose rate

	argum_series = myData.get_parameter().get_argum_series();
	probNum = myData.get_parameter().get_probNum();



	epsilon = 0.001;

}

ModelBasic::~ModelBasic(void)
{
#ifdef PCG_WITH_CPLEX
	env.end();
#endif
}
