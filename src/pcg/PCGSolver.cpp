#include <set>
#include "PCGSolver.h"
#define ARRAY_SIZE(array) (sizeof((array))/sizeof((array[0])))

PCGSolver::PCGSolver(MyData & myData)
{
}

PCGSolver::~PCGSolver()
{
}

// Copies the run parameters used in output file names (argum*), allocates the voxel dose
// vectors and reads the case index and the number of objectives.
void PCGSolver::setInitialArguments(MyData & myData)
{

	// argum1..argum9 label the output file names; algorithmId (algorithm) and argum6 / argum7
	// (PCG strategy / epsilon) are also read by solve
	{

		itscaseIdx = myData.get_itscaseIdx();
		argum1 = double (itscaseIdx);
		argum2 = double (myData.get_parameter().get_itsStrategy());
		argum3 = double (myData.get_parameter().get_arcLength());
		algorithmId = double (myData.get_parameter().get_probNum());
		maxCGIterations = myData.get_parameter().get_itsMaxCGIterations();
		argum5 = double (myData.get_nbPlan());
		argum6 = double (myData.get_its_PS_surf_strategy());
		argum7 = double (myData.get_itsEpsilon_PS());
		argum8 = double (myData.get_itsPhi_initial_PS());
		argum9 = double (myData.get_parameter().get_its_PS_PCG_reduceRatio());
		argum10 = 0;
		argum11 = 0;
		argum12 = 0;
		argum13 = 0;

		argumTime = 0;
		argum_series = myData.get_parameter().get_argum_series();
	}

	voxelDose_vUp_Normal = SpDoubleVec(myData.get_itsNbVoxels());  		// resize to all voxels
	voxelDose_vUp_Normal.reserve(myData.get_itsNbMaxNormalVoxels());			// reserve the sparse vector to tumor voxels

	voxelDose_vLow_Tumor = SpDoubleVec(myData.get_itsNbVoxels());		// resize to all voxels
	voxelDose_vLow_Tumor.reserve(myData.get_itsNbMaxTomorVoxels());		// reserve the sparse vector to tumor voxels

	voxelDose_Z = SpDoubleVec(myData.get_itsNbVoxels());		// resize to all voxels
	voxelDose_Z.reserve(myData.get_itsNbMaxNormalVoxels() + myData.get_itsNbMaxTomorVoxels());		// reserve the sparse vector to tumor voxels

	myData.clearDVH();
	myData.clear_AlgParam();

	nbO = myData.get_nbObjects();
}

// Initial pricing duals for the first aperture of a plan: pNormal for healthy sample voxels,
// pTumor for target sample voxels (also per structure in PCG mode).
void PCGSolver::initial_dualValues_dense(double pNormal, double pTumor, MyData & myData, BCG & mrBCG)
{
	//	Initialize the voxel duals
	dualValues.resize_voxelDuals_dense( mrBCG.get_voxelAgg_size() );
	dualValues.setZero_voxelDuals_dense();

	int denseIdx;
	// Tumor voxels
	ColVector_double voxelInvolved_vTum_Z_dense1 = mrBCG.get_voxelInvolved_vTum_Z_dense();
	for (int i = 0; i < voxelInvolved_vTum_Z_dense1.size(); i++)	{

		denseIdx = voxelInvolved_vTum_Z_dense1(i);
		dualValues.set_voxelDuals_dense(denseIdx, pTumor);

	}

	// Normal voxels
	ColVector_double voxelInvolved_vNor_Z_dense1 = mrBCG.get_voxelInvolved_vNor_Z_dense();
	for (int i = 0; i < voxelInvolved_vNor_Z_dense1.size(); i++)	{

		denseIdx = voxelInvolved_vNor_Z_dense1(i);
		dualValues.set_voxelDuals_dense(denseIdx, pNormal);
	}

	if (myData.get_parameter().get_flag_ParetoSurface() == 1)
	{
		RowVector_double	temp5(mrBCG.get_voxelOriginRepresentative_Int_j().nonZeros());
		dualValues.resize_voxelDuals_dense_s( myData.get_itsNbTissues() );

		vector < ColVector_double >  g_VupTum_j_s_dense2 = mrBCG.get_g_VupTum_j_s_dense();
		vector < ColVector_double >  g_VupNorm_j_s_dense2 = mrBCG.get_g_VupNorm_j_s_dense();

		for (int objidx = 0 ; objidx < myData.get_itsNbTissues() ; objidx++)
		{
			dualValues.resize_voxelDuals_dense_s( objidx, mrBCG.get_voxelAgg_size() );
			dualValues.setZero_voxelDuals_dense_s(objidx);
			temp5.setZero();

			for (int i = 0; i < g_VupTum_j_s_dense2[objidx].size(); i++)	{

				denseIdx = voxelInvolved_vTum_Z_dense1(i);
				if (g_VupTum_j_s_dense2[objidx][i] != 0)
					temp5[denseIdx] = pTumor;
			}

			for (int i = 0; i < g_VupNorm_j_s_dense2[objidx].size(); i++)	{

				denseIdx = voxelInvolved_vNor_Z_dense1(i);
				if (g_VupNorm_j_s_dense2[objidx][i] != 0)
					temp5[denseIdx] += pNormal;
			}

			dualValues.set_voxelDuals_dense_s(objidx, temp5);

		}
	}
}

// Pricing: solves the pricing problem of every beam angle with the current duals (in
// parallel) and appends the aperture with the smallest reduced cost to newApertures.
// timeTotalGrad returns the largest per-thread time spent on the beamlet prices.
void PCGSolver::pricing_aperture(MyData & myData, int nbIteration, ofstream & IterationFile, ofstream & IterationCompTimeFile, AperturePricing & prProblem, double & timeTotalGrad ){

	int nbThreads = myData.get_parameter().get_itsNbThreads();
	vector < vector <Aperture> > newAperture_Thread(nbThreads);
	vector <int> nbAddedNewAperture(nbThreads);
	vector <double > timeGrad(nbThreads, 0);

	/* print the current iteration information */
	cout << "\n \t \t \t \t [Pricing Aperture Model] Iteration #" << nbIteration << endl << "\t \t \t \t ***************" << endl;

	omp_set_num_threads(nbThreads);

	// clear the apertures of all threads
	for (int id = 0; id < nbThreads; id++)
		newAperture_Thread[id].clear();

	// one pricing problem per beam angle h, in parallel; in the first iteration of a plan
	// (flag_pricing = 1) only beam angle 0 is priced
	#pragma omp parallel for
	for (int h = 0; h < myData.get_itsNbSectors(); h++) 	{

		int id = omp_get_thread_num();
		double timeG = 0;

		if ( ( flag_pricing == 1 )  && ( h != 0 ) )
		{
			continue;
		}

			prProblem.priceAperture(myData, h, dualValues, nbIteration, newAperture_Thread[id], nbThreads, id, timeG);
			timeGrad[id] += timeG;

	}

		// keep only the aperture with the smallest reduced cost
		int  bestApertureID = -1;
		int bestApertureTemp = -1;
		double bestObjective =  std::numeric_limits<double>::infinity();

		for (int id = 0 ; id  < nbThreads; id ++)
			for  (int temp = 0; temp < newAperture_Thread[id].size(); temp++)
			{

				if ( newAperture_Thread[id][temp].get_itsObj() < bestObjective )
				{
					bestApertureID = id;
					bestApertureTemp = temp;
					bestObjective = newAperture_Thread[id][temp].get_itsObj();
				}
			}

		if (bestApertureID >= 0)
		{
			newApertures.push_back(newAperture_Thread[bestApertureID][bestApertureTemp]);

		}
		else
		{
			std::cout << "\t \t \t \t All columns have the obj > 0  " << bestObjective << "\t bestApertureID = " << bestApertureID << "\t bestApertureTemp = " << bestApertureTemp << std::endl;
		}

	for (int i = 0; i < nbThreads; i++)
	{
		timeTotalGrad = std::max( timeTotalGrad, timeGrad[i]);
	}

}

// Main driver. Samples the voxels, builds the RMP, runs column generation
// (CG-FW, CG-BCG or CPLEX, algorithmId) for every initial weight vector and, in PCG mode, the PCG loop
// (Algorithm 1): facets of the upper Pareto front, lower Pareto front, point and facet gaps,
// dominated edges, choice of the next plan or weight vector, and continued CG-BCG
// (continueColumnGeneration) until the largest gap is below epsilon or the time limit is reached.
// Outputs: computation time, number of ESN points and their apertures, largest gap (absolute and %).
bool PCGSolver::solve(MyData & myData, bool & Quality, vector < DVHobj > & points, double & compTimeMain, int & countPostIterMain, int & main_MOCG_total_extreme_nbPareto, int & main_MOCG_total_extreme_cols, double & main_facet_max_gap ,  double & main_facet_max_gap_percent)	{

	std::cout << "Beginning of Solve problem. Solving Approahc is \t  ";

	if (algorithmId == 2) // BCG
		std::cout << "Blended Conditional Gradient (BCG) Algorithm. " << std::endl;
	else if (algorithmId == 1) // Frank wolf
		std::cout << "Frank-Wolfe (FW) Algorithm. " << std::endl;
	else if (algorithmId == 3) // CPLEX
		std::cout << "CPLEX algorithm." << std::endl;

	// ---- Setup: local variables, blocked plan, Pareto sets and lower Pareto front ----
	double objective = 9999999999999;			// the objective function of the master model returned to this function

	double t1, t2, tTotal;	// to calculate local times
	double t1_loop, t2_loop, tTotal_loop;	// to calculate the time of each iteration
	double t1_CG, t2_CG, tTotal_CG;	// to calculate the time of each iteration
	double t1_Pricing, t2_Pricing, tTotal_Pricing;	// to calculate the time of each iteration
	double t1_BCG, t2_BCG, tTotal_BCG;	// to calculate the time of each iteration
	double timeInFunc;

	vector < double > compTime_CPLEX ( 10 , 0);

	double  compTime_CG = 0;
	double  compTime_BCG;
	double  compTime_Pricing;
	double  compTime_Iter;
	double  comp_Time_PS= 0;

	double deltaF_at_out;
	double deltaF_st_out;
	double deltaF_xt_out;
	double deltaF_wt_out;

	bool stopCriterion = 0;					// 0: do not stop; 1: stop
	bool successfulCriterion = 0;			// 0: not successful; 1: successful. it would the also the output of final heuristc

	bool flag_alarm = 0;					// to show the maste is in the last iterations or not
	bool flag_optimality = 0;
	bool flag_pricing_run = 1;
	double pricing_bestObj;
	double computeGradientTime = 0;

	bool isInserted_MOCG;
	bool isInserted_MOCG_extreme;
	vector < int > removedParetoSolution;
	int   tempInt2;

	LB_struct 	LB_point_50;
	bool 		flag_insert_LB_LPF;

	bool flag_closedAperture = 0;

	char logname[500]; 			// to sett name for text files


	vector < int > structObjs = myData.get_itsActStructObj();

	// Blocked plan: the RMP after the first aperture of the first initial plan; new plans of the
	// independent-column strategies (20/21) start from it (MyData::addPlan_independentColumns)
	itsBlockedPlan= Plan(0, myData.get_itsNbSectors(), myData.get_itsNbTissues() , myData.get_nbObjects() );
	itsBlockedPlan.set_itemWeight(myData.get_itsPlans_copy(0).get_ItemWeight());
	itsBlockedPlan.set_ItemID(myData.get_itsPlans_copy(0).get_ItemID());
	itsBlockedPlan.set_itemWeight_struct_s(myData.get_itsPlans_copy(0).get_itemWeight_struct_s());
	itsBlockedPlan.set_itemWeight_o(myData.get_itsPlans_copy(0).get_itemWeight_o());

	itsBlockedPlan.set_itsNorOverWeight(myData.get_itsPlans_copy(0).get_itsNorOverWeight());
	itsBlockedPlan.set_itsTumorOverWeight(myData.get_itsPlans_copy(0).get_itsTumorOverWeight());
	itsBlockedPlan.set_itsTumorUnderWeight(myData.get_itsPlans_copy(0).get_itsTumorUnderWeight());

	itsBlockedPlan.resize_its_Actobj_s(myData.get_itsNbTissues());
	itsBlockedPlan.resize_its_Actobj_s_select(structObjs.size());
	itsBlockedPlan.resize_its_obj_o( myData.get_nbObjects() );
	itsBlockedPlan.resize_its_ActLB_s(myData.get_itsNbTissues());
	itsBlockedPlan.resize_its_ActLB_s_select(structObjs.size());
	itsBlockedPlan.resize_its_LB_o( myData.get_nbObjects() );

	itsBlockedPlan_flag = 0; // set to 1 once the blocked plan has been stored


	int objidx;
	vector < int > 	itsActStructObj = myData.get_itsActStructObj();

	vector < Object > itsObjects = myData.get_itsObjects();
	int nbObjects = itsObjects.size();


	// dual Parameters
	bool dualGetFlag; 		// 1: get dual results in master model; 0: do not get.

	//  pricing parameters
	int nbThreads = myData.get_parameter().get_itsNbThreads();
	double initialDualRatio[1];

	//  master parameters


	vector < DVHobj > points_CG;

	std::set <int> NonImpPoints = {};

	vector < double > tempVec1;
	vector < double > tempWeight1;
	vector < double > tempWeight2;

	pareto_MOCG_plan.resize(0);

	// Pareto sets: all points, ESN points (upper Pareto front), all points with lower-bound lines
	pareto_MOCG_total = Pareto_MOCG(1000, myData.get_nbObjects());
	pareto_MOCG_total.set_itsActStructObj(structObjs);

	pareto_MOCG_total_extreme = Pareto_MOCG(2000, myData.get_nbObjects());
	pareto_MOCG_total_extreme.set_itsActStructObj(structObjs);

	pareto_MOCG_general = Pareto_MOCG(3000, myData.get_nbObjects());
	pareto_MOCG_general.set_itsActStructObj(structObjs);

	// lower Pareto front initialised with the two axes (lower bound 0 for weights (0,1) and (1,0))
	if (myData.get_parameter().get_flag_lowerParetoFront() == 1)
	{
		tempVec1 = {0.0,0.0};
		tempWeight1 = {0,1};
		tempWeight2 = {1,0};

		pareto_MOCG_total_extreme.insert_LB_o(tempVec1, tempWeight1);
		pareto_MOCG_total_extreme.insert_LB_o(tempVec1, tempWeight2);

		pareto_MOCG_general.insert_LB_o(tempVec1, tempWeight1);
		pareto_MOCG_general.insert_LB_o(tempVec1, tempWeight2);

		Vec2 point_intersect;
		Line2 tempLine1, tempLine2;

		tempLine1 = pareto_MOCG_general.get_LB_points(0).get_LB_line_II();
		tempLine2 = pareto_MOCG_general.get_LB_points(1).get_LB_line_II();

		point_intersect = tempLine1.intersection(tempLine2);
		activePoints.push_back(point_intersect);
		activePoints_line1.push_back(0);
		activePoints_line2.push_back(1);

		itsLowerParetoFront = LowerParetoFront(pareto_MOCG_general.get_LB_points(0), pareto_MOCG_general.get_LB_points(1));
	}

	vector < double >  tempObj_MOCG(myData.get_itsNbTissues());
	RowVector_double tempObj_MOCG2 (myData.get_itsNbTissues());

	vector < double >  tempObj_MOCG_o(myData.get_nbObjects());
	RowVector_double tempObj_MOCG2_o (myData.get_nbObjects());


	// ---- Output files (Instance_<series>_<case>_..._*.log in PCG_RESULTS_DIR) ----

	snprintf(logname, sizeof(logname), "%s/Instance_%d_%d_%d_%d_%d_%d_%d_%f_%f_%f_Iterations_solveBCG.log", pcgResultsDir(),
							argum_series, itscaseIdx,
							myData.get_parameter().get_probNum(),
							myData.get_parameter().get_itsStrategy(),
							myData.get_parameter().get_arcLength(), myData.get_nbPlan(),
							myData.get_its_PS_surf_strategy() ,  myData.get_itsEpsilon_PS(), myData.get_itsPhi_initial_PS(), myData.get_parameter().get_its_PS_PCG_reduceRatio());
	ofstream IterationFile(logname, std::ofstream::out | std::ofstream::app);

	snprintf(logname, sizeof(logname), "%s/Instance_%d_%d_%d_%d_%d_%d_%d_%f_%f_%f_IterationsCompTime_solveBCG.log", pcgResultsDir(),
					argum_series, itscaseIdx,
							myData.get_parameter().get_probNum(),
							myData.get_parameter().get_itsStrategy(),
							myData.get_parameter().get_arcLength(), myData.get_nbPlan(),
							myData.get_its_PS_surf_strategy() ,  myData.get_itsEpsilon_PS(), myData.get_itsPhi_initial_PS()	,  myData.get_parameter().get_its_PS_PCG_reduceRatio());
	ofstream IterationCompTimeFile(logname, std::ofstream::out | std::ofstream::app);
	if ( IterationCompTimeFile.is_open() )
		IterationCompTimeFile << "Iter. # \t \t Pricing_Time \t BCG Time \t Iter Time (Sec) \t Cum Time (Sec) \t \t  Obj value \t \t  Iter Aperture Gen. \t nb Aperture Total \t nb NonZero Apertures \n " ;

	snprintf(logname, sizeof(logname), "%s/Instance_%d_%d_%d_%d_%d_%d_%d_%f_%f_%f_IterationsCompTime_detail_BCG.log", pcgResultsDir(),
				argum_series, itscaseIdx,
							myData.get_parameter().get_probNum(),
							myData.get_parameter().get_itsStrategy(),
							myData.get_parameter().get_arcLength(), myData.get_nbPlan(),
							myData.get_its_PS_surf_strategy() ,  myData.get_itsEpsilon_PS(), myData.get_itsPhi_initial_PS()	, myData.get_parameter().get_its_PS_PCG_reduceRatio());
	ofstream CompTimeDetailsFile(logname, std::ofstream::out | std::ofstream::app);
	if ( CompTimeDetailsFile.is_open() )
		CompTimeDetailsFile << "CompTimeDetailsFile \n " ;

	snprintf(logname, sizeof(logname), "%s/Instance_%d_%d_%d_%d_%d_%d_%d_%f_%f_%f_ParetoSurface_detail_BCG.log", pcgResultsDir(),
				argum_series, itscaseIdx,
							myData.get_parameter().get_probNum(),
							myData.get_parameter().get_itsStrategy(),
							myData.get_parameter().get_arcLength(), myData.get_nbPlan(),
							myData.get_its_PS_surf_strategy() ,  myData.get_itsEpsilon_PS(), myData.get_itsPhi_initial_PS()	, myData.get_parameter().get_its_PS_PCG_reduceRatio());
	ofstream PS_DetailsFile(logname, std::ofstream::out | std::ofstream::app);
	if ( PS_DetailsFile.is_open() )
		PS_DetailsFile << "PS_DetailsFile \n \n" ;

	snprintf(logname, sizeof(logname), "%s/Instance_%d_%d_%d_%d_%d_%d_%d_%f_%f_%f_ParetoSurface_total.log", pcgResultsDir(),
				argum_series, itscaseIdx,
							myData.get_parameter().get_probNum(),
							myData.get_parameter().get_itsStrategy(),
							myData.get_parameter().get_arcLength(), myData.get_nbPlan() ,
							myData.get_its_PS_surf_strategy() ,  myData.get_itsEpsilon_PS(), myData.get_itsPhi_initial_PS()	, myData.get_parameter().get_its_PS_PCG_reduceRatio());
	ofstream PS_total_File(logname, std::ofstream::out | std::ofstream::app);
	if ( PS_total_File.is_open() )
		PS_total_File << "PS_total_File \n \n" ;

	snprintf(logname, sizeof(logname), "%s/Instance_%d_%d_%d_%d_%d_%d_%d_%f_%f_%f_ParetoSurface_total_extreme.log", pcgResultsDir(),
				argum_series, itscaseIdx,
							myData.get_parameter().get_probNum(),
							myData.get_parameter().get_itsStrategy(),
							myData.get_parameter().get_arcLength(), myData.get_nbPlan() ,
							myData.get_its_PS_surf_strategy() ,  myData.get_itsEpsilon_PS(), myData.get_itsPhi_initial_PS()	, myData.get_parameter().get_its_PS_PCG_reduceRatio());
	ofstream PS_total_Extreme_File(logname, std::ofstream::out | std::ofstream::app);
	if ( PS_total_Extreme_File.is_open() )
		PS_total_Extreme_File << "PS_total_Extreme_File \n \n" ;

	snprintf(logname, sizeof(logname), "%s/Instance_%d_%d_%d_%d_%d_%d_%d_%f_%f_%f_ParetoSurface_total_general.log", pcgResultsDir(),
				argum_series, itscaseIdx,
							myData.get_parameter().get_probNum(),
							myData.get_parameter().get_itsStrategy(),
							myData.get_parameter().get_arcLength(), myData.get_nbPlan() ,
							myData.get_its_PS_surf_strategy() ,  myData.get_itsEpsilon_PS(), myData.get_itsPhi_initial_PS(), myData.get_parameter().get_its_PS_PCG_reduceRatio()	);
	ofstream PS_total_general_File(logname, std::ofstream::out | std::ofstream::app);
	if ( PS_total_general_File.is_open() )
		PS_total_general_File << "PS_total_general_File \n \n" ;

	time_t rawtime;
	struct tm * timeinfo;
	char buffer[80];

	time (&rawtime);
	timeinfo = localtime(&rawtime);

	strftime(buffer,sizeof(buffer),"%d-%m-%Y %H:%M:%S",timeinfo);
	std::string str(buffer);

	// run header and per-iteration details
	snprintf(logname, sizeof(logname), "%s/Instance_%d_%d_%d_%d_%d_%d_Iterations_BCG.log", pcgResultsDir(), argum_series, itscaseIdx,
							myData.get_parameter().get_probNum(),
							myData.get_parameter().get_itsStrategy(),
							myData.get_parameter().get_arcLength(), myData.get_nbPlan());
	ofstream BCG_DetailsFile(logname, std::ofstream::out | std::ofstream::app);

	// Per-iteration trace of the column-generation runs of the initial plans
	// (used for Tables 2-3 / Appendix H: values at given time levels).
	snprintf(logname, sizeof(logname), "%s/Instance_%d_%d_%d_trace.csv", pcgResultsDir(), argum_series, itscaseIdx,
							myData.get_parameter().get_probNum());
	ofstream TraceFile(logname, std::ofstream::out | std::ofstream::trunc);
	TraceFile << "plan,iteration,wall_time_s,pricing_time_s,rmp_time_s,objective,lower_bound,total_columns,nonzero_columns\n";
	double tracePricing = 0, traceRMP = 0;
	if ( BCG_DetailsFile.is_open() )
	{
		BCG_DetailsFile << "BCG_DetailsFile \n ********************* \n " ;
		BCG_DetailsFile << "Date: \t " << str << "\n";
		BCG_DetailsFile << "********************* \n \n" ;

		BCG_DetailsFile << "\t Series = " << argum_series << "\n";
		BCG_DetailsFile << "\t itscaseIdx = " << itscaseIdx << "\n";
		BCG_DetailsFile << "\t probNum = " << myData.get_parameter().get_probNum() << "\n";
		BCG_DetailsFile << "\t Strategy = " << myData.get_parameter().get_itsStrategy() << "\n";
		BCG_DetailsFile << "\t nb Plan  = " <<  myData.get_nbPlan() << "\n";
		BCG_DetailsFile << "\t PS surf strategy  = " <<  myData.get_its_PS_surf_strategy() << "\n";
		BCG_DetailsFile << "\t ideal gap (epsiolon)  = " <<  myData.get_itsEpsilon_PS() << "\n";
		BCG_DetailsFile << "\t initial  taget distance (Phi)  = " <<  myData.get_itsPhi_initial_PS() << "\n";
		BCG_DetailsFile << "\t PCG Reduce target ratio  = " <<  myData.get_parameter().get_its_PS_PCG_reduceRatio() << "\n";

		BCG_DetailsFile << "\n *********************** \n " << "\n";
		BCG_DetailsFile << "\n Parameters: \n " << "\n";

		BCG_DetailsFile << "\t Max Iterations = \t " << myData.get_parameter().get_itsMaxIter() << "\n";
		BCG_DetailsFile << "\t doseRate_MAX = \t " << myData.get_parameter().get_doseRate_MAX2() << "\n";
		BCG_DetailsFile << "\t argument 4 (fixed) = " << myData.get_parameter().get_arcLength() << "\n";

		if (algorithmId == 2) // BCG
			BCG_DetailsFile << "Solving Approahc is Blended Conditional Gradient (BCG) Algorithm. \n ";
		else if (algorithmId == 1) // Frank wolf
			BCG_DetailsFile << "Solving Approahc is Frank-Wolfe (FW) Algorithm. \n ";
		else if (algorithmId == 3) // CPLEX
			BCG_DetailsFile << "Solving Approahc is CPLEX algorithm. \n";
	}
	else{
		std::cout << "Error: Could not open BCG_DetailsFile" << std::endl;
		exit(1);
	}


	compTime = 0;

	int nbNonZeroGamma;

	myData.clear_AlgParam();


	/* Start CG-Heuristic Algorithm*/

	std::cout << std::endl << "[Alg. 5] Column Generation: " << std::endl;
	std::cout << "************************************** \n" << std::endl;

	// ---- Voxel sampling, RMP and pricing ----
	AperturePricing prProblem(myData);

	BCG mrBCG(myData);

	// Voxel sample: read the stored sample if present, otherwise draw it
	// (per-structure sampling rates from the configuration file).
	if (myData.get_parameter().get_flag_Agg_Generate() == 1 || !mrBCG.read_voxelAgg(myData.get_itsFolderName()))
	{
		t1 = getWallTime();
		mrBCG.sampleVoxels();
		mrBCG.setClusterRepresentatives(myData.get_pGrandDoseDepos_Row(), myData.get_itsNbDimVoxels() );
		t2 = getWallTime();
		cout << fixed << "\n \t Voxel sampling : " << "  Wall clock time (Sec.) = " << t2 - t1 << std::endl;
	}

	BCG_DetailsFile << "\n \n ============================ " << "\n";
	std::cout << "\n \n ============================ " << "\n";

	BCG_DetailsFile << "nb total voxels in Model = " << mrBCG.get_voxelAgg_size() << "\n";
	std::cout  << "# total voxels in Model = " << mrBCG.get_voxelAgg_size() << "\n";
	BCG_DetailsFile << "nb total voxels in Evaluation = " <<  mrBCG.get_voxelRepresentative_Int_j_NNZ() <<"\n";
	std::cout  << "# total voxels in Evaluation = " << mrBCG.get_voxelRepresentative_Int_j_NNZ() << "\n";

	BCG_DetailsFile << "\n \n ============================ " << "\n";
	std::cout  << "\n \n ============================ " << "\n";

	// Building master model
	if ( algorithmId == 3)   // using CPLEX
		mrBCG.buildRMP_CPLEX();
	else
		mrBCG.buildRMP();

	myData.update_sector_pDoseDepos_dense(mrBCG.get_voxelAgg_size(), mrBCG.get_voxelOriginRepresentative_Int_j() );

	std::cout << "End of buildModelMaster_MOCG. " << std::endl;

	vector < DVHobj > 	initial_DVHObj = myData.get_itsDVHObj();

	int itemCounter;
	double t1_InitialPlans, t2_InitialPlans, tTotal_InitialPlans;
	t1_InitialPlans = getWallTime();

	std::cout << " PS_surf_strategy = " <<myData.get_its_PS_surf_strategy()
					<< "\t itsPhi_initial_PS =  " << myData.get_itsPhi_initial_PS()
					<< "\t itsEpsilon_PS = " << myData.get_itsEpsilon_PS() << std::endl;

	std::cout << "\n Beginning of three initial points. " << std::endl;

	// ---- Initial plans: column generation for each weight vector of the configuration file ----
	for (int planCounter = 0; planCounter < myData.get_nbPlan(); planCounter++)
	{

		if (myData.get_parameter().get_flag_ParetoSurface() == 0)	// single weight vector: no target distance,
			myData.get_itsPlans(planCounter).set_itsTargetPhi(0);		// CG runs to its stopping rule / time limit
		else if (myData.get_its_PS_surf_strategy() == 10 || myData.get_its_PS_surf_strategy() == 20) // depth strategy: phi = epsilon
			myData.get_itsPlans(planCounter).set_itsTargetPhi(myData.get_itsEpsilon_PS());
		else  // breadth and Fixed-Weight strategies: phi = phi0
			myData.get_itsPlans(planCounter).set_itsTargetPhi(myData.get_itsPhi_initial_PS());

		std::cout << "\n \t IIIIIIIIII - planCounter = " << planCounter
						<< "\t Target Phi = " <<  myData.get_itsPlans(planCounter).get_itsTargetPhi()
						<< "\t Plan size =  " << myData.get_nbPlan()
						<< "\t itemWeight size = " << myData.get_itsPlans(planCounter).get_nb_ItemWeight()
						<< "\t itemWeight_o size = " << myData.get_itsPlans(planCounter).get_nb_itemWeight_o()
						<< std::endl;

		// structure weights and penalties of the plan; empty RMP with the plan's objective
		for ( itemCounter = 0 ; itemCounter < myData.get_itsNbTissues(); itemCounter++)
		{

			myData.get_tissue_mutable(itemCounter).set_itsWeight(myData.get_itsPlans(planCounter).get_ItemWeight(itemCounter));
		}

		myData.get_itsPlans(planCounter).resize_its_Actobj_s(myData.get_itsNbTissues());
		myData.get_itsPlans(planCounter).resize_its_obj_o(myData.get_nbObjects());
		myData.get_itsPlans(planCounter).resize_its_Actobj_s_select(structObjs.size());

		myData.get_itsPlans(planCounter).resize_its_ActLB_s(myData.get_itsNbTissues());
		myData.get_itsPlans(planCounter).resize_its_LB_o(myData.get_nbObjects());
		myData.get_itsPlans(planCounter).resize_its_ActLB_s_select(structObjs.size());

		myData.get_itsPlans(planCounter).update_itsWeightsStruct_s_II(structObjs, itsObjects);

		myData.get_parameter().set_penaltyOverDose(myData.get_itsPlans(planCounter).get_itsNorOverWeight());
		myData.get_parameter().set_penaltyUnderDose(myData.get_itsPlans(planCounter).get_itsTumorUnderWeight());
		myData.get_parameter().set_penaltyOverDoseTumor(myData.get_itsPlans(planCounter).get_itsTumorOverWeight());


		initialDualRatio[0] = 0;

		if ( algorithmId == 3)   // using CPLEX
		{
			mrBCG.resetRMP_CPLEX(myData, planCounter, flag_closedAperture);
			mrBCG.setPlanObjective_CPLEX(planCounter);
		}
		else
		{
			mrBCG.resetRMP(myData, planCounter, flag_closedAperture);
			mrBCG.setPlanObjective(planCounter);
		}

		pareto_MOCG_plan.push_back(Pareto_MOCG(planCounter, myData.get_nbObjects()));
		pareto_MOCG_plan[pareto_MOCG_plan.size()-1].set_itsActStructObj(structObjs);
		pareto_MOCG_plan[pareto_MOCG_plan.size()-1].set_itsObjects(itsObjects);

		t1_CG = getWallTime();
		tracePricing = 0; traceRMP = 0;


		flag_pricing = 0;
		bool flag_apertureAdd = 0;

		for ( itemCounter = 0 ; itemCounter < myData.get_itsNbTissues(); itemCounter++)
		{
			std::cout << "\t \t " << itemCounter << "\t"  << myData.get_itsPlans(planCounter).get_ItemWeight(itemCounter) << "\n";
		}
		std::cout << "\t \t " << "itsNorOverWeight=" << "\t"  << myData.get_itsPlans(planCounter).get_itsNorOverWeight() << "\n";
		std::cout << "\t \t " << "itsTumorOverWeight=" << "\t"  << myData.get_itsPlans(planCounter).get_itsTumorOverWeight() << "\n";
		std::cout << "\t \t " << "itsTumorUnderWeight= "<< "\t"  << myData.get_itsPlans(planCounter).get_itsTumorUnderWeight() << "\n";

		if (myData.get_itsPlans(planCounter).get_itsDVHObj().size() == 0)
		{
			myData.get_itsPlans(planCounter).set_itsDVHObj(initial_DVHObj);
		}

		int nbIteration = 1; 			// nb of iteration
		stopCriterion = 0;

		if ( IterationFile.is_open() ) 	{
			while (!stopCriterion) 	{	// one column-generation iteration

				t1_loop = getWallTime();
				newApertures.clear();

				for (int aIdx = 0; aIdx < compTime_CPLEX.size() - 1; aIdx++)
					compTime_CPLEX[aIdx] = 0;

				// first iteration of the plan: price one aperture (beam angle 0) with initial duals
				// (penalty for healthy voxels, 0 for targets); CG-FW / CG-BCG: x = doseRate_MAX on it
				if (flag_closedAperture == 0)	{

					flag_pricing = 1;

					for (int l = 0; l < ARRAY_SIZE(initialDualRatio); l++)
					{
						std::cout << "\t Initial_dualValues. " << std::endl;


						initial_dualValues_dense( myData.get_itsPlans(planCounter).get_itsNorOverWeight(),
								-myData.get_itsPlans(planCounter).get_itsTumorUnderWeight() * initialDualRatio [l], myData, mrBCG);

						std::cout << "\t Pricing . " << std::endl;

						t1 = getWallTime();
						pricing_aperture(myData, nbIteration, IterationFile, IterationCompTimeFile, prProblem, computeGradientTime);

						t2 = getWallTime();
						tTotal = t2 - t1;
						compTime += tTotal;

						compTime_CPLEX [0] = computeGradientTime;
						compTime_CPLEX [1] = tTotal - computeGradientTime;

						if (newApertures.size() > 1 )
						{
							std::cout << "nb new columns more than 1 !. We stop here to see what happened. " << std::endl;
							exit(1);
						}

						newApertures[0].calcul_itsVoxelEffect_Total(myData.get_sector(newApertures[0].get_itsSec()));

						t1 = getWallTime();

						// add the aperture as the first RMP column
						mrBCG.prepareApertureColumn(newApertures[0]);

						t2 = getWallTime();
						tTotal = t2 - t1;
						compTime_CPLEX [2] = tTotal;

						mrBCG.prepareApertureColumn_allVoxels(newApertures[0]);

						if (algorithmId == 3)
						{
							t1 = getWallTime();

							mrBCG.addApertureColumn_CPLEX(newApertures, nbIteration);

							t2 = getWallTime();
							tTotal = t2 - t1;
							compTime_CPLEX [3] = tTotal;

							mrBCG.addApertureColumn_allVoxels_CPLEX(newApertures, nbIteration);

						}
						else {

							mrBCG.addApertureColumn(newApertures, nbIteration);

							mrBCG.addApertureColumn_allVoxels(newApertures, nbIteration);

							mrBCG.set_mpGamma(0, myData.get_parameter().get_doseRate_MAX());
							mrBCG.get_gamma(0).setV1(myData.get_parameter().get_doseRate_MAX());

							mrBCG.resize_mpGamma_dense(1);
							mrBCG.set_mpGamma_dense(0, myData.get_parameter().get_doseRate_MAX());

							objective = mrBCG.evaluateObjective(mrBCG.get_mpGamma_dense());

							mrBCG.set_mpObj(objective);
						}
					}

					newApertures.clear();

					myData.get_itsPlans(planCounter).add_itsApertures(mrBCG.get_mpPoolApertures(mrBCG.get_size_mpPoolApertures()-1).get_itsIndex());
					myData.get_itsPlans(planCounter).add_itsSectorApertures(mrBCG.get_mpPoolApertures(mrBCG.get_size_mpPoolApertures()-1).get_itsSec(), mrBCG.get_mpPoolApertures(mrBCG.get_size_mpPoolApertures()-1).get_itsIndex());

					std::cout << "\t Plan nb aperture = " << myData.get_itsPlans(planCounter).get_nb_itsApertures()
								<< "\t last added apperture =  " <<  	myData.get_itsPlans(planCounter).get_itsApertures(myData.get_itsPlans(planCounter).get_nb_itsApertures()-1)
								<< std::endl;

					flag_pricing = 0;
					flag_closedAperture = 1;

				}
				else if ( algorithmId == 3 )
				{
					// algorithm 3: pricing with the duals of the previous CPLEX solve

					t1 = getWallTime();

					std::cout << "Run Pricing in CPLEX mode = " << std::endl;
					pricing_aperture(myData, nbIteration, IterationFile, IterationCompTimeFile, prProblem, computeGradientTime);

					t2 = getWallTime();
					tTotal_Pricing = t2 - t1;

					compTime_CPLEX [0] = computeGradientTime;
					compTime_CPLEX [1] = tTotal_Pricing - computeGradientTime;

					if (newApertures.size() > 1 )
					{
						std::cout << "nb new columns more than 1 !. We stop here to see what happened. " << std::endl;
						exit(1);
					}

					if ( newApertures.size() > 0 )
					{

						pricing_bestObj = newApertures[0].get_itsObj();
						if (pricing_bestObj >= 0 )
							flag_optimality = 1;
						else{

							newApertures[0].present_aperture();
							newApertures[0].present_path();
							newApertures[0].present_path_shape(myData.get_beam().get_itsNbCol());

							newApertures[0].calcul_itsVoxelEffect_Total(myData.get_sector(newApertures[0].get_itsSec()));

							t1  = getWallTime();

							mrBCG.prepareApertureColumn(newApertures[0]);

							t2 = getWallTime();
							tTotal = t2 - t1;
							compTime_CPLEX [2] = tTotal;

							mrBCG.prepareApertureColumn_allVoxels(newApertures[0]);

							t1  = getWallTime();

							mrBCG.addApertureColumn_CPLEX(newApertures, nbIteration);

							t2 = getWallTime();
							tTotal = t2 - t1;
							compTime_CPLEX [3] = tTotal;

							mrBCG.addApertureColumn_allVoxels_CPLEX(newApertures, nbIteration);

							myData.get_itsPlans(planCounter).add_itsApertures(mrBCG.get_mpPoolApertures(mrBCG.get_size_mpPoolApertures()-1).get_itsIndex());
							myData.get_itsPlans(planCounter).add_itsSectorApertures(mrBCG.get_mpPoolApertures(mrBCG.get_size_mpPoolApertures()-1).get_itsSec(), mrBCG.get_mpPoolApertures(mrBCG.get_size_mpPoolApertures()-1).get_itsIndex());
							std::cout << "Plan nb aperture = " << myData.get_itsPlans(planCounter).get_nb_itsApertures() << "\t last added apperture =  " <<  	myData.get_itsPlans(planCounter).get_itsApertures(myData.get_itsPlans(planCounter).get_nb_itsApertures()-1) << std::endl;

						}

						newApertures.clear();

					}

					compTime += tTotal;
					CompTimeDetailsFile << "CG : iteration = " <<  nbIteration << "\t pricing time = " << tTotal << "\t cumulative time  = " << compTime << "\n";
					std::cout << " newApertures.size = " <<  newApertures.size() << std::endl;

				}

				// RMP step, first part (CG-FW / CG-BCG: active set, a_t / s_t, pricing duals;
				// CPLEX: solve the RMP)
				t1 = getWallTime();

				dualGetFlag = 1;
				
				if (algorithmId == 1) // Frank wolf
				{
					cout << "\n \t [FW Model]: \t # Total Apertures = " << mrBCG.get_size_mpPoolApertures() << "\t";

					objective = mrBCG.fwStep_beforePricing(dualValues, dualGetFlag, flag_alarm,
														  voxelDose_vUp_Normal, voxelDose_vLow_Tumor,
														  voxelDose_Z, nbIteration,  BCG_DetailsFile, timeInFunc);
				}
				else if (algorithmId == 2) // BCG (pricing may be skipped)
				{
					cout << "\n \t [BCGSP Model]: \t # Total Apertures = " << mrBCG.get_size_mpPoolApertures() << "\t";
					objective = mrBCG.bcgStep_beforePricing(dualValues, dualGetFlag, flag_alarm,
														  voxelDose_vUp_Normal, voxelDose_vLow_Tumor,
														  voxelDose_Z, nbIteration,  BCG_DetailsFile,
														  flag_pricing_run, timeInFunc, IterationFile);
				}
				else if (algorithmId == 3) // CPLEX
				{
					cout << "\n \t [CPLEX Model]: \t # Total Apertures = " << mrBCG.get_size_mpPoolApertures() << "\t";

					objective = mrBCG.cplexStep(dualValues, dualGetFlag, flag_alarm,
										  voxelDose_vUp_Normal, voxelDose_vLow_Tumor,
										  voxelDose_Z, nbIteration , newApertures[0],
										  flag_apertureAdd,  newApertures.size() ,
										  deltaF_at_out, deltaF_st_out,
										  deltaF_xt_out, deltaF_wt_out, BCG_DetailsFile,
										  flag_optimality, flag_pricing_run, planCounter);
				}

				// store the blocked plan (first plan, first iteration)
				if (itsBlockedPlan_flag == 0)
				{

					for (int objidx2 = 0; objidx2 < itsActStructObj.size(); objidx2++)
					{

						objidx = itsActStructObj[objidx2];

						itsBlockedPlan.set_its_obj_s(objidx, mrBCG.transfer_obj_s(objidx));
						itsBlockedPlan.set_its_LB_s(objidx, mrBCG.get_value_LB_s(objidx));

						itsBlockedPlan.set_its_Actobj_s(objidx, mrBCG.transfer_obj_s(objidx));
						itsBlockedPlan.set_its_ActLB_s(objidx, mrBCG.get_value_LB_s(objidx));

					}

					for (int objidx2 = 0; objidx2 < itsObjects.size(); objidx2++)
					{

						itsBlockedPlan.set_its_obj_o(objidx2, mrBCG.transfer_obj_o(objidx2));
						itsBlockedPlan.set_its_LB_o(objidx2, mrBCG.get_value_LB_o(objidx2));

					}

					itsBlockedPlan.add_itsApertures(mrBCG.get_mpPoolApertures(mrBCG.get_size_mpPoolApertures()-1).get_itsIndex());
					itsBlockedPlan.add_itsSectorApertures(mrBCG.get_mpPoolApertures(mrBCG.get_size_mpPoolApertures()-1).get_itsSec(), mrBCG.get_mpPoolApertures(mrBCG.get_size_mpPoolApertures()-1).get_itsIndex());
					itsBlockedPlan.set_mpPoolApertures(mrBCG.get_mpPoolApertures());

					itsBlockedPlan.set_its_dose_value(voxelDose_Z);
					itsBlockedPlan.set_mpGamma_dense(mrBCG.get_mpGamma_dense());

					mrBCG.computePricingDuals(dualValues);
					itsBlockedPlan.set_itsDualValues(dualValues);

					transfer_BCG_To_Plan(mrBCG, itsBlockedPlan);
					itsBlockedPlan.set_nbIterationn(nbIteration);

					itsBlockedPlan.set_itsDVHObj(myData.get_itsPlans(planCounter).get_itsDVHObj_copy());

					itsBlockedPlan_flag = 1;

				}

				t2 = getWallTime();
				tTotal = t2 - t1;
				tTotal_BCG = tTotal;

				if (algorithmId == 3)
					compTime_CPLEX [4] = tTotal;

				tTotal_BCG = timeInFunc;

				cout << "\n \t [BCG time] = " << tTotal_BCG << "\n";

				// CG-FW / CG-BCG: pricing (unless BCG skips it) and RMP step, second part
				if (algorithmId != 3)
				{

					computeGradientTime = 0;
					t1 = getWallTime();
					if (flag_pricing_run == 1)
					{
						std::cout << "\t Run Pricing as flag_pricing_run = " << flag_pricing_run << std::endl;
						pricing_aperture(myData, nbIteration, IterationFile, IterationCompTimeFile, prProblem, computeGradientTime);

					}
					else{
						std::cout << "\t Skip Pricing as flag_pricing_run = " << flag_pricing_run << std::endl;

					}
					t2 = getWallTime();
					tTotal_Pricing = t2 - t1;

					if (newApertures.size() > 1 )
					{
						std::cout << "\t nb new columns more than 1 !. We stop here to see what happened. " << std::endl;
						exit(1);
					}

					if (newApertures.size() > 0 )
						pricing_bestObj = newApertures[0].get_itsObj();

					compTime += tTotal;
					CompTimeDetailsFile << "CG : iteration = " <<  nbIteration << "\t pricing time = " << tTotal << "\t cumulative time  = " << compTime << "\n";

					if ( newApertures.size() > 0 )
					{
						newApertures[0].present_aperture();
						newApertures[0].present_path();
						newApertures[0].present_path_shape(myData.get_beam().get_itsNbCol());

						newApertures[0].calcul_itsVoxelEffect_Total(myData.get_sector(newApertures[0].get_itsSec()));

					}

					t1 = getWallTime();


					if (algorithmId == 1) // Frank wolf
						objective = mrBCG.fwStep_afterPricing(dualValues, dualGetFlag, flag_alarm,
											  voxelDose_vUp_Normal, voxelDose_vLow_Tumor,
											  voxelDose_Z, nbIteration , newApertures[0],
											  flag_apertureAdd,  newApertures.size() ,
											  deltaF_at_out, deltaF_st_out,
											  deltaF_xt_out, deltaF_wt_out, BCG_DetailsFile,
											  flag_optimality, planCounter, timeInFunc);
					else if (algorithmId == 2) // BCG
							objective = mrBCG.bcgStep_afterPricing(dualValues, dualGetFlag, flag_alarm,
											  voxelDose_vUp_Normal, voxelDose_vLow_Tumor,
											  voxelDose_Z, nbIteration , newApertures[0],
											  flag_apertureAdd,  newApertures.size() ,
											  deltaF_at_out, deltaF_st_out,
											  deltaF_xt_out, deltaF_wt_out, BCG_DetailsFile,
											  flag_optimality, flag_pricing_run, planCounter, timeInFunc);

					t2 = getWallTime();
					tTotal_BCG += timeInFunc;
				}

				if (algorithmId == 3){
					mrBCG.computeDoseAllVoxels_CPLEX(voxelDose_Z);
				}
				else{
					mrBCG.computeDoseAllVoxels(voxelDose_Z);
				}

				cout << fixed << "\n \t Solved and Obj = " << objective << "  Wall clock time (Sec.) = " << tTotal << std::endl;

				// objective, Lemma-1 lower bound and gap of the plan
				myData.get_itsPlans(planCounter).set_its_obj(objective);
				myData.get_itsPlans(planCounter).set_its_LB(mrBCG.get_value_LB());
				myData.get_itsPlans(planCounter).set_itsGap(objective - mrBCG.get_value_LB());

				cout  << fixed << "\n \t # Pareto = " << planCounter;
				cout  << fixed << "\n \t Final LB = " << myData.get_itsPlans(planCounter).get_its_LB();
				cout  << fixed << "\n \t Final obj = " << myData.get_itsPlans(planCounter).get_its_obj();
				cout  << fixed << "\n \t Final gap = " << myData.get_itsPlans(planCounter).get_itsGap();
				cout  << fixed << "\n \t Final gap Percentage = " << myData.get_itsPlans(planCounter).get_itsGapPercent();
				cout  << fixed << "\n \t nb_itsAperturesp = " << myData.get_itsPlans(planCounter).get_nb_itsApertures() << "\n";

				compTime_CG += (tTotal_Pricing + tTotal_BCG);
				nbNonZeroGamma = mrBCG.cleanAndCountNonZeroIntensities();
				tracePricing += tTotal_Pricing;
				traceRMP += tTotal_BCG;
				TraceFile << planCounter << "," << nbIteration << "," << (getWallTime() - t1_CG) << ","
				          << tracePricing << "," << traceRMP << "," << objective << "," << mrBCG.get_value_LB() << ","
				          << mrBCG.get_size_mpPoolApertures() << "," << nbNonZeroGamma << "\n";

				for (int aIdx =0 ; aIdx < compTime_CPLEX.size() - 1; aIdx++)
					compTime_CPLEX[compTime_CPLEX.size() - 1]  += compTime_CPLEX[aIdx];

				nbIteration++;
				nbCGIterationsTotal++;

				t2_loop = getWallTime();
				tTotal_loop = t2_loop - t1_loop;

				cout << "\n \t [Loop] Finished. Total Wall clock time (Sec.) = " << tTotal_loop << std::endl;

				// Stopping test: iteration limit, maximum number of non-zero columns or of columns,
				// no improving aperture at an optimal x, time limit, or gap <= target phi of the plan

				std::cout << "\n \t nbIteration  = "  << nbIteration
								<< "\t maxIter = " << myData.get_parameter().get_itsMaxIter()
								<< "\t nbNonZeroGamma = " << nbNonZeroGamma
								<< std::endl;

				if ( nbIteration > myData.get_parameter().get_itsMaxIter()
					|| nbNonZeroGamma >= myData.get_parameter().get_itsMAxNNZcol()
					|| (pricing_bestObj >= 0 && flag_optimality == 1)
					|| (mrBCG.get_gamma_size() >= myData.get_parameter().get_itsMaxCol_Initial())
					|| ((getWallTime() - t1_CG) >= myData.get_parameter().get_its_PS_MaxTime())  // Time
					|| iterationLimitReached()  // --max-iterations
					|| (myData.get_itsPlans(planCounter).get_itsGap() <= myData.get_itsPlans(planCounter).get_itsTargetPhi())  // target distance
				   )
				{
					if (nbIteration > myData.get_parameter().get_itsMaxIter())
					{
						cout << "\n \t Finishing Column Generation because nbIteration is violated  " << nbIteration << " > " << myData.get_parameter().get_itsMaxIter() << endl;

					}
					if (newApertures.size() == 0)
					{
						cout <<  "\n \t Finishing Column Generation because there is no new column. " << endl;

					}
					if (nbNonZeroGamma >= myData.get_parameter().get_itsMAxNNZcol())
					{
						cout <<  "\n \t max non zero columns are obtained . " << endl;

					}
					if (mrBCG.get_gamma_size() >= myData.get_parameter().get_itsMaxCol_Initial())
					{
						cout <<  "\n \t the current solution is optimal for case 5 and the number of initial columns are maximum. " << endl;
					}

					if ((getWallTime() - t1_CG) >= myData.get_parameter().get_its_PS_MaxTime() )
					{
						cout <<  "\n \t the Time is over. " << endl;
					}
					if (iterationLimitReached())
						cout << "\n \t the iteration limit (--max-iterations) is reached. " << endl;

					if (myData.get_itsPlans(planCounter).get_itsGap() <= myData.get_itsPlans(planCounter).get_itsTargetPhi())
					{
						cout <<  "\n \t the current solution is Phi close to optimal  " << endl;

					}

					if (myData.get_itsPlans(planCounter).get_itsGapPercent() <=
					myData.get_parameter().get_itsEpsilon_Percent_PS())
					{
						cout <<  "\n \t the current solution is % epsilon close to optimal  " << endl;

					}

					if (flag_optimality == 1)
					{
						cout <<  "\n \t the current solution is optimal for case 5 and there is also no improving column. " << endl;

					}

					stopCriterion = 1;

					break;

				}

			}
		}

		// end of column generation for this plan: final dose and objective; store objectives and
		// lower bounds, insert the point into the Pareto sets and its lower-bound line into the LPF
		t2_CG = getWallTime();
		tTotal_CG = t2_CG - t1_CG;
		cout << "\n \t column generation wall clock time (Sec.) = " << tTotal_CG << std::endl;

		if (algorithmId == 3)
		{
			mrBCG.computeDoseAllVoxels_CPLEX(voxelDose_Z);
		}
		else
		{
			mrBCG.computeDoseAllVoxels(voxelDose_Z);

			objective = mrBCG.updateViolationsAndObjective(mrBCG.get_mpGamma_dense(), 1, 1);
		}

		myData.get_itsPlans(planCounter).set_its_obj(objective);

		std::cout << "\n \t plan = " << planCounter
					<< "\n \t # apertures =  "<< myData.get_itsPlans(planCounter).get_nb_itsApertures()
					<< "\n \t mrBCG Gamma size = " << mrBCG.get_mpGamma_size()
					<< std::endl;

		if (algorithmId == 2 && myData.get_parameter().get_flag_ParetoSurface() == 1)
		{
			cout  << fixed << "\n \t Final LB = " << myData.get_itsPlans(planCounter).get_its_LB() ;
			cout  << fixed << "\n \t Final obj = " << objective ;
			cout  << fixed << "\n \t Final gap = " << objective - mrBCG.get_value_LB() << "\n";
			cout << fixed <<  "\n \t target Phi =  " << myData.get_itsPlans(planCounter).get_itsTargetPhi() << endl;

			myData.get_itsPlans(planCounter).set_its_LB(mrBCG.get_value_LB());
			myData.get_itsPlans(planCounter).set_itsGap(objective - mrBCG.get_value_LB());

			double avg_LB = 0;

			// reset tempObj_MOCG elements to zero
			std::fill(tempObj_MOCG.begin(), tempObj_MOCG.end(), 0);
			std::fill(tempObj_MOCG_o.begin(), tempObj_MOCG_o.end(), 0);
			tempObj_MOCG2.setZero();
			tempObj_MOCG2_o.setZero();

			for (int objidx2 = 0; objidx2 < itsActStructObj.size() ; objidx2++)
			{

				objidx = itsActStructObj[objidx2];

				myData.get_itsPlans(planCounter).set_its_obj_s(objidx, mrBCG.transfer_obj_s(objidx));
				myData.get_itsPlans(planCounter).set_its_LB_s(objidx, mrBCG.get_value_LB_s(objidx));
				myData.get_itsPlans(planCounter).set_its_LB_s2(objidx, mrBCG.get_value_LB_s2(objidx));

				myData.get_itsPlans(planCounter).set_its_Actobj_s(objidx, mrBCG.transfer_obj_s(objidx));
				myData.get_itsPlans(planCounter).set_its_ActLB_s(objidx, mrBCG.get_value_LB_s(objidx));

				avg_LB += myData.get_itsPlans(planCounter).get_its_LB_s(objidx) * myData.get_tissue(objidx).get_itsWeight();

				tempObj_MOCG[objidx] = myData.get_itsPlans(planCounter).get_its_obj_s(objidx);
				tempObj_MOCG2[objidx] = myData.get_itsPlans(planCounter).get_its_obj_s(objidx);
			}

			for (int objidx = 0; objidx < nbO ; objidx++)
			{

				myData.get_itsPlans(planCounter).set_its_obj_o(objidx, mrBCG.transfer_obj_o(objidx));
				myData.get_itsPlans(planCounter).set_its_LB_o(objidx, mrBCG.get_value_LB_o(objidx));

				tempObj_MOCG_o[objidx] = myData.get_itsPlans(planCounter).get_its_obj_o(objidx);
				tempObj_MOCG2_o[objidx] = myData.get_itsPlans(planCounter).get_its_obj_o(objidx);
			}

			for (int tempInt = 0; tempInt < structObjs.size(); tempInt++)
			{

				myData.get_itsPlans(planCounter).set_its_Actobj_s_select(tempInt, mrBCG.transfer_obj_s(structObjs[tempInt]));
				myData.get_itsPlans(planCounter).set_its_obj_s(structObjs[tempInt], mrBCG.transfer_obj_s(structObjs[tempInt]));

				myData.get_itsPlans(planCounter).set_its_ActLB_s_select(tempInt, mrBCG.get_value_LB_s(structObjs[tempInt]));
				myData.get_itsPlans(planCounter).set_its_LB_s(structObjs[tempInt], mrBCG.get_value_LB_s(structObjs[tempInt]));
				myData.get_itsPlans(planCounter).set_its_LB_s2(structObjs[tempInt], mrBCG.get_value_LB_s2(structObjs[tempInt]));

			}

			isInserted_MOCG = pareto_MOCG_plan[planCounter].insertNonDominated(tempObj_MOCG2_o, nbIteration, planCounter, removedParetoSolution);

			std::cout << "\n pareto_MOCG_plan Insert:   IsInserted = "  <<  isInserted_MOCG
					<< "\t removed Pareto Solution  = ";

			isInserted_MOCG = pareto_MOCG_total.insertNonDominated(tempObj_MOCG2_o, nbIteration, planCounter, removedParetoSolution);

			std::cout << "\n pareto_MOCG_plan Insert:   IsInserted = "  <<  isInserted_MOCG
					<< "\t removed Pareto Solution  = ";

			if (isInserted_MOCG == 1 && pareto_MOCG_total_extreme.get_nbPareto() < 2 )
				isInserted_MOCG_extreme = pareto_MOCG_total_extreme.insertNonDominated(tempObj_MOCG2_o, nbIteration, planCounter, removedParetoSolution);
			else if (isInserted_MOCG == 1 && nbO == 2)
			{
				isInserted_MOCG_extreme = pareto_MOCG_total_extreme.insertExtremeSupported(tempObj_MOCG2_o, nbIteration, planCounter, removedParetoSolution);
			}

			pareto_MOCG_general.insertNonDominated(tempObj_MOCG2_o, nbIteration, planCounter, removedParetoSolution);

			pareto_MOCG_general.insert_LB_o(mrBCG.get_value_LB_o(), myData.get_itsPlans(planCounter).get_itemWeight_o(), myData.get_parameter().get_flag_lowerParetoFront());

			pareto_MOCG_general.add_LB_Plan(pareto_MOCG_general.get_nb_LB_points() -1 , planCounter);

			std::cout << "\n \t pareto MOCG total Insert:   IsInserted = "  <<  isInserted_MOCG
					 << "\t removed Pareto Solution size = " << removedParetoSolution.size()
					 << "\t removed Pareto Solution  = ";

			tempInt2 = removedParetoSolution.size();

			for (int tempIndex = 0; tempIndex < tempInt2; tempIndex++)
			{
					std::cout << "\t " << removedParetoSolution[tempIndex];
			}
			std::cout << std::endl;

			LB_point_50 = pareto_MOCG_general.get_LB_points(pareto_MOCG_general.get_nb_LB_points() -1);
			flag_insert_LB_LPF = itsLowerParetoFront.insert(LB_point_50);

			std::cout << "\n \t flag_insert_LB_LPF = " << flag_insert_LB_LPF << std::endl;
			itsLowerParetoFront.print();

		}

		std::cout << "reportDVH" << std::endl;

		mrBCG.reportDVH_plan(voxelDose_Z, planCounter);

		std::cout << "\n \t Plan nb apertures = " << myData.get_itsPlans(planCounter).get_nb_itsApertures() << std::endl;

		int  apertureNum;
		int nbAperturesInSector;
		for (int secIdxx = 0; secIdxx < myData.get_itsNbSectors() ; secIdxx++)
		{
			nbAperturesInSector = myData.get_itsPlans(planCounter).get_nb_apertures_per_sector_itsSectorApertures(secIdxx);

			if (nbAperturesInSector == 0)
				continue;

			std::cout << "\t \t Beam Angle = " << secIdxx << "\t Plan nb apertures per Beam Angle = " << myData.get_itsPlans(planCounter).get_nb_apertures_per_sector_itsSectorApertures(secIdxx) << "\t : apertures =  \n";

			for (int apertureIdxx = 0 ; apertureIdxx < myData.get_itsPlans(planCounter).get_nb_apertures_per_sector_itsSectorApertures(secIdxx); apertureIdxx++)
			{
				apertureNum = myData.get_itsPlans(planCounter).get_itsSectorApertures(secIdxx, apertureIdxx);
				std::cout << "\t \t \t  aperture " << apertureNum << "\t final value = " << mrBCG.get_mpGamma_dense(apertureNum) << std::endl;
			}
			std::cout  << std::endl;
		}

		myData.get_itsPlans(planCounter).set_its_dose_value(voxelDose_Z);

		myData.get_itsPlans(planCounter).set_mpGamma_dense(mrBCG.get_mpGamma_dense());

		mrBCG.computePricingDuals(dualValues);

		myData.get_itsPlans(planCounter).set_itsDualValues(dualValues);

		transfer_BCG_To_Plan(mrBCG, myData.get_itsPlans(planCounter));
		myData.get_itsPlans(planCounter).set_nbIterationn(nbIteration);

		doseValue.resize(myData.get_itsNbVoxels());

		points = myData.get_itsPlans(planCounter).get_itsDVHObj();
		Quality = 1;
		for (int p = 0; p < points.size() ; p ++)	{

			if (!NonImpPoints.count(p) && points[p].evaluateFinal() == false){
				Quality  = 0;
				break;
			}

		}

		successfulCriterion = 1;

		compTimeMain = compTime;
		pareto_MOCG_plan[planCounter].findNeighbor_o();

		myData.get_itsPlans(planCounter).set_mpPoolApertures( mrBCG.get_mpPoolApertures_copy() );

	}

	t2_InitialPlans = getWallTime();
	tTotal_InitialPlans = t2_InitialPlans - t1_InitialPlans;

	double 	max_gap = -1 ;
	double 	max_gap_percent = -1 ;

	int 	flag_max_gap = -1;

	double 	facet_max_gap = -1 ;
	double 	facet_max_gap_percent = -1;
	double 	plan_max_gap = -1;
	double 	plan_max_gap_percent = -1;
	int		facet_max_gap_index = -1;
	int 	plan_max_gap_index = -1;

	// ---- PCG loop (Algorithm 1) ----
	if (myData.get_parameter().get_flag_ParetoSurface() == 1 && tTotal_InitialPlans < myData.get_parameter().get_its_PS_MaxTime()
	    && !iterationLimitReached())
	{
		std::cout << "\n\n\n ******************* \n\n\n";
		std::cout << " Pareto Surface Loop \n";
		std::cout << "\n\n\n ******************* \n\n\n";

		bool stopCriterion_PS = 0;
		int nb_PS_Iteration = 0;
		int existing_Extreme_argmaxGap = -1;
		ColVector_double new_LB;
		vector < int > new_plans;
		vector < ColVector_double > vec_new_LB;
		vector < ColVector_double > vec_new_LB2;

		double 	existing_Extreme_maxGap ;
		double 	new_Extreme_maxGap ;
		int 	new_Extreme_maxGap_WeightIdx;
		double 	minFacetPhi;
		int 	plIdx;
		int 	facetIdx2;
		int 	facetIdx3;

		int I1, I2;

		double tTotal_reDefine;
		vector < Plan > itsPlans_selected;
		ColVector_double I_Bar_LB;
		ColVector_double new_Weight;
		ColVector_double new_Weight_o;

		vector < ColVector_double > vector_new_Weight;
		vector < ColVector_double > actualWeight;
		ColVector_double 			 vector_new_Weight2;
		ColVector_double 			 actualWeight2;
		vector < TwoInt > vector_I;

		int plan_close;
		int planCounter;
		int planCounter2;
		double objValue;
		int selected_Facet;

		Facet temFacet;
		vector < int > tempFacets;

		bool flag_new;
		int plan_equal;

		int plan1, plan2;
		int nb_Active_Facets;

		vector < int > temp_plans;
		int				facetIdx10;

		bool flag_select_new = 1;	// 1: load the selected plan's columns into the RMP before CG continues
		vector < int > itsActStructObj = myData.get_itsActStructObj();

		new_Weight.resize(itsActStructObj.size());
		new_Weight_o.resize(nbO);

		double t1_PS, t2_PS, tTotal_PS;
		comp_Time_PS = tTotal_InitialPlans;

		double t1_PS_details, t2_PS_details, t_PS_details;
		double t_PS_details_1, t_PS_details_2, t_PS_details_3,  t_PS_details_4, t_PS_details_5,
				t_PS_details_6, t_PS_details_7, t_PS_details_8,  t_PS_details_9, t_PS_details_10,
				t_PS_details_11;

		int continueCG_nbNewColumns;
		int nbGenCol_Total = 0;
		for (int pIdx = 0; pIdx < myData.get_nbPlan() ; pIdx++)
		{
			nbGenCol_Total += myData.get_itsPlans(pIdx).get_nb_itsApertures();
		}

		double Integral_PS_Upper_extreme;
		double Integral_PS_Lower;
		double GapParetoRatio;
		double GapParetoRatio2;
		double GapParetoRatio3;

		int 	plan_negative_weight = -1;
		vector < int > 	plans_negative_weight ;
		vector < int > 	facets_negative_weight ;
		int 	plan_negative_weight_extreme = -1;
		double 	value_negative_weight = 0;
		int		nb_negative_weight;
		int 	tempP_0, tempP_1;
		int idx;
		vector <double > facet_ext(2);

		int 	facet_max_gap_LPF_index_;
		double 	facet_maxGap_LPF;

		vector < int > 	 involvedFacets;

		double max_Gap_previousIter1 = -1;
		double max_Gap_previousIter2 = -1;

		bool flag_0_1;
		bool flag_doubleNagative;
		int		flag_check_extreme;

		vector < RowVector_double > paretoSolutions_ActStructObj;
		vector < RowVector_double > paretoSolutions_o;

		PS_DetailsFile << "Initial computational time for initial 3 plans = " <<  comp_Time_PS << "\n\n";
		PS_DetailsFile << "Initial nbGenCol_Total for initial 3 plans = " <<  nbGenCol_Total << "\n\n";
		PS_DetailsFile << "PS_Iteration \t # Plans \t nb_Active_Facets \t extreme_0 \t extrem_1 \t  value_negative_weight \t plan_negative_weight \t flag_double_negative  \t facet_max_gap_index \t Facet max gap \t Facet max gap % \t plan max Gap ndex \t plan max Gap \t plan max Gap % \t max gap \t max gap % \t I1 \t I2 \t W1 \t W2 \t LB 1 \t LB 2 \t plan close \t plan equal \t flag new \t Facet Phi \t Plan Counter \t CG_continue_iter \t CG_Continue_newGenCol \t CG_time \t Gap \t Gap % \t nb_GenColTotal \t New obj 1 \t New obj 2 \t Edit 1 Plan \t Edit 1 CG iter \t Edit 1 CG # new Col \t Edit 1 CG time \t Edit 2 Plan \t Edit 2  CG iter \t Edit 2 CG # new Col \t Edit 2 CG time \t Total columns (after edition) \t PS Iteration time \t Total time \t Time 1 \t Time 2 \t Time 3 \t Time 4 \t Time 5 \t Time 6 \t Time 7 \t Time 8 \t Time 9 \t Time 10  \t \t # Pareto MOCG total \t  # Pareto MOCG extreme  \t  # Pareto MOCG general  \t\t pareto_MOCG_total \t  pareto_MOCG_total_nb \t pareto_MOCG_total_plan \t pareto_MOCG_total_nb_apertures \t pareto_MOCG_total_obj \t pareto_MOCG_total_plan_LB \t obj_S \t LB   \n";

		t1 = getWallTime();

		vector_I.clear();
		actualWeight.clear();

		// initial facets of the upper Pareto front (consecutive plans sorted by f1) and their
		// normal vectors (weights)
		extremePlan_0 = 0;
		extremePlan_1 = 1;

		vector_new_Weight = computeFacetWeights(myData.get_itsPlans(), vector_I, actualWeight);

		for (int facetIdx = 0; facetIdx < vector_I.size(); facetIdx++ )
		{

			itsFacets.push_back(Facet(facetIdx, vector_I[facetIdx].get_nbInts(), vector_new_Weight[facetIdx].size()));

			itsFacets[facetIdx].set_plan(0, vector_I[facetIdx].getV1());
			itsFacets[facetIdx].set_plan(1, vector_I[facetIdx].getV2());

			itsFacets[facetIdx].set_weight(0, vector_new_Weight[facetIdx][0]);
			itsFacets[facetIdx].set_weight(1, vector_new_Weight[facetIdx][1]);
			itsFacets[facetIdx].set_itsActWeight(0, vector_new_Weight[facetIdx][0]);
			itsFacets[facetIdx].set_itsActWeight(1, vector_new_Weight[facetIdx][1]);

			myData.get_itsPlans(vector_I[facetIdx].getV1()).add_itsFacets_active(facetIdx);
			myData.get_itsPlans(vector_I[facetIdx].getV1()).add_itsFacets_all(facetIdx);
			myData.get_itsPlans(vector_I[facetIdx].getV2()).add_itsFacets_active(facetIdx);
			myData.get_itsPlans(vector_I[facetIdx].getV2()).add_itsFacets_all(facetIdx);

			if (vector_new_Weight[facetIdx][0] < value_negative_weight)
			{
				value_negative_weight  = vector_new_Weight[facetIdx][0];
				plan_negative_weight = vector_I[facetIdx].getV2();
			}
			else if (vector_new_Weight[facetIdx][1] < value_negative_weight)
			{
				value_negative_weight  = vector_new_Weight[facetIdx][1];
				plan_negative_weight = vector_I[facetIdx].getV1();
			}

		}

		existing_Extreme_argmaxGap = pareto_MOCG_total_extreme.findPlanWithLargestCGGap(myData.get_itsPlans(), existing_Extreme_maxGap);

		t2 = getWallTime();
		comp_Time_PS += t2 - t1;

		while (!stopCriterion_PS) 	{

			tTotal_reDefine = 0;
			t1_PS = getWallTime();
			t1_PS_details = getWallTime();

			nb_PS_Iteration++;

			std::cout << " \n\n ------------------ "  << std::endl;
			std::cout << " PS_Iteration    " << nb_PS_Iteration << std::endl;
			std::cout << " ------------------ \n "  << std::endl;
			PS_DetailsFile <<"\n" << nb_PS_Iteration << "\t" << myData.get_itsPlan_size();

			// -- gap computation: facet lower-bound points, point gaps and facet gaps w.r.t. the LPF --
			if (myData.get_parameter().get_flag_lowerParetoFront() == 1)
			{

				computeFacetLowerBoundPoints(myData.get_itsPlans(), itsFacets);

				pareto_MOCG_general.addFacetLowerBoundLines(itsFacets);

			}

			// for each facet: the plan closest to its lower-bound point
			facet_max_gap_index = pareto_MOCG_total.findLargestFacetGapToLBPoint(myData.get_itsPlans(), itsFacets);

			facet_max_gap_index = pareto_MOCG_total_extreme.findLargestFacetGap(myData.get_itsPlans(), itsFacets, itsLowerParetoFront, facet_max_gap);

			plan_max_gap_index = pareto_MOCG_total_extreme.findLargestPointGap(myData.get_itsPlans(), itsLowerParetoFront, plan_max_gap, plan_max_gap_percent);

			nb_Active_Facets = 0;

			std::cout << "\t Plans " << std::endl;
			for ( int iii=0; iii< myData.get_itsPlan_size(); iii++)
			{
				if (myData.get_itsPlans(iii).get_isActive() == 0)
				{
					continue;
				}

				std::cout << " \t \t Plan = " << myData.get_itsPlans(iii).get_planID() << "\t x = "
						<< myData.get_itsPlans(iii).get_its_obj_o(0)
						<< "\t y = "
						<< myData.get_itsPlans(iii).get_its_obj_o(1)
						<< "\n \t\t \t w1 = "
						<< myData.get_itsPlans(iii).get_itemWeight_o(0)
						<< "\t w2 = "
						<< myData.get_itsPlans(iii).get_itemWeight_o(1)
						<< std::endl;

				std::cout << "\t \t \t Active Facets	= " ;
				tempFacets = myData.get_itsPlans(iii).get_itsFacets_active();
				for (int plidx2 = 0 ; plidx2 < tempFacets.size(); plidx2++)
				{
					std::cout << tempFacets[plidx2] << "\t";
				}
				std::cout << "\n ";
				std::cout << " \t \t \t  Plan Gap = "<< myData.get_itsPlans(iii).get_itsGap() <<std::endl;
				std::cout << " \t \t \t  Plan Gap LPF  = "<< myData.get_itsPlans(iii).get_itsGap_LPF() <<std::endl;
				std::cout << " \t \t \t Plan Gap Percent = "<< myData.get_itsPlans(iii).get_itsGapPercent() <<std::endl;
				std::cout << " \t \t \t Plan Gap Percent LPF = "<< myData.get_itsPlans(iii).get_itsGapPercent_LPF() <<std::endl;
				std::cout << "\n ";
			}

			std::cout << "\t Facets " << std::endl;
			for ( int iii=0; iii< itsFacets.size(); iii++)
			{
				if (itsFacets[iii].get_isActive() == 0 )
					continue;

				nb_Active_Facets++;
				std::cout << " \t \t Facet = " << itsFacets[iii].get_facetID() << "\t w1 = "
						<< itsFacets[iii].get_itsWeight(0)
						<< "\t w2 = "
						<< itsFacets[iii].get_itsWeight(1)
						<< std::endl;

				std::cout << "\t \t \t  Fascet lower bound point	= " << itsFacets[iii].get_I_point_LB(0)
						<< "\t " << itsFacets[iii].get_I_point_LB(1)
						<< std::endl;

				std::cout << "\t \t \t  Active Plans	= " ;
				tempFacets = itsFacets[iii].get_planID();
				for (int plidx2 = 0 ; plidx2 < tempFacets.size(); plidx2++)
				{
					std::cout << tempFacets[plidx2] << "\t";
				}
				std::cout << "\n ";
				std::cout << " \t \t \t Facet Gap = "<< itsFacets[iii].get_itsGap() <<std::endl;
				std::cout << " \t \t \t Facet Gap percent = "<< itsFacets[iii].get_itsGapPercent() <<std::endl;
				std::cout << "\n ";
			}

			// no active facet (findLargestFacetGap returns -1): only point gaps are compared
			facet_max_gap = facet_max_gap_index >= 0 ? itsFacets[facet_max_gap_index].get_itsGap() : -1;
			facet_max_gap_percent = facet_max_gap_index >= 0 ? itsFacets[facet_max_gap_index].get_itsGapPercent() : -1;
			plan_close = facet_max_gap_index >= 0 ? itsFacets[facet_max_gap_index].get_its_plan_close_to_LB() : -1;

			// flag_max_gap: 0 = largest gap is a point (plan) gap, 1 = a facet gap
			if (plan_max_gap >= facet_max_gap)
			{
				max_gap = plan_max_gap;
				max_gap_percent = plan_max_gap_percent;

				flag_max_gap = 0;
			}
			else{

				max_gap = facet_max_gap;
				max_gap_percent = facet_max_gap_percent;

				flag_max_gap = 1;
			}

			std::cout << "\t facet_max_gap_index = "  << facet_max_gap_index
						<< "\t facet_max_gap = "  << facet_max_gap
						<< "\t facet_max_gap_percent = "  << facet_max_gap_percent
						<< "\n \t plan_max_gap_index = "  << plan_max_gap_index
						<< "\t plan_max_gap LPF = "  << plan_max_gap
						<< "\t plan_max_gap_percent LPF = "  << plan_max_gap_percent
						<< std::endl;

			PS_DetailsFile << "\t" << nb_Active_Facets
							<< "\t" << extremePlan_0
							<< "\t" << extremePlan_1
							;

			// -- dominated-edge handling (Step 3): find active facets with a negative weight component --
			value_negative_weight = 0;
			plans_negative_weight.clear();
			facets_negative_weight.clear();

			plan_negative_weight = -1;
			nb_negative_weight = 0;
			plan_negative_weight_extreme = -1;
			flag_doubleNagative = 0;

			for (int facetIdx = 0; facetIdx < itsFacets.size(); facetIdx++ )
			{
				if (itsFacets[facetIdx].get_isActive() && ( itsFacets[facetIdx].get_itsActWeight(0) < 0 || itsFacets[facetIdx].get_itsActWeight(1) < 0 ) )
				{
					facets_negative_weight.push_back(facetIdx);

					tempP_0 = itsFacets[facetIdx].get_planID(0);
					tempP_1 = itsFacets[facetIdx].get_planID(1);

					if ( itsFacets[facetIdx].get_itsActWeight(0) < 0 && itsFacets[facetIdx].get_itsActWeight(1) < 0 )
					{

						if ( tempP_0 == extremePlan_0|| tempP_0 ==  extremePlan_1 )
						{
							value_negative_weight  = itsFacets[facetIdx].get_itsActWeight(1);
							plan_negative_weight = tempP_0;
							plan_negative_weight_extreme = tempP_0;
							plans_negative_weight.push_back(plan_negative_weight);
							nb_negative_weight++;

							break;
						}
						else if ( tempP_1 == extremePlan_0 || tempP_1 == extremePlan_1 )
						{
							value_negative_weight  =  itsFacets[facetIdx].get_itsActWeight(0);
							plan_negative_weight = tempP_1;
							plan_negative_weight_extreme = tempP_1;
							plans_negative_weight.push_back(plan_negative_weight);
							nb_negative_weight++;
							break;
						}
						else{

							flag_doubleNagative = 1;
							value_negative_weight  = std::min(itsFacets[facetIdx].get_itsActWeight(0),itsFacets[facetIdx].get_itsActWeight(1));
							break;

						}

					}
					else if ( itsFacets[facetIdx].get_itsActWeight(0) < value_negative_weight)
					{
						value_negative_weight  = itsFacets[facetIdx].get_itsActWeight(0);

						if ( myData.get_itsPlans(tempP_0).get_its_obj_o(0) < myData.get_itsPlans(tempP_1).get_its_obj_o(0) )
						 {
							plan_negative_weight = tempP_1;
						 }
						 else {
							plan_negative_weight = tempP_0;
						 }

					}
					else if ( itsFacets[facetIdx].get_itsActWeight(1) < value_negative_weight)
					{
						value_negative_weight  = itsFacets[facetIdx].get_itsActWeight(1);

						if ( myData.get_itsPlans(tempP_0).get_its_obj_o(0) < myData.get_itsPlans(tempP_1).get_its_obj_o(0) )
						 {
							plan_negative_weight = tempP_1;
						 }
						 else {
							plan_negative_weight = tempP_0;
						 }

					}

					 if (plan_negative_weight == extremePlan_0 || plan_negative_weight== extremePlan_1){
						 plan_negative_weight_extreme = plan_negative_weight;
					 }

					plans_negative_weight.push_back(plan_negative_weight);
					nb_negative_weight++;

					std::cout << "\t facetIdx = " << facetIdx
							<< "\t  Active = " << itsFacets[facetIdx].get_isActive()
							<< "\t  W0 = " << itsFacets[facetIdx].get_itsActWeight(0)
							<< "\t  W1 = " << itsFacets[facetIdx].get_itsActWeight(1)
							<< "\t  P0 = " << tempP_0
							<< "\t  P0_x = " << myData.get_itsPlans(tempP_0).get_its_obj_o(0)
							<< "\t  P0_y = " << myData.get_itsPlans(tempP_0).get_its_obj_o(1)
							<< "\t  P1 = " << tempP_1
							<< "\t  P1_x = " << myData.get_itsPlans(tempP_1).get_its_obj_o(0)
							<< "\t  P1_y = " << myData.get_itsPlans(tempP_1).get_its_obj_o(1)
							<< "\t  plan_negative_weight = " << plan_negative_weight
							<< "\t  nb_negative_weight = " << nb_negative_weight
							<< std::endl;
				}
			}

			PS_DetailsFile << "\t" << value_negative_weight
						<< "\t" << plan_negative_weight
						<< "\t" << flag_doubleNagative
						;

			max_Gap_previousIter1 = max_Gap_previousIter2;
			max_Gap_previousIter2 = max_gap;

			if (value_negative_weight < 0)
			{
				PS_DetailsFile << "\t" << facet_max_gap_index
					<< "\t" << " "
					<< "\t" <<  " "
					<< "\t" << plan_max_gap_index
					<< "\t" <<  " "
					<< "\t" <<  " "
					<< "\t" <<  " "
					<< "\t" <<  " " ;
			}
			else{
				PS_DetailsFile << "\t" << facet_max_gap_index
					<< "\t" << facet_max_gap
					<< "\t" << facet_max_gap_percent
					<< "\t" << plan_max_gap_index
					<< "\t" << plan_max_gap
					<< "\t" << plan_max_gap_percent
					<< "\t" << max_gap
					<< "\t" << max_gap_percent ;
			}

			std::cout << "\n \t value_neg_w=  " << value_negative_weight
					<< "\t plan_neg_w =  " << plan_negative_weight
					<< "\t plan_neg_w_extreme =  " << plan_negative_weight_extreme
					<< "\t nb_neg_w =  " << nb_negative_weight
					<< std::endl;

			t2_PS_details = getWallTime();
			t_PS_details_1 = t2_PS_details - t1_PS_details;

			t_PS_details_2= 0;
			t_PS_details_3= 0;

			// both weights negative on a facet between two non-extreme plans: rebuild all facets
			if ( flag_doubleNagative== 1){

				std::cout << "\t flag_doubleNagative " << std::endl;

				vector_I.clear();
				actualWeight.clear();
				itsFacets.clear();

				for ( int iii=0; iii< myData.get_itsPlan_size(); iii++)
				{
					if (myData.get_itsPlans(iii).get_isActive() == 0)
						continue;

					myData.get_itsPlans(iii).clear_itsFacets_active();
					myData.get_itsPlans(iii).clear_itsFacets_all();
				}

				vector_new_Weight = computeFacetWeights( myData.get_itsPlans(), vector_I, actualWeight);

				flag_0_1 = 0;

				for (int facetIdx = 0; facetIdx < vector_I.size(); facetIdx++ )
				{

					idx = int (itsFacets.size() );
					itsFacets.push_back(Facet(idx, vector_I[facetIdx].get_nbInts(), vector_new_Weight[facetIdx].size()));

					itsFacets[idx].set_plan(0, vector_I[facetIdx].getV1());
					itsFacets[idx].set_plan(1, vector_I[facetIdx].getV2());

					itsFacets[idx].set_weight(0, vector_new_Weight[facetIdx][0]);
					itsFacets[idx].set_weight(1, vector_new_Weight[facetIdx][1]);
					itsFacets[idx].set_itsActWeight(0, vector_new_Weight[facetIdx][0]);
					itsFacets[idx].set_itsActWeight(1, vector_new_Weight[facetIdx][1]);

					myData.get_itsPlans(vector_I[facetIdx].getV1()).add_itsFacets_active(idx);
					myData.get_itsPlans(vector_I[facetIdx].getV1()).add_itsFacets_all(idx);
					myData.get_itsPlans(vector_I[facetIdx].getV2()).add_itsFacets_active(idx);
					myData.get_itsPlans(vector_I[facetIdx].getV2()).add_itsFacets_all(idx);

				}

				existing_Extreme_argmaxGap = pareto_MOCG_total_extreme.findPlanWithLargestCGGap(myData.get_itsPlans(), existing_Extreme_maxGap);

				t2_PS = getWallTime();
				tTotal_PS = t2_PS - t1_PS;
				comp_Time_PS += tTotal_PS - tTotal_reDefine;

				std::cout << "\t comp_Time_PS = "	<< "\t" << comp_Time_PS;

				continue;

			}
			// dominated edge at an extreme plan: continue CG for that plan with target phi x 0.8,
			// then rebuild all facets
			else if ( plan_negative_weight_extreme> -1 )
			{

				t1_PS_details = getWallTime();

				std::cout << "plan_negative_weight_extreme> -1" << std::endl;

				planCounter = plan_negative_weight_extreme;

				std::cout << "\n \t Negative Plan # " << planCounter  << std::endl;

				std::cout << "\t x = "
							<< myData.get_itsPlans(planCounter).get_its_obj_o(0)
							<< "\t y = "
							<< myData.get_itsPlans(planCounter).get_its_obj_o(1)
							<< "\n \t\t \t w1 = "
							<< myData.get_itsPlans(planCounter).get_itemWeight_o(0)
							<< "\t w2 = "
							<< myData.get_itsPlans(planCounter).get_itemWeight_o(1)
							<< std::endl;

				std::cout << " \t Plan Gap = "<< myData.get_itsPlans(planCounter).get_itsGap() <<std::endl;
				std::cout << " \t Plan Gap LPF  = "<< myData.get_itsPlans(planCounter).get_itsGap_LPF() <<std::endl;
				std::cout << "\n ";

				involvedFacets = myData.get_itsPlans(planCounter).get_itsFacets_active();

				temp_plans.clear();

				for (int iii = 0; iii < involvedFacets.size(); iii++){

					itsFacets[involvedFacets[iii]].set_isActive(0);

					if (itsFacets[involvedFacets[iii]].get_nbPlans() == 2 && itsFacets[involvedFacets[iii]].get_planID(0) == planCounter){
						temp_plans.push_back(itsFacets[involvedFacets[iii]].get_planID(1));
					}
					else{
						temp_plans.push_back(itsFacets[involvedFacets[iii]].get_planID(0));
					}

					myData.get_itsPlans(temp_plans[temp_plans.size() - 1]).remove_Facet(involvedFacets[iii]);

				}

				minFacetPhi = myData.get_itsPlans(planCounter).get_itsTargetPhi();

				PS_DetailsFile <<"\t" << planCounter
								<< "\t" << myData.get_itsPlans(planCounter).get_itsGap()
								<< "\t" << myData.get_itsPlans(planCounter).get_itsGap_LPF()
								<< "\t" << minFacetPhi
								<< "\t" << myData.get_itsPlans(planCounter).get_its_obj_o(0)
								<< "\t" << myData.get_itsPlans(planCounter).get_its_obj_o(1)
								;

				minFacetPhi	*= 0.8;
				myData.get_itsPlans(planCounter).set_itsTargetPhi(minFacetPhi);
				myData.get_itsPlans(planCounter).set_flag_update_LB(1);

				PS_DetailsFile <<"\t" << minFacetPhi
								;

				flag_select_new = 0;

				std::cout << " \t flag_select_new = " << flag_select_new
					<< std::endl;

				continueColumnGeneration(planCounter, myData, mrBCG, prProblem,
							BCG_DetailsFile, IterationFile, IterationCompTimeFile,
							CompTimeDetailsFile, flag_select_new, PS_DetailsFile,
							continueCG_nbNewColumns, comp_Time_PS - t1_PS , tTotal_reDefine);

				nbGenCol_Total += continueCG_nbNewColumns;

				std::cout << "\n \t nbGenCol_Total = " << nbGenCol_Total << std::endl;

				PS_DetailsFile <<"\t" << continueCG_nbNewColumns
								<< "\t" << nbGenCol_Total
								;

				vector_I.clear();
				actualWeight.clear();
				itsFacets.clear();
				value_negative_weight = 0;
				plan_negative_weight_extreme = -1;

				for ( int iii=0; iii< myData.get_itsPlan_size(); iii++)
				{
					if (myData.get_itsPlans(iii).get_isActive() == 0)
						continue;

					myData.get_itsPlans(iii).clear_itsFacets_active();
					myData.get_itsPlans(iii).clear_itsFacets_all();
				}

				vector_new_Weight = computeFacetWeights(myData.get_itsPlans(), vector_I, actualWeight);

				flag_0_1 = 0;

				for (int facetIdx = 0; facetIdx < vector_I.size(); facetIdx++ )
				{

					idx = int (itsFacets.size() );
					itsFacets.push_back(Facet(idx, vector_I[facetIdx].get_nbInts(), vector_new_Weight[facetIdx].size()));

					itsFacets[idx].set_plan(0, vector_I[facetIdx].getV1());
					itsFacets[idx].set_plan(1, vector_I[facetIdx].getV2());

					itsFacets[idx].set_weight(0, vector_new_Weight[facetIdx][0]);
					itsFacets[idx].set_weight(1, vector_new_Weight[facetIdx][1]);
					itsFacets[idx].set_itsActWeight(0, vector_new_Weight[facetIdx][0]);
					itsFacets[idx].set_itsActWeight(1, vector_new_Weight[facetIdx][1]);

					myData.get_itsPlans(vector_I[facetIdx].getV1()).add_itsFacets_active(idx);
					myData.get_itsPlans(vector_I[facetIdx].getV1()).add_itsFacets_all(idx);
					myData.get_itsPlans(vector_I[facetIdx].getV2()).add_itsFacets_active(idx);
					myData.get_itsPlans(vector_I[facetIdx].getV2()).add_itsFacets_all(idx);

					if (flag_0_1 == 0 & vector_new_Weight[facetIdx][0] < value_negative_weight && vector_new_Weight[facetIdx][1] < value_negative_weight )
					{
						if ( vector_I[facetIdx].getV1() == extremePlan_0 || vector_I[facetIdx].getV1() == extremePlan_1 )
						{
							value_negative_weight  = vector_new_Weight[facetIdx][1];
							plan_negative_weight = vector_I[facetIdx].getV1();
							flag_0_1 = 1;
						}
						else if ( vector_I[facetIdx].getV2() == extremePlan_0 || vector_I[facetIdx].getV2() == extremePlan_1 )
						{
							value_negative_weight  = vector_new_Weight[facetIdx][0];
							plan_negative_weight = vector_I[facetIdx].getV2();
							flag_0_1 = 1;
						}
						else{
							if ( std::min(vector_new_Weight[facetIdx][0], vector_new_Weight[facetIdx][1]) <  value_negative_weight &&
									myData.get_itsPlans(vector_I[facetIdx].getV1()).get_its_obj_o(0) < myData.get_itsPlans(vector_I[facetIdx].getV2()).get_its_obj_o(0) )
							 {
								value_negative_weight = std::min(vector_new_Weight[facetIdx][0], vector_new_Weight[facetIdx][1]);
								plan_negative_weight = vector_I[facetIdx].getV1();
							 }
							 else if (std::min(vector_new_Weight[facetIdx][0], vector_new_Weight[facetIdx][1]) < value_negative_weight){
								value_negative_weight = std::min(vector_new_Weight[facetIdx][0], vector_new_Weight[facetIdx][1]);
								plan_negative_weight = vector_I[facetIdx].getV2();
							 }

						}

					}
					else if (flag_0_1 == 0 && vector_new_Weight[facetIdx][0] < value_negative_weight)
					{
						value_negative_weight  = vector_new_Weight[facetIdx][0];
						plan_negative_weight = vector_I[facetIdx].getV2();
					}
					else if (flag_0_1 == 0 && vector_new_Weight[facetIdx][1] < value_negative_weight)
					{
						value_negative_weight  = vector_new_Weight[facetIdx][1];
						plan_negative_weight = vector_I[facetIdx].getV1();
					}

				}

				existing_Extreme_argmaxGap = pareto_MOCG_total_extreme.findPlanWithLargestCGGap(myData.get_itsPlans(), existing_Extreme_maxGap);

				if ( (comp_Time_PS + getWallTime() -  t1_PS - tTotal_reDefine) > myData.get_parameter().get_its_PS_MaxTime()
				     || iterationLimitReached()){

					computeFacetLowerBoundPoints(myData.get_itsPlans(), itsFacets);

					pareto_MOCG_general.addFacetLowerBoundLines(itsFacets);

					facet_max_gap_index = pareto_MOCG_total.findLargestFacetGapToLBPoint(myData.get_itsPlans(), itsFacets);

					facet_max_gap_index = pareto_MOCG_total_extreme.findLargestFacetGap(myData.get_itsPlans(), itsFacets, itsLowerParetoFront, facet_max_gap);

					plan_max_gap_index = pareto_MOCG_total_extreme.findLargestPointGap(myData.get_itsPlans(), itsLowerParetoFront, plan_max_gap, plan_max_gap_percent);

					nb_Active_Facets = 0;

					std::cout << "\t Plans " << std::endl;
					for ( int iii=0; iii< myData.get_itsPlan_size(); iii++)
					{
						if (myData.get_itsPlans(iii).get_isActive() == 0)
							continue;

						std::cout << " \t \t Plan = " << myData.get_itsPlans(iii).get_planID() << "\t x = "
								<< myData.get_itsPlans(iii).get_its_obj_o(0)
								<< "\t y = "
								<< myData.get_itsPlans(iii).get_its_obj_o(1)
								<< "\n \t\t \t w1 = "
								<< myData.get_itsPlans(iii).get_itemWeight_o(0)
								<< "\t w2 = "
								<< myData.get_itsPlans(iii).get_itemWeight_o(1)
								<< std::endl;

						std::cout << "\t \t \t Active Facets	= " ;
						tempFacets = myData.get_itsPlans(iii).get_itsFacets_active();
						for (int plidx2 = 0 ; plidx2 < tempFacets.size(); plidx2++)
						{
							std::cout << tempFacets[plidx2] << "\t";
						}
						std::cout << "\n ";
						std::cout << " \t \t \t  Plan Gap = "<< myData.get_itsPlans(iii).get_itsGap() <<std::endl;
						std::cout << " \t \t \t  Plan Gap LPF = "<< myData.get_itsPlans(iii).get_itsGap_LPF() <<std::endl;
						std::cout << " \t \t \t Plan Gap Percent = "<< myData.get_itsPlans(iii).get_itsGapPercent() <<std::endl;
						std::cout << " \t \t \t Plan Gap Percent LPF = "<< myData.get_itsPlans(iii).get_itsGapPercent_LPF() <<std::endl;
						std::cout << "\n ";
					}

					std::cout << "\t Facets " << std::endl;
					for ( int iii=0; iii< itsFacets.size(); iii++)
					{
						if (itsFacets[iii].get_isActive() == 0 )
							continue;

						nb_Active_Facets++;
						std::cout << " \t \t Facet = " << itsFacets[iii].get_facetID() << "\t w1 = "
								<< itsFacets[iii].get_itsWeight(0)
								<< "\t w2 = "
								<< itsFacets[iii].get_itsWeight(1)
								<< std::endl;

						std::cout << "\t \t \t  Fascet lower bound point	= " << itsFacets[iii].get_I_point_LB(0)
						<< "\t " << itsFacets[iii].get_I_point_LB(1)
						<< std::endl;

						std::cout << "\t \t \t  Active Plans	= " ;
						tempFacets = itsFacets[iii].get_planID();
						for (int plidx2 = 0 ; plidx2 < tempFacets.size(); plidx2++)
						{
							std::cout << tempFacets[plidx2] << "\t";
						}
						std::cout << "\n ";
						std::cout << " \t \t \t Facet Gap = "<< itsFacets[iii].get_itsGap() <<std::endl;
						std::cout << " \t \t \t Facet Gap percent = "<< itsFacets[iii].get_itsGapPercent() <<std::endl;
						std::cout << "\n ";
					}

					// no active facet (findLargestFacetGap returns -1): only point gaps are compared
					facet_max_gap = facet_max_gap_index >= 0 ? itsFacets[facet_max_gap_index].get_itsGap() : -1;
					facet_max_gap_percent = facet_max_gap_index >= 0 ? itsFacets[facet_max_gap_index].get_itsGapPercent() : -1;

					if (plan_max_gap >= facet_max_gap)
					{
						max_gap = plan_max_gap;
						max_gap_percent = plan_max_gap_percent;

						flag_max_gap = 0;
					}
					else{
						max_gap = facet_max_gap;
						max_gap_percent = facet_max_gap_percent;

						flag_max_gap = 1;
					}

					t2_PS = getWallTime();
					tTotal_PS = t2_PS - t1_PS;
					comp_Time_PS += tTotal_PS - tTotal_reDefine;

					std::cout << "\t comp_Time_PS = "	<< "\t" << comp_Time_PS;

					PS_DetailsFile	<< "\t" << tTotal_PS
									<< "\t" << comp_Time_PS;

					break;
				}
				else{

					t2_PS = getWallTime();
					tTotal_PS = t2_PS - t1_PS;
					comp_Time_PS += tTotal_PS - tTotal_reDefine;

					std::cout << "\t comp_Time_PS = "	<< "\t" << comp_Time_PS;

					PS_DetailsFile	<< "\t" << tTotal_PS
									<< "\t" << comp_Time_PS;

					continue;
				}

				t2_PS_details = getWallTime();
				t_PS_details_2 = t2_PS_details - t1_PS_details;

			}
			// dominated edge at an inner plan: deactivate the plan and replace its two facets by one
			// facet between its neighbours
			else if (plan_negative_weight > -1)
			{

				t1_PS_details = getWallTime();

				std::cout << "plan_negative_weight > -1" << std::endl;

				planCounter = plan_negative_weight;

				std::cout << "\n \t Negative Plan # " << planCounter  << std::endl;

				std::cout << "\t x = "
							<< myData.get_itsPlans(planCounter).get_its_obj_o(0)
							<< "\t y = "
							<< myData.get_itsPlans(planCounter).get_its_obj_o(1)
							<< std::endl;
				std::cout << " \t Plan Gap = "<< myData.get_itsPlans(planCounter).get_itsGap() <<std::endl;
				std::cout << " \t Plan Gap LPF = "<< myData.get_itsPlans(planCounter).get_itsGap_LPF() <<std::endl;
				std::cout << "\n ";

				PS_DetailsFile <<"\t" << planCounter
								<< "\t" << myData.get_itsPlans(planCounter).get_itsGap()
								<< "\t" << myData.get_itsPlans(planCounter).get_itsGap_LPF()
								<< "\t" << -1
								<< "\t" << myData.get_itsPlans(planCounter).get_its_obj_o(0)
								<< "\t" << myData.get_itsPlans(planCounter).get_its_obj_o(1)
								;

				PS_DetailsFile <<"\t" << 0
								<< "\t" << nbGenCol_Total
								;

				myData.get_itsPlans(planCounter).set_isActive(0);
				involvedFacets = myData.get_itsPlans(planCounter).get_itsFacets_active();
				temp_plans.clear();

				for (int iii = 0; iii < involvedFacets.size(); iii++){

					itsFacets[involvedFacets[iii]].set_isActive(0);

					if (itsFacets[involvedFacets[iii]].get_nbPlans() == 2 && itsFacets[involvedFacets[iii]].get_planID(0) == planCounter){
						temp_plans.push_back(itsFacets[involvedFacets[iii]].get_planID(1));
					}
					else{
						temp_plans.push_back(itsFacets[involvedFacets[iii]].get_planID(0));
					}

					myData.get_itsPlans(temp_plans[temp_plans.size() - 1]).remove_Facet(involvedFacets[iii]);

				}
				myData.get_itsPlans(planCounter).clear(myData.get_itsNbSectors());

				if (myData.get_itsPlans(temp_plans[0]).get_its_obj_o(0) < myData.get_itsPlans(temp_plans[1]).get_its_obj_o(0))
				{
					plan1 = temp_plans[0];
					plan2 = temp_plans[1];
				}
				else{
					plan1 = temp_plans[1];
					plan2 = temp_plans[0];
				}

				std::cout << "plan1 = " << plan1 << std::endl;
				std::cout << "plan2 = " << plan2 << std::endl;

				vector_new_Weight2 = pareto_MOCG_total_extreme.facetWeightVector(myData.get_itsPlans(),plan1,plan2, actualWeight2 );

				facetIdx10 = int(itsFacets.size());
				itsFacets.push_back(Facet(facetIdx10, vector_new_Weight2.size(), vector_new_Weight2.size() ));

				itsFacets[facetIdx10].set_plan(0, plan1);
				itsFacets[facetIdx10].set_plan(1, plan2);

				itsFacets[facetIdx10].set_weight(0, vector_new_Weight2[0]);
				itsFacets[facetIdx10].set_weight(1, vector_new_Weight2[1]);
				itsFacets[facetIdx10].set_itsActWeight(0, vector_new_Weight2[0]);
				itsFacets[facetIdx10].set_itsActWeight(1, vector_new_Weight2[1]);

				itsFacets[facetIdx10].set_isAnalyzed_intersect(0);
				itsFacets[facetIdx10].set_isAnalyzed_insertLB(0);
				itsFacets[facetIdx10].set_isAnalyzed_findClose(0);

				myData.get_itsPlans(plan1).add_itsFacets_active(facetIdx10);
				myData.get_itsPlans(plan1).add_itsFacets_all(facetIdx10);
				myData.get_itsPlans(plan2).add_itsFacets_active(facetIdx10);
				myData.get_itsPlans(plan2).add_itsFacets_all(facetIdx10);

				std::cout << "\n facetIdx = " << facetIdx10
							<< "\n plan 1 =  " << itsFacets[facetIdx10].get_planID(0)
							<< "\n plan 2 =  " << itsFacets[facetIdx10].get_planID(1)
							<< "\n weight 0 =  " << itsFacets[facetIdx10].get_itsWeight(0)
							<< "\n weight 1 =  " << itsFacets[facetIdx10].get_itsWeight(1)
							<< std::endl;

				pareto_MOCG_total_extreme.erase(planCounter);
				pareto_MOCG_total.erase(planCounter);

				existing_Extreme_argmaxGap = pareto_MOCG_total_extreme.findPlanWithLargestCGGap(myData.get_itsPlans(), existing_Extreme_maxGap);

				std::cout << "\t existing_Extreme_argmaxGap = " << existing_Extreme_argmaxGap
							<< "\t  existing_Extreme_maxGap = " << existing_Extreme_maxGap
							<< std::endl;

				t2_PS = getWallTime();
				tTotal_PS = t2_PS - t1_PS;
				comp_Time_PS += tTotal_PS;

				PS_DetailsFile	<< "\t" << tTotal_PS
								<< "\t" << comp_Time_PS;

				t2_PS_details = getWallTime();
				t_PS_details_3 = t2_PS_details - t1_PS_details;

				if (comp_Time_PS > myData.get_parameter().get_its_PS_MaxTime()
					|| iterationLimitReached())
				{

					stopCriterion_PS = 1;

					std::cout << "========================================== " << std::endl;

					std::cout << "Stop the Pareto surface due to time. " << std::endl;
					BCG_DetailsFile << "stop the Pareto surface due to time. " << std::endl;

					PS_DetailsFile << "\n stop the Pareto surface due to time. " << std::endl;

					PS_DetailsFile << "\t" << nbGenCol_Total
									<< "\t" << tTotal_PS
									<< "\t" << comp_Time_PS;

				}

				continue;

			}

			t1_PS_details = getWallTime();

			// -- facet with the largest gap: its plans, weight vector and lower-bound point --
			if (facet_max_gap_index >= 0)	// otherwise no active facet: a point gap is selected below
			{
				I1 = itsFacets[facet_max_gap_index].get_planID(0);
				I2 = itsFacets[facet_max_gap_index].get_planID(1);

				std::cout << "\t Selected Facet for the next PS iteartion is \t " << facet_max_gap_index << "\t between plans \t  "
							<< I1 << "\t and " << I2 << std::endl;

				PS_DetailsFile << "\t" << I1 << "\t " << I2;

				for (int tempIdx3 = 0; tempIdx3 < nbO; tempIdx3++)
					PS_DetailsFile << "\t" << itsFacets[facet_max_gap_index].get_itsActWeight(tempIdx3);

				PS_DetailsFile << "\t" << itsFacets[facet_max_gap_index].get_I_point_LB(0)
							<< "\t" << itsFacets[facet_max_gap_index].get_I_point_LB(1)
							<< "\t" << plan_close
							;

				new_Weight_o[0] = itsFacets[facet_max_gap_index].get_itsWeight(0);

				new_Weight_o[1] = itsFacets[facet_max_gap_index].get_itsWeight(1);

				new_LB = itsFacets[facet_max_gap_index].get_I_point_LB();

				new_plans = itsFacets[facet_max_gap_index].get_planID();
			}

			// -- stopping test: largest gap below epsilon (absolute or %) or time limit --
			if (max_gap < myData.get_parameter().get_itsEpsilon_PS() ||
			    max_gap_percent < myData.get_parameter().get_itsEpsilon_Percent_PS() ||
				(comp_Time_PS + getWallTime() -  t1_PS - tTotal_reDefine) > myData.get_parameter().get_its_PS_MaxTime() ||
				iterationLimitReached()
				)
			{

				stopCriterion_PS = 1;

				std::cout << "========================================== " << std::endl;

				std::cout << "Stop the Pareto surface due to target Epsilon or time. " << std::endl;
				BCG_DetailsFile << "stop the Pareto surface due to target Epsilon or time. " << std::endl;

				t2_PS = getWallTime();
				tTotal_PS = t2_PS - t1_PS;
				comp_Time_PS += tTotal_PS - tTotal_reDefine;

				PS_DetailsFile << "\n stop the Pareto surface due to target Epsilon or time. " << std::endl;

				PS_DetailsFile << "\t" << nbGenCol_Total
								<< "\t" << tTotal_PS
								<< "\t" << comp_Time_PS;

				break;
			}

			// -- choice of the next plan: an existing plan with the same weights, the plan with the
			// largest point gap (or Fixed-Weight), an extreme plan, or a new plan with the facet's
			// weight vector; for an existing plan the target phi is reduced by rho --
			flag_new = 1;

			std::cout << "\t flag_new = " << flag_new << std::endl;

			// Fixed-Weight strategy (12/22): the weight vectors of the configuration file are
			// never extended; every iteration continues column generation for the existing
			// plan with the largest gap (target distance reduced by rho), see the paper,
			// Section 6 (PCG strategies).
			const bool fixedWeight = (myData.get_its_PS_surf_strategy() == 12 || myData.get_its_PS_surf_strategy() == 22);
			plan_equal = (fixedWeight || facet_max_gap_index < 0) ? -1 : checkNewInOld_o(myData.get_itsPlans(), new_Weight_o, pareto_MOCG_total_extreme);

			std::cout << "\t plan_equal = " << plan_equal << std::endl;

			if (plan_equal >= 0)	{
				flag_new = 0;

				std::cout << " \t \t Plan equal isequal or  greater than 0! " << std::endl;

				std::cout << "\n \t \t \t Plan 1  = " << I1
							<< "\t Plan 2  = " << I2
							<< std::endl;

				planCounter = plan_equal;

				minFacetPhi = myData.get_parameter().get_its_PS_PCG_reduceRatio() * myData.get_itsPlans(planCounter).get_itsTargetPhi();
				myData.get_itsPlans(planCounter).set_itsTargetPhi(minFacetPhi);

			}
			else if (flag_max_gap == 0 || fixedWeight) {

				flag_new = 0;
				if (fixedWeight)
					flag_select_new = 1;	// switch the RMP to this plan's own columns

				std::cout << " \t \t Plan max gap is more than facet max gap! " << std::endl;
				std::cout << " \t \t We choos plan " << plan_max_gap_index << " to improve more." << std::endl;

				planCounter = plan_max_gap_index;

				minFacetPhi = myData.get_parameter().get_its_PS_PCG_reduceRatio() * myData.get_itsPlans(planCounter).get_itsTargetPhi();
				myData.get_itsPlans(planCounter).set_itsTargetPhi(minFacetPhi);

				flag_changeExtremePlan = 1;
				std::cout << "\t scenario 6" << std::endl;

			}
			else if (new_Weight_o[0] > 0.999){	// weight vector of an extreme plan

				planCounter = extremePlan_0;

				minFacetPhi = myData.get_parameter().get_its_PS_PCG_reduceRatio() * myData.get_itsPlans(planCounter).get_itsTargetPhi();
				myData.get_itsPlans(planCounter).set_itsTargetPhi(minFacetPhi);

				flag_changeExtremePlan = 1;
				std::cout << "\t scenario 5" << std::endl;

			}
			else if (new_Weight_o[0] < 0.001){

				planCounter = extremePlan_1;

				minFacetPhi = myData.get_parameter().get_its_PS_PCG_reduceRatio() * myData.get_itsPlans(planCounter).get_itsTargetPhi();
				myData.get_itsPlans(planCounter).set_itsTargetPhi(minFacetPhi);

				flag_changeExtremePlan = 1;
				std::cout << "\t scenario 4" << std::endl;

			}
			else{	// new plan with the facet's weight vector (shared or independent columns)

				PS_DetailsFile << "\t" << plan_equal
								<< "\t" << flag_new
								;

				flag_select_new = 1;

				std::cout << "\t flag_select_new = " << flag_select_new
					<< std::endl;

				t2_PS_details = getWallTime();
				t_PS_details_4 = t2_PS_details - t1_PS_details;

				t1_PS_details = getWallTime();

				if (myData.get_its_PS_surf_strategy() == 10 || myData.get_its_PS_surf_strategy() == 11)
				{
					myData.addPlan_sharedColumns(plan_close, new_Weight_o);
				}
				else if (myData.get_its_PS_surf_strategy() == 20 || myData.get_its_PS_surf_strategy() == 21)
				{
					myData.addPlan_independentColumns(new_Weight_o, itsBlockedPlan);
				}

				t2_PS_details = getWallTime();
				t_PS_details_5 = t2_PS_details - t1_PS_details;

				t1_PS_details = getWallTime();

				// target phi of the new plan: breadth (11/21) rho x the smallest phi of the facet's
				// plans, which also refresh their lower bounds; depth (10/20) epsilon
				if (argum6 == 1 || argum6 == 11 || argum6 == 21)
				{
					minFacetPhi = 99999999;
					for (int plIdx2 = 0; plIdx2 < new_plans.size(); plIdx2++)
					{
						plIdx = new_plans[plIdx2];
						if (myData.get_itsPlans(plIdx).get_itsTargetPhi() < minFacetPhi)
						{
							minFacetPhi = myData.get_itsPlans(plIdx).get_itsTargetPhi();
						}
					}
					minFacetPhi	*= myData.get_parameter().get_its_PS_PCG_reduceRatio();

					for (int plIdx2 = 0; plIdx2 < new_plans.size(); plIdx2++)
					{
						plIdx = new_plans[plIdx2];
						myData.get_itsPlans(plIdx).set_flag_update_LB(1);

					}
				}
				else
				{
					minFacetPhi = argum7;
				}

				std::cout << "\t minFacetPhi = " << minFacetPhi << std::endl;

				planCounter = myData.get_itsPlan_size() - 1;
				std::cout << "\n \t planCounter = " << planCounter << std::endl;

				PS_DetailsFile << "\t" << minFacetPhi << "\t" << planCounter;

				myData.get_itsPlans(planCounter).set_itsTargetPhi(minFacetPhi);
				myData.get_itsPlans(planCounter).set_flag_update_LB(1);

				pareto_MOCG_plan.push_back(Pareto_MOCG(planCounter, nbO));
				pareto_MOCG_plan[planCounter].set_itsActStructObj(structObjs);

			}

			t2_PS_details = getWallTime();
			t_PS_details_6 = t2_PS_details - t1_PS_details;
			t1_PS_details = getWallTime();

			// -- continue column generation (CG-BCG) for the chosen plan until its gap <= phi --
			std::cout << " \t \t CG continue for Plan = " << myData.get_itsPlans(planCounter).get_planID()						<< "\n \t\t \t w1 = "
						<< "\t w1 = " << myData.get_itsPlans(planCounter).get_itemWeight_o(0)
						<< "\t w2 = " << myData.get_itsPlans(planCounter).get_itemWeight_o(1)
						<< std::endl;

			continueColumnGeneration(planCounter, myData, mrBCG, prProblem,
						BCG_DetailsFile, IterationFile, IterationCompTimeFile,
						CompTimeDetailsFile, flag_select_new, PS_DetailsFile,
						continueCG_nbNewColumns, comp_Time_PS - t1_PS, tTotal_reDefine);

			t2_PS_details = getWallTime();
			t_PS_details_7 = t2_PS_details - t1_PS_details -tTotal_reDefine;
			t1_PS_details = getWallTime();

			nbGenCol_Total += continueCG_nbNewColumns;

			std::cout << " \t New objectives for plan = " << planCounter << "\t x = "
						<< myData.get_itsPlans(planCounter).get_its_obj_o(0)
						<< "\t y = "
						<< myData.get_itsPlans(planCounter).get_its_obj_o(1)
						<< std::endl;
			std::cout << " \t Plan Gap = "<< myData.get_itsPlans(planCounter).get_itsGap() << std::endl;
			std::cout << " \t Plan Gap % = "<< myData.get_itsPlans(planCounter).get_itsGapPercent() <<std::endl;
			std::cout << "\t nbGenCol_Total = " << nbGenCol_Total << std::endl;

			std::cout << "\n ";

			// -- update of the extreme plans and of the facets around the continued plan --
			facet_ext[0] = std::min(myData.get_itsPlans(new_plans[0]).get_its_obj_o(0), myData.get_itsPlans(new_plans[1]).get_its_obj_o(0));
			facet_ext[1] = std::max(myData.get_itsPlans(new_plans[0]).get_its_obj_o(0), myData.get_itsPlans(new_plans[1]).get_its_obj_o(0));

			if (myData.get_itsPlans(planCounter).get_its_obj_o(0) < myData.get_itsPlans(extremePlan_0).get_its_obj_o(0))
			{
				extremePlan_0 = planCounter;
				flag_changeExtremePlan = 1;
				std::cout << "\t scenario 1 : extremePlan_0 = " << extremePlan_0<< std::endl;

			}
			else if (myData.get_itsPlans(planCounter).get_its_obj_o(0) > myData.get_itsPlans(extremePlan_1).get_its_obj_o(0))
			{
				extremePlan_1 = planCounter;
				flag_changeExtremePlan = 1;
				std::cout << "\t scenario 2 : extremePlan_1 = " << extremePlan_1 << std::endl;

			}
			else if (myData.get_itsPlans(planCounter).get_its_obj_o(0) < facet_ext[0] || myData.get_itsPlans(planCounter).get_its_obj_o(0) > facet_ext[1])
			{
				std::cout << "\t scenario 3  " << std::endl;

				flag_changeExtremePlan = 1;

			}

			std::cout << "\t flag_changeExtremePlan = " << flag_changeExtremePlan << std::endl;

			PS_DetailsFile << "\t" << myData.get_itsPlans(planCounter).get_itsGap()
							<< "\t" << myData.get_itsPlans(planCounter).get_itsGapPercent()
							<< "\t" << myData.get_itsPlans(planCounter).get_itsGap_LPF()
							<< "\t" << myData.get_itsPlans(planCounter).get_itsGapPercent_LPF()
							<< "\t" << nbGenCol_Total
							<< "\t" << myData.get_itsPlans(planCounter).get_its_obj_o(0)
							<< "\t" << myData.get_itsPlans(planCounter).get_its_obj_o(1)
							;

			if (facet_max_gap_index >= 0)
				itsFacets[facet_max_gap_index].set_isActive(0);

			std::cout << "\t Facet # " << facet_max_gap_index << "is out and two more would be added" << std::endl;

			planCounter2 = planCounter;

			std::cout << "\t new_plans size = " << new_plans.size() << std::endl;

				flag_check_extreme = pareto_MOCG_total_extreme.check_extreme( myData.get_itsPlans() );

				std::cout << "\t flag_check_extreme = " << flag_check_extreme << std::endl;

				if (flag_check_extreme > 0)
				{
					flag_changeExtremePlan = 1;
				}

				std::cout << "\t flag_changeExtremePlan = " << flag_changeExtremePlan << std::endl;

			t2_PS_details = getWallTime();
			t_PS_details_8 = t2_PS_details - t1_PS_details;
			t1_PS_details = getWallTime();

			// extreme plans unchanged: replace the selected facet by two facets through the new
			// point; otherwise rebuild all facets
			if (flag_changeExtremePlan == 0)
			{

				for (int plIdx2 = 0; plIdx2 < new_plans.size(); plIdx2++)
				{

					planCounter = new_plans[plIdx2];

					std::cout << "\t \t Plan # " << planCounter << "is now at the distance " <<  myData.get_itsPlans(planCounter).get_itsGap() << " to its lower bound. " << std::endl;

					std::cout << "\t \t \t x = "
								<< myData.get_itsPlans(planCounter).get_its_obj_o(0)
								<< "\t y = "
								<< myData.get_itsPlans(planCounter).get_its_obj_o(1)
								<< std::endl;
					std::cout << " \t \t \t Plan Gap = "<< myData.get_itsPlans(planCounter).get_itsGap() <<std::endl;
					std::cout << " \t \t \t Plan Gap % = "<< myData.get_itsPlans(planCounter).get_itsGapPercent() <<std::endl;
					std::cout << "\n ";

					PS_DetailsFile << "\t" << planCounter
								;

					itsFacets.push_back(Facet(itsFacets.size(), nbO,nbO));

					facetIdx2 = itsFacets.size() - 1;

					if (plIdx2 == 0)
					{
						itsFacets[facetIdx2].set_plan(0, planCounter);
						itsFacets[facetIdx2].set_plan(1, planCounter2);
					}
					else{
						itsFacets[facetIdx2].set_plan(0, planCounter2);
						itsFacets[facetIdx2].set_plan(1, planCounter);
					}

					myData.get_itsPlans(planCounter).remove_itsFacets_active(facet_max_gap_index);

					tempFacets = myData.get_itsPlans(planCounter).get_itsFacets_active();

					if (tempFacets.size() == 1)
					{
						facetIdx3 = tempFacets[0];
					}
					else{
						facetIdx3 = -1;
					}

					myData.get_itsPlans(planCounter).add_itsFacets_active(facetIdx2);

					myData.get_itsPlans(planCounter2).add_itsFacets_active(facetIdx2);

					flag_select_new = 0;

						continueCG_nbNewColumns = 0;
						PS_DetailsFile << "\t \t \t";

					nbGenCol_Total += continueCG_nbNewColumns;

					plan1 = itsFacets[facetIdx2].get_planID(0);
					plan2 = itsFacets[facetIdx2].get_planID(1);

					std::cout << "\t \t New facet for  = " << plan1 << " and " << plan2 << std::endl;

					vector_new_Weight2 = pareto_MOCG_total_extreme.facetWeightVector(myData.get_itsPlans(),plan1,plan2, actualWeight2 );

					itsFacets[facetIdx2].set_weight(0, vector_new_Weight2[0]);
					itsFacets[facetIdx2].set_weight(1, vector_new_Weight2[1]);
					itsFacets[facetIdx2].set_itsActWeight(0, actualWeight2[0]);
					itsFacets[facetIdx2].set_itsActWeight(1, actualWeight2[1]);

					facetIdx3 = -1 ;
					if ( facetIdx3 > -1)
					{
						plan1 = itsFacets[facetIdx3].get_planID(0);
						plan2 = itsFacets[facetIdx3].get_planID(1);

						if (myData.get_itsPlans(plan1).get_its_obj_o(0) <= myData.get_itsPlans(plan2).get_its_obj_o(0))
							vector_new_Weight2 = pareto_MOCG_total_extreme.facetWeightVector(myData.get_itsPlans(),plan1, plan2, actualWeight2 );
						else
							vector_new_Weight2 = pareto_MOCG_total_extreme.facetWeightVector(myData.get_itsPlans(),plan2, plan1, actualWeight2 );

						itsFacets[facetIdx3].set_weight(0, vector_new_Weight2[0]);
						itsFacets[facetIdx3].set_weight(1, vector_new_Weight2[1]);
						itsFacets[facetIdx3].set_itsActWeight(0, actualWeight2[0]);
						itsFacets[facetIdx3].set_itsActWeight(1, actualWeight2[1]);

						itsFacets[facetIdx3].set_isAnalyzed_intersect(0);
						itsFacets[facetIdx3].set_isAnalyzed_insertLB(0);
						itsFacets[facetIdx3].set_isAnalyzed_findClose(0);

					}

					std::cout << " \t \t Plan = " << planCounter << "\t x = "
								<< myData.get_itsPlans(planCounter).get_its_obj_o(0)
								<< "\t y = "
								<< myData.get_itsPlans(planCounter).get_its_obj_o(1)
								<< "\n \t\t \t w1 = "
								<< myData.get_itsPlans(planCounter).get_itemWeight_o(0)
								<< "\t w2 = "
								<< myData.get_itsPlans(planCounter).get_itemWeight_o(1)
								<< std::endl;

					std::cout << " \t \t Plan Gap = "<< myData.get_itsPlans(planCounter).get_itsGap() <<std::endl;
					std::cout << " \t \t Plan Gap % = "<< myData.get_itsPlans(planCounter).get_itsGapPercent() <<std::endl;
					std::cout << "\n ";

				}

			}
			else{

				vector_I.clear();
				actualWeight.clear();
				itsFacets.clear();

				for ( int iii=0; iii< myData.get_itsPlan_size(); iii++)
				{
					if (myData.get_itsPlans(iii).get_isActive() == 0)
						continue;

					myData.get_itsPlans(iii).clear_itsFacets_active();
					myData.get_itsPlans(iii).clear_itsFacets_all();
				}

				vector_new_Weight = computeFacetWeights(myData.get_itsPlans(), vector_I, actualWeight);

				flag_0_1 = 0;

				for (int facetIdx = 0; facetIdx < vector_I.size(); facetIdx++ )
				{

					idx = int (itsFacets.size() );
					itsFacets.push_back(Facet(idx, vector_I[facetIdx].get_nbInts(), vector_new_Weight[facetIdx].size()));

					itsFacets[idx].set_plan(0, vector_I[facetIdx].getV1());
					itsFacets[idx].set_plan(1, vector_I[facetIdx].getV2());

					itsFacets[idx].set_weight(0, vector_new_Weight[facetIdx][0]);
					itsFacets[idx].set_weight(1, vector_new_Weight[facetIdx][1]);
					itsFacets[idx].set_itsActWeight(0, vector_new_Weight[facetIdx][0]);
					itsFacets[idx].set_itsActWeight(1, vector_new_Weight[facetIdx][1]);

					myData.get_itsPlans(vector_I[facetIdx].getV1()).add_itsFacets_active(idx);
					myData.get_itsPlans(vector_I[facetIdx].getV1()).add_itsFacets_all(idx);
					myData.get_itsPlans(vector_I[facetIdx].getV2()).add_itsFacets_active(idx);
					myData.get_itsPlans(vector_I[facetIdx].getV2()).add_itsFacets_all(idx);

				}

				existing_Extreme_argmaxGap = pareto_MOCG_total_extreme.findPlanWithLargestCGGap(myData.get_itsPlans(), existing_Extreme_maxGap);

				std::cout << "\t existing_Extreme_argmaxGap = " << existing_Extreme_argmaxGap
							<< "\t  existing_Extreme_maxGap = " << existing_Extreme_maxGap
							<< std::endl;

				flag_changeExtremePlan = 0;

			}

			t2_PS_details = getWallTime();
			t_PS_details_9 = t2_PS_details - t1_PS_details;
			t1_PS_details = getWallTime();

			t2_PS = getWallTime();
			tTotal_PS = t2_PS - t1_PS;
			comp_Time_PS += tTotal_PS - tTotal_reDefine;

			PS_DetailsFile << "\t" << nbGenCol_Total
							<< "\t" << tTotal_PS
							<< "\t" << comp_Time_PS;

			t2_PS_details = getWallTime();
			t_PS_details_10 = t2_PS_details - t1_PS_details;

			PS_DetailsFile << "\t " << t_PS_details_1
							<< "\t " << t_PS_details_2
							<< "\t " << t_PS_details_3
							<< "\t " << t_PS_details_4
							<< "\t " << t_PS_details_5
							<< "\t " << t_PS_details_6
							<< "\t " << t_PS_details_7
							<< "\t " << t_PS_details_8
							<< "\t " << t_PS_details_9
							<< "\t " << t_PS_details_10;

			// -- per-iteration output of the Pareto sets; iteration and time limits --
			PS_DetailsFile << "\t\t " << pareto_MOCG_total.get_nbPareto();
			PS_DetailsFile << "\t " << pareto_MOCG_total_extreme.get_nbPareto();
			PS_DetailsFile << "\t " << pareto_MOCG_general.get_nbPareto();

			PS_DetailsFile << "\t\t pareto_MOCG_total \t";

			std::cout << "\n \t pareto_MOCG_total" << std::endl;
			pareto_MOCG_total.printParetoPoints(myData.get_itsPlans_copy(), PS_DetailsFile);
			pareto_MOCG_total.writeParetoTable(myData.get_itsPlans_copy(), PS_total_File, nb_PS_Iteration);

			PS_DetailsFile << "\t\t";

			PS_DetailsFile << "\t\t pareto_MOCG_total_extreme \t";

			std::cout << "\n \t pareto_MOCG_total_extreme" << std::endl;
			pareto_MOCG_total_extreme.printParetoPoints(myData.get_itsPlans_copy(), PS_DetailsFile);
			pareto_MOCG_total_extreme.writeParetoTable(myData.get_itsPlans_copy(), PS_total_Extreme_File, nb_PS_Iteration);

			PS_DetailsFile << "\t\t pareto_MOCG_general \t";

			std::cout << "\n \t pareto_MOCG_general" << std::endl;
			pareto_MOCG_general.printParetoPoints(myData.get_itsPlans_copy(), PS_DetailsFile);
			pareto_MOCG_general.writeParetoTable(myData.get_itsPlans_copy(), PS_total_general_File, nb_PS_Iteration);

			existing_Extreme_argmaxGap = pareto_MOCG_total_extreme.findPlanWithLargestCGGap(myData.get_itsPlans(), existing_Extreme_maxGap);

			std::cout << "\t nb_PS_Iteration = " << nb_PS_Iteration
						<< "\t  itsMaxIter_P = " << myData.get_parameter().get_itsMaxIter_PS()
						<< "\n \t  plan_max_gap = " << plan_max_gap
						<< "\n \t  facet_max_gap = " << facet_max_gap
						<< "\n \t  max_gap = " << max_gap
						<< "\t  itsEpsilon_Pp = " << myData.get_parameter().get_itsEpsilon_PS()
						<< "\n \t  facet_max_gap_percent = " << facet_max_gap_percent
						<< "\n \t  plan_max_gap_percent = " << plan_max_gap_percent
						<< "\t  max_gap_percent = " << max_gap_percent
						<< "\t  itsEpsilon_Percent_P = " << myData.get_parameter().get_itsEpsilon_Percent_PS()
						<< "\n \t  comp_Time_PS = " << comp_Time_PS
						<< "\t  its_PS_MaxTime = " << myData.get_parameter().get_its_PS_MaxTime()
						<< std::endl;

			if (nb_PS_Iteration > myData.get_parameter().get_itsMaxIter_PS() )
			{
				stopCriterion_PS = 1;
				std::cout << "========================================== " << std::endl;
				std::cout << "stop the Pareto surface loop because of number of iterations. " << std::endl;
				BCG_DetailsFile << "stop the Pareto surface loop because of number of iterations. " << std::endl;
			}
			else if (comp_Time_PS > myData.get_parameter().get_its_PS_MaxTime() || iterationLimitReached())
			{
				stopCriterion_PS = 1;
				std::cout << "========================================== " << std::endl;
				const char * reason = iterationLimitReached() ? "iteration limit (--max-iterations). " : "CPU time. ";
				std::cout << "stop the Pareto surface due to " << reason << comp_Time_PS << std::endl;
				BCG_DetailsFile << "stop the Pareto surface due to " << reason << comp_Time_PS << std::endl;
			}

		}

		// ---- Final summary: gaps of the final fronts, plans and facets, MainResults values ----
		computeFacetLowerBoundPoints(myData.get_itsPlans(), itsFacets);

		pareto_MOCG_general.addFacetLowerBoundLines(itsFacets);

		facet_max_gap_index = pareto_MOCG_total.findLargestFacetGapToLBPoint(myData.get_itsPlans(), itsFacets);

		facet_max_gap_index = pareto_MOCG_total_extreme.findLargestFacetGap(myData.get_itsPlans(), itsFacets, itsLowerParetoFront, facet_max_gap);

		std::cout << "\n \n \t Plans " << std::endl;
		PS_DetailsFile << "\n \n \t Plans " << std::endl;

		vector < int > tempFacets2;

		for ( int iii=0; iii< myData.get_itsPlan_size(); iii++)
		{
			if (myData.get_itsPlans(iii).get_isActive() == 0)
			{
				continue;
			}

			std::cout << " \t \t Plan = " << myData.get_itsPlans(iii).get_planID() << "\t x = "
					<< myData.get_itsPlans(iii).get_its_obj_o(0)
					<< "\t y = "
					<< myData.get_itsPlans(iii).get_its_obj_o(1)
					<< "\n \t\t \t w1 = "
					<< myData.get_itsPlans(iii).get_itemWeight_o(0)
					<< "\t w2 = "
					<< myData.get_itsPlans(iii).get_itemWeight_o(1)
					<< std::endl;

			PS_DetailsFile << "\t \t Plan = " << myData.get_itsPlans(iii).get_planID() << "\t x = "
					<< myData.get_itsPlans(iii).get_its_obj_o(0)
					<< "\t y = "
					<< myData.get_itsPlans(iii).get_its_obj_o(1)
					<< "\n \t\t \t w1 = "
					<< myData.get_itsPlans(iii).get_itemWeight_o(0)
					<< "\t w2 = "
					<< myData.get_itsPlans(iii).get_itemWeight_o(1)
					<< std::endl;

			std::cout << "\t \t \t Active Facets	= " ;
			PS_DetailsFile << "\t \t \t Active Facets	= " ;

			tempFacets2 = myData.get_itsPlans(iii).get_itsFacets_active();

			for (int plidx2 = 0 ; plidx2 < tempFacets2.size(); plidx2++)
			{
				std::cout << tempFacets2[plidx2] << "\t";
				PS_DetailsFile << tempFacets2[plidx2] << "\t";
			}

			std::cout << "\n ";
			std::cout << " \t \t \t  Plan Gap = "<< myData.get_itsPlans(iii).get_itsGap() <<std::endl;
			std::cout << " \t \t \t  Plan Gap LPF = "<< myData.get_itsPlans(iii).get_itsGap_LPF() <<std::endl;
			std::cout << " \t \t \t Plan Gap Percent = "<< myData.get_itsPlans(iii).get_itsGapPercent() <<std::endl;
			std::cout << " \t \t \t Plan Gap Percent LPF = "<< myData.get_itsPlans(iii).get_itsGapPercent_LPF() <<std::endl;
			std::cout << "\n ";

			PS_DetailsFile << "\n ";
			PS_DetailsFile << " \t \t \t  Plan Gap = "<< myData.get_itsPlans(iii).get_itsGap() <<std::endl;
			PS_DetailsFile << " \t \t \t  Plan Gap LPF = "<< myData.get_itsPlans(iii).get_itsGap_LPF() <<std::endl;
			PS_DetailsFile << " \t \t \t Plan Gap Percent = "<< myData.get_itsPlans(iii).get_itsGapPercent() <<std::endl;
			PS_DetailsFile << " \t \t \t Plan Gap Percent LPF = "<< myData.get_itsPlans(iii).get_itsGapPercent_LPF() <<std::endl;
			PS_DetailsFile << "\n ";
		}

		std::cout << "\n \t Facets " << std::endl;
		PS_DetailsFile << "\n \t Facets " << std::endl;
		for ( int iii=0; iii< itsFacets.size(); iii++)
		{
			if (itsFacets[iii].get_isActive() == 0 )
				continue;

			std::cout << " \t \t Facet = " << itsFacets[iii].get_facetID() << "\t w1 = "
					<< itsFacets[iii].get_itsWeight(0)
					<< "\t w2 = "
					<< itsFacets[iii].get_itsWeight(1)
					<< std::endl;

			PS_DetailsFile << " \t \t Facet = " << itsFacets[iii].get_facetID() << "\t w1 = "
					<< itsFacets[iii].get_itsWeight(0)
					<< "\t w2 = "
					<< itsFacets[iii].get_itsWeight(1)
					<< std::endl;

			std::cout << "\t \t \t  Fascet lower bound point	= " << itsFacets[iii].get_I_point_LB(0)
						<< "\t " << itsFacets[iii].get_I_point_LB(1)
						<< std::endl;

			std::cout << "\t \t \t  Active Plans	= " ;
			PS_DetailsFile << "\t \t \t  Active Plans	= " ;

			tempFacets2 = itsFacets[iii].get_planID();
			for (int plidx2 = 0 ; plidx2 < tempFacets2.size(); plidx2++)
			{
				std::cout << tempFacets2[plidx2] << "\t";
				PS_DetailsFile << tempFacets2[plidx2] << "\t";
			}

			std::cout << "\n ";
			std::cout << " \t \t \t Facet Gap = "<< itsFacets[iii].get_itsGap() <<std::endl;
			std::cout << " \t \t \t Facet Gap percent = "<< itsFacets[iii].get_itsGapPercent() <<std::endl;
			std::cout << "\n ";

			PS_DetailsFile << "\n ";
			PS_DetailsFile << " \t \t \t Facet Gap = "<< itsFacets[iii].get_itsGap() <<std::endl;
			PS_DetailsFile << " \t \t \t Facet Gap percent = "<< itsFacets[iii].get_itsGapPercent() <<std::endl;
			PS_DetailsFile << "\n ";
		}

		// no active facet (findLargestFacetGap returns -1): only point gaps are compared
		facet_max_gap = facet_max_gap_index >= 0 ? itsFacets[facet_max_gap_index].get_itsGap() : -1;
		facet_max_gap_percent = facet_max_gap_index >= 0 ? itsFacets[facet_max_gap_index].get_itsGapPercent() : -1;

		if (plan_max_gap >= facet_max_gap)
		{
			max_gap = plan_max_gap;
			max_gap_percent = plan_max_gap_percent;

			flag_max_gap = 0;
		}
		else{
			max_gap = facet_max_gap;
			max_gap_percent = facet_max_gap_percent;

			flag_max_gap = 1;
		}

		// Summary for MainResults.log: number of plans on the upper Pareto front (ESN points)
		// and their total number of apertures. The Pareto set stores solution indices; a
		// plan that was continued can appear with several solutions, so map each solution
		// to its plan and count every plan once.
		vector < int > finalParetoSolutions = pareto_MOCG_total_extreme.get_paretoSolutions();
		std::set < int > finalParetoPlans;
		for (int pIdx10 = 0 ; pIdx10 < (int) finalParetoSolutions.size(); pIdx10++)
			finalParetoPlans.insert(pareto_MOCG_total_extreme.get_solutions_Plans(finalParetoSolutions[pIdx10]));
		main_MOCG_total_extreme_nbPareto = finalParetoPlans.size();
		main_MOCG_total_extreme_cols = 0;
		for (int pIdx11 : finalParetoPlans)
			main_MOCG_total_extreme_cols += myData.get_itsPlans(pIdx11).get_nb_itsApertures();

		itsLowerParetoFront.print();
		itsLowerParetoFront.print(PS_DetailsFile);

	}

	std::cout 	<< "\t max_gap = "  << max_gap
				<< "\t max_gap_percent = "  << max_gap_percent
				<< std::endl;

	PS_DetailsFile 	<< "\t max_gap = "  << max_gap
					<< "\t max_gap_percent = "  << max_gap_percent
					<< std::endl;

	std::cout << "\n Total Time is = "<< "\t" << comp_Time_PS  << " \t and the maximum gap is " << facet_max_gap << std::endl;
	PS_DetailsFile << "\n Total Time is = "<< "\t" << comp_Time_PS  << " \t and the maximum gap is " << facet_max_gap << std::endl;

	compTimeMain = comp_Time_PS;
	main_facet_max_gap_percent= max_gap_percent;
	main_facet_max_gap = max_gap;

	BCG_DetailsFile.close();

	return successfulCriterion;
}

// Returns an ESN plan whose weight vector equals new_Weight, or -1.
int PCGSolver::checkNewInOld_o(vector < Plan > & itsPlans, ColVector_double & new_Weight, Pareto_MOCG & pareto_MOCG_total_extreme)
{
	bool flag_equal;
	int objidx;
	int plan_equal = -1;
	int pid;
	vector < int > extremePlans;

	for ( int paretoId = 0; paretoId < pareto_MOCG_total_extreme.get_nbPareto(); paretoId++)
	{
		int paretoSol = pareto_MOCG_total_extreme.get_paretoSolutions(paretoId);
		extremePlans.push_back(pareto_MOCG_total_extreme.get_solutions_Plans(paretoSol));
	}

	for (int tempid = 0 ; tempid < extremePlans.size(); tempid ++)	{

		flag_equal = 1;

		pid = extremePlans[tempid];

		for (int objidx2 = 0; objidx2 < nbO; objidx2++)	{

			if (itsPlans[pid].get_itemWeight_o(objidx2) !=  new_Weight[objidx2])	{
				flag_equal = 0;
				break;
			}
		}

		if (flag_equal == 1)	{

			plan_equal = pid;
			break;
		}
	}

	return plan_equal;
}

// Continues column generation (CG-BCG) for plan planCounter until its gap is at most its target
// phi (or another stopping criterion holds), then stores the RMP state in the plan and updates
// the Pareto sets and the lower Pareto front. continueCG_nbNewColumns returns the number of new
// columns; t_1 shifts the clock for the time limit; tTotal_reDefine is the time of the objective
// redefinition (excluded from the PCG time).
void PCGSolver::continueColumnGeneration(int planCounter, MyData & myData, BCG & mrBCG, AperturePricing & prProblem,
							ofstream & BCG_DetailsFile, ofstream & IterationFile,
							ofstream & IterationCompTimeFile,
							ofstream &  CompTimeDetailsFile,
							bool flag_select_new,
							ofstream & PS_DetailsFile,
							int & continueCG_nbNewColumns, double t_1, double & tTotal_reDefine)
{

	std::cout << "\n \t \t \t ============= Beginning of continueColumnGeneration \n " << std::endl;

	int nbIteration; 			// nb of iteration
	bool stopCriterion = 0;
	double t1, t2, tTotal;	// to calculate local times
	double t1_CGC, t2_CGC, tTotal_CGC;	// to calculate the time of each iteration
	double t1_Pricing, t2_Pricing, tTotal_Pricing;	// to calculate the time of each iteration
	double t1_BCG, t2_BCG, tTotal_BCG;	// to calculate the time of each iteration
	double t1_loop, t2_loop, tTotal_loop;	// to calculate the time of each iteration
	double t1_reDefine, t2_reDefine;	// to calculate the time of each iteration

	tTotal_reDefine = 0;

	double timeInFunc;

	bool dualGetFlag; 						// 1: get dual results in master model; 0: do not get.

	double objective = 9999999999999;		// the objective function of the master model returned to this function
	double objValue;

	bool flag_alarm = 0;					// to show the maste is in the last iterations or not
	bool flag_optimality = 0;
	bool flag_pricing_run = 1;
	bool flag_apertureAdd = 0;
	bool flag_check_nondominated;

	double pricing_bestObj;
	double computeGradientTime = 0;

	bool isInserted_MOCG;
	bool isInserted_MOCG_extreme;
	vector < int > removedParetoSolution;

	double  compTime_CG = 0;

	double deltaF_at_out;
	double deltaF_st_out;
	double deltaF_xt_out;
	double deltaF_wt_out;

	ColVector_double finalx_dense;
	ColVector_double grad_finalx_dense;
	vector < ColVector_double > grad_finalx_dense_s (myData.get_itsNbTissues());
	vector < ColVector_double > grad_finalx_dense_o (nbO);

	int nbNonZeroGamma;

	vector < int > 	itsActStructObj = myData.get_itsActStructObj();
	int objidx;

	vector < double >  tempObj_MOCG(myData.get_itsNbTissues());
	RowVector_double tempObj_MOCG2 (myData.get_itsNbTissues());

	tempObj_MOCG2.setZero();

	vector < double >  tempObj_MOCG_o(nbO);
	RowVector_double tempObj_MOCG2_o (nbO);

	tempObj_MOCG2_o.setZero();

	vector < int > structObjs = myData.get_itsActStructObj();

	// flag_select_new = 1: load the plan, set the objective for its weights and recompute the
	// objective, gradient and duals; 0: load the stored state of the plan as it is
	if (flag_select_new == 1)
	{
		transfer_Plan_TO_BCG(mrBCG, myData.get_itsPlans(planCounter));

		mrBCG.resetBoundsForLoadedPlan(myData, planCounter);

		t1_reDefine = getWallTime();

		mrBCG.setPlanObjective_denseOnly(planCounter);

		t2_reDefine = getWallTime();
		tTotal_reDefine = t2_reDefine - t1_reDefine;

		finalx_dense = mrBCG.get_mpGamma_dense();

		objValue =  mrBCG.updateViolationsAndObjective(finalx_dense, 1, 1);;

		mrBCG.set_mpGamma_dense(finalx_dense);
		mrBCG.set_mpObj(objValue);

		grad_finalx_dense = mrBCG.get_grad_mpGamma_dense();
		grad_finalx_dense_s = mrBCG.get_grad_mpGamma_dense_s();
		grad_finalx_dense_o = mrBCG.get_grad_mpGamma_dense_o();

		mrBCG.computeGradient_perObjective(finalx_dense, grad_finalx_dense, grad_finalx_dense_s, grad_finalx_dense_o);

		mrBCG.set_grad_mpGamma_dense(grad_finalx_dense);
		mrBCG.set_grad_mpGamma_dense_s(grad_finalx_dense_s);
		mrBCG.set_grad_mpGamma_dense_o(grad_finalx_dense_o);

		mrBCG.computePricingDuals(dualValues);
	}
	else{
		transfer_Plan_TO_BCG(mrBCG, myData.get_itsPlans(planCounter));

		dualValues = myData.get_itsPlans(planCounter).get_itsDualValues();
	}

	std::cout << "\n \t \t \t Plan = " << planCounter << "\n";

	int itemCounter;

	t1_CGC = getWallTime();

	int CG_continue_iter = 0;
	continueCG_nbNewColumns = 0;

	nbIteration = myData.get_itsPlans(planCounter).get_nbIteration();

	while (!stopCriterion) 	{

		t1_loop = getWallTime();

		CG_continue_iter ++;

		std::cout << "\n \t \t \t \t CG_continue_iter = " << CG_continue_iter << std::endl;

		newApertures.clear();

		t1 = getWallTime();

		dualGetFlag = 1;
		
		cout << "\t \t \t \t \t  # Total Apertures = " << mrBCG.get_size_mpPoolApertures()   << "\t";
		objective = mrBCG.bcgStep_beforePricing(dualValues, dualGetFlag, flag_alarm,
											  voxelDose_vUp_Normal, voxelDose_vLow_Tumor,
											  voxelDose_Z, nbIteration,  BCG_DetailsFile,
											  flag_pricing_run, timeInFunc, IterationFile);

		t2 = getWallTime();
		tTotal = t2 - t1;
		tTotal_BCG = tTotal;

		computeGradientTime = 0;

		t1 = getWallTime();
		if (flag_pricing_run == 1)
		{
			std::cout << "\n \t \t \t \t Run Pricing as flag_pricing_run = " << flag_pricing_run << std::endl;
			pricing_aperture(myData, nbIteration, IterationFile, IterationCompTimeFile, prProblem, computeGradientTime);

		}
		else
		{
			std::cout << "\n \t \t \t \t Skip Pricing as flag_pricing_run = " << flag_pricing_run << std::endl;
		}
		t2 = getWallTime();
		tTotal_Pricing = t2 - t1;

		if (newApertures.size() > 1 )
		{
			std::cout << "\t \t \t \t nb new columns more than 1 !. We stop here to see what happened. " << std::endl;
			exit(1);
		}

		if (newApertures.size() > 0 )
		{
			pricing_bestObj = newApertures[0].get_itsObj();
			continueCG_nbNewColumns++;
		}

		compTime += tTotal;

		if ( newApertures.size() > 0 )
		{

			newApertures[0].calcul_itsVoxelEffect_Total(myData.get_sector(newApertures[0].get_itsSec()));

		}

		t1 = getWallTime();

		objective = mrBCG.bcgStep_afterPricing(dualValues, dualGetFlag, flag_alarm,
						  voxelDose_vUp_Normal, voxelDose_vLow_Tumor,
						  voxelDose_Z, nbIteration , newApertures[0],
						  flag_apertureAdd,  newApertures.size() ,
						  deltaF_at_out, deltaF_st_out,
						  deltaF_xt_out, deltaF_wt_out, BCG_DetailsFile,
						  flag_optimality, flag_pricing_run, planCounter, timeInFunc);

		t2 = getWallTime();
		tTotal_BCG += timeInFunc;

		mrBCG.computeDoseAllVoxels(voxelDose_Z);

		myData.get_itsPlans(planCounter).set_its_obj(objective);

		for (int objidx2 = 0; objidx2 < itsActStructObj.size() ; objidx2++)
		{
			objidx = itsActStructObj[objidx2];

			myData.get_itsPlans(planCounter).set_its_obj_s(objidx, mrBCG.transfer_obj_s(objidx));
			myData.get_itsPlans(planCounter).set_its_LB_s(objidx, mrBCG.get_value_LB_s(objidx));

			myData.get_itsPlans(planCounter).set_its_Actobj_s(objidx, mrBCG.transfer_obj_s(objidx));
			myData.get_itsPlans(planCounter).set_its_ActLB_s(objidx, mrBCG.get_value_LB_s(objidx));
		}

		for (int objidx = 0; objidx < nbO ; objidx++)
		{

			myData.get_itsPlans(planCounter).set_its_obj_o(objidx, mrBCG.transfer_obj_o(objidx));
			myData.get_itsPlans(planCounter).set_its_LB_o(objidx, mrBCG.get_value_LB_o(objidx));

		}

		compTime_CG += (tTotal_Pricing + tTotal_BCG);
		nbNonZeroGamma = mrBCG.cleanAndCountNonZeroIntensities();

		mrBCG.writeDVHValues(voxelDose_Z, planCounter, BCG_DetailsFile, myData.get_itsPlans(planCounter).get_itsDVHObj());

		nbIteration++;
		nbCGIterationsTotal++;

		t2_loop = getWallTime();
		tTotal_loop = t2_loop - t1_loop;

		// Stopping test: no improving aperture at an optimal x, time limit, gap <= target phi or
		// relative gap <= epsilon %

		for (int objidx2 = 0; objidx2 < structObjs.size(); objidx2++)
		{
			objidx = structObjs[objidx2];
			tempObj_MOCG2[objidx] = myData.get_itsPlans(planCounter).get_its_obj_s(objidx);
		}

		for (int objidx = 0; objidx < nbO; objidx++)
		{
			tempObj_MOCG2_o[objidx] = myData.get_itsPlans(planCounter).get_its_obj_o(objidx);
		}

		flag_check_nondominated = pareto_MOCG_total_extreme.check_nondominated(tempObj_MOCG2, planCounter);

		myData.get_itsPlans(planCounter).set_its_obj(objective);
		myData.get_itsPlans(planCounter).set_its_LB(mrBCG.get_value_LB());
		myData.get_itsPlans(planCounter).set_itsGap(objective - mrBCG.get_value_LB());

		cout  << fixed << "\n \t \t \t \t  gap = " << myData.get_itsPlans(planCounter).get_itsGap();
		cout  << fixed << "\n \t \t \t \t itsTargetPhi = " << myData.get_itsPlans(planCounter).get_itsTargetPhi() ;

		cout  << fixed << "\n \t \t \t \t  gap Percentage = " << myData.get_itsPlans(planCounter).get_itsGapPercent();
		cout  << fixed << "\n \t \t \t \t itsEpsilon_Percent_P = " <<myData.get_parameter().get_itsEpsilon_Percent_PS() << "\n";

		cout  << fixed << "\n \t \t \t \t nb_itsAperturesp = " << myData.get_itsPlans(planCounter).get_nb_itsApertures() ;
		cout  << fixed << "\n \t \t \t \t  time = " << (getWallTime() + t_1) ;

		if (
			((pricing_bestObj >= 0) && (flag_optimality == 1))
			|| (((getWallTime() + t_1) > myData.get_parameter().get_its_PS_MaxTime()) )
			|| iterationLimitReached()  // --max-iterations
			|| ((myData.get_itsPlans(planCounter).get_itsGap() <= myData.get_itsPlans(planCounter).get_itsTargetPhi()) )  // target distance
			|| ((myData.get_itsPlans(planCounter).get_itsGapPercent() <= myData.get_parameter().get_itsEpsilon_Percent_PS()) )  // target distance	%
		   )
		{

			if (myData.get_itsPlans(planCounter).get_itsGap() <= myData.get_itsPlans(planCounter).get_itsTargetPhi())
			{
				cout <<  "\t \t \t the current solution is Phi close to optimal  " << endl;
				cout <<  "\t \t \t nb columns =  " << mrBCG.get_gamma_size() << endl;
				cout <<  "\t \t \t gap  =  " << myData.get_itsPlans(planCounter).get_itsGap() << endl;
				cout <<  "\t \t \t target Phi =  " << myData.get_itsPlans(planCounter).get_itsTargetPhi() << endl;

				cout <<  "\t \t \t mrBCG.get_size_mpPoolApertures() =  " << mrBCG.get_size_mpPoolApertures() << endl;

			}

			if (getWallTime() + t_1 > myData.get_parameter().get_its_PS_MaxTime())
			{
				cout <<  "\t \t \t time is o "  << getWallTime() + t_1 << endl;
				cout <<  "\t \t \t the time is over  " << endl;

			}

			if (myData.get_itsPlans(planCounter).get_itsGapPercent() <= myData.get_parameter().get_itsEpsilon_Percent_PS())
			{
				cout <<  "\t \t \t the plan is  itsEpsilon_Percent close to lower bound " << endl;
				cout <<  "\t \t \t Gap percent =  " << myData.get_itsPlans(planCounter).get_itsGapPercent() << endl;
				cout <<  "\t \t \t itsEpsilon_Percent  =  " << myData.get_parameter().get_itsEpsilon_Percent_PS() << endl;

			}

			if (flag_optimality == 1)
			{
				cout <<  "\t \t \t the current solution is optimal for case 5 and there is also no improving column. " << endl;
			}

			stopCriterion = 1;
			break;

		}
	}

	// store the final state in the plan; update the Pareto sets and the lower Pareto front
	t2_CGC = getWallTime();
	tTotal_CGC = t2_CGC - t1_CGC;
	cout << "\n \t \t \t column generation wall clock time (Sec.) = " << tTotal_CGC << std::endl;

	PS_DetailsFile << "\t" << CG_continue_iter;
	PS_DetailsFile << "\t" << continueCG_nbNewColumns;
	PS_DetailsFile << "\t" << tTotal_CGC;

	mrBCG.computeDoseAllVoxels(voxelDose_Z);
	objective = mrBCG.get_mpObj();

	cout << fixed << "\t \t \t  Final Obj = " << objective << std::endl;

	myData.get_itsPlans(planCounter).set_its_obj(objective);

	myData.get_itsPlans(planCounter).set_its_LB(mrBCG.get_value_LB());
	cout  << fixed << "\t \t \t  Final LB = " << myData.get_itsPlans(planCounter).get_its_LB() << "\n";
	double avg_LB = 0;

	for (int objidx2 = 0; objidx2 < itsActStructObj.size() ; objidx2++)
	{

		objidx = itsActStructObj[objidx2];

		myData.get_itsPlans(planCounter).set_its_obj_s(objidx, mrBCG.transfer_obj_s(objidx));
		myData.get_itsPlans(planCounter).set_its_LB_s(objidx, mrBCG.get_value_LB_s(objidx));

		myData.get_itsPlans(planCounter).set_its_Actobj_s(objidx, mrBCG.transfer_obj_s(objidx));
		myData.get_itsPlans(planCounter).set_its_ActLB_s(objidx, mrBCG.get_value_LB_s(objidx));

		avg_LB += myData.get_itsPlans(planCounter).get_its_LB_s(objidx) * myData.get_tissue(objidx).get_itsWeight();

		tempObj_MOCG[objidx] = myData.get_itsPlans(planCounter).get_its_obj_s(objidx);
		tempObj_MOCG2[objidx] = myData.get_itsPlans(planCounter).get_its_obj_s(objidx);
	}

	for (int objidx = 0; objidx < nbO ; objidx++)
	{

		myData.get_itsPlans(planCounter).set_its_obj_o(objidx, mrBCG.transfer_obj_o(objidx));
		myData.get_itsPlans(planCounter).set_its_LB_o(objidx, mrBCG.get_value_LB_o(objidx));

		std::cout << "\t \t \t \t objidx = " << objidx
					<< "    weight o = " <<  myData.get_itsPlans(planCounter).get_itemWeight_o(objidx)
					<< "     Plan obj value  o = " <<  myData.get_itsPlans(planCounter).get_its_obj_o(objidx)
					<< "     Plan LB value  o= " <<  myData.get_itsPlans(planCounter).get_its_LB_o(objidx)
					<< std::endl;

		tempObj_MOCG_o[objidx] = myData.get_itsPlans(planCounter).get_its_obj_o(objidx);
		tempObj_MOCG2_o[objidx] = myData.get_itsPlans(planCounter).get_its_obj_o(objidx);
	}

	for (int tempInt = 0; tempInt < structObjs.size(); tempInt++)
	{

		myData.get_itsPlans(planCounter).set_its_Actobj_s_select(tempInt, mrBCG.transfer_obj_s(structObjs[tempInt]));
		myData.get_itsPlans(planCounter).set_its_obj_s(structObjs[tempInt], mrBCG.transfer_obj_s(structObjs[tempInt]));

		myData.get_itsPlans(planCounter).set_its_ActLB_s_select(tempInt, mrBCG.get_value_LB_s(structObjs[tempInt]));
		myData.get_itsPlans(planCounter).set_its_LB_s(structObjs[tempInt], mrBCG.get_value_LB_s(structObjs[tempInt]));

	}

	std::cout << "\t \t \t flag_select_new = " << flag_select_new << std::endl;
	std::cout << "\t \t \t Plan gap = " <<  myData.get_itsPlans(planCounter).get_itsGap() << std::endl;
	std::cout << "\t \t \t Plan gap % = " <<  myData.get_itsPlans(planCounter).get_itsGapPercent() << std::endl;

	if (flag_select_new == 0)
	{
		pareto_MOCG_total.erase(planCounter);
		pareto_MOCG_total_extreme.erase(planCounter);
	}

	isInserted_MOCG = pareto_MOCG_total.insertNonDominated(tempObj_MOCG2_o, nbIteration, planCounter, removedParetoSolution);

	std::cout << "\n \t \t \t isInserted_MOCG = " << isInserted_MOCG << std::endl;

	pareto_MOCG_general.insertNonDominated(tempObj_MOCG2_o, nbIteration, planCounter, removedParetoSolution);

	if (isInserted_MOCG == 1 && pareto_MOCG_total_extreme.get_nbPareto() < 2 )
	{
		std::cout << "\t \t \t First isInserted_MOCG loop"  << std::endl;
		isInserted_MOCG_extreme = pareto_MOCG_total_extreme.insertNonDominated(tempObj_MOCG2_o, nbIteration, planCounter, removedParetoSolution);
	}
	else if (isInserted_MOCG == 1 && nbO == 2)
	{
		std::cout << "\t \t \t Second isInserted_MOCG loop"  << std::endl;
		isInserted_MOCG_extreme = pareto_MOCG_total_extreme.insertExtremeSupported(tempObj_MOCG2_o, nbIteration, planCounter, removedParetoSolution);
	}

	std::cout << "\n \t \t \t pareto_MOCG_total Insert:   IsInserted = "  <<  isInserted_MOCG
			<< "\t removed Pareto Solution  = ";
	for (int tempIndex = 0; tempIndex < removedParetoSolution.size(); tempIndex++)
			std::cout << "\t" << removedParetoSolution[tempIndex];
	std::cout << std::endl;

	std::cout << "\t \t \t itemWeight_o" << std::endl;
	std::cout << "\t \t \t \t 0 " << myData.get_itsPlans(planCounter).get_itemWeight_o(0) << std::endl;
	std::cout << "\t \t \t \t 1 " << myData.get_itsPlans(planCounter).get_itemWeight_o(1) << std::endl;
	pareto_MOCG_general.insert_LB_o(mrBCG.get_value_LB_o(), myData.get_itsPlans(planCounter).get_itemWeight_o(), myData.get_parameter().get_flag_lowerParetoFront());
	pareto_MOCG_general.add_LB_Plan(pareto_MOCG_general.get_nb_LB_points() -1 , planCounter);

	LB_struct 	LB_point_50 = pareto_MOCG_general.get_LB_points(pareto_MOCG_general.get_nb_LB_points ()-1);
	bool 		flag_insert_LB_LPF = itsLowerParetoFront.insert(LB_point_50);

	std::cout << "\n \t flag_insert_LB_LPF = " << flag_insert_LB_LPF << std::endl;
	itsLowerParetoFront.print();

	std::cout << "\n \t \t \t Plan nb apertures = " << myData.get_itsPlans(planCounter).get_nb_itsApertures() << std::endl;

	int  apertureNum;
	int nbAperturesInSector;
	for (int secIdxx = 0; secIdxx < myData.get_itsNbSectors() ; secIdxx++)
	{
		nbAperturesInSector = myData.get_itsPlans(planCounter).get_nb_apertures_per_sector_itsSectorApertures(secIdxx);

		if (nbAperturesInSector == 0)
			continue;

		std::cout << "\t \t \t \t Beam Angle = " << secIdxx << "\t Plan nb apertures per Beam Angle = " << myData.get_itsPlans(planCounter).get_nb_apertures_per_sector_itsSectorApertures(secIdxx) << "\t : apertures =  \n";

		for (int apertureIdxx = 0 ; apertureIdxx < myData.get_itsPlans(planCounter).get_nb_apertures_per_sector_itsSectorApertures(secIdxx); apertureIdxx++)
		{
			apertureNum = myData.get_itsPlans(planCounter).get_itsSectorApertures(secIdxx, apertureIdxx);
			std::cout << "\t \t \t \t \t aperture " << apertureNum << "\t final value = " << mrBCG.get_mpGamma_dense(apertureNum) << std::endl;
		}
		std::cout  << std::endl;
	}

	myData.get_itsPlans(planCounter).set_its_dose_value(voxelDose_Z);
	myData.get_itsPlans(planCounter).set_mpGamma_dense(mrBCG.get_mpGamma_dense());

	mrBCG.computePricingDuals(dualValues);
	myData.get_itsPlans(planCounter).set_itsDualValues(dualValues);

	transfer_BCG_To_Plan(mrBCG, myData.get_itsPlans(planCounter));

	myData.get_itsPlans(planCounter).set_nbIterationn(nbIteration);
	myData.get_itsPlans(planCounter).set_mpPoolApertures( mrBCG.get_mpPoolApertures_copy() );

	std::cout << "\n \t \t \t End of CG_continue ! \n \t \t \t  =============== \n " << std::endl;

}

// For each active facet not yet analysed: intersection point of the lower-bound lines
// (w_I . y = w_I . LB_I) of its two plans (the facet's lower-bound point on the LPF).
void PCGSolver::computeFacetLowerBoundPoints(vector < Plan > & itsPlans, vector <Facet> & itsFacets){

	std::cout << "\n \t IntersectWeightLowerbound_II_50  - o"    << std::endl;

	int k;

	densMatrix_double A(nbO,nbO);
	densMatrix_double mat_Weight(nbO,nbO);

	ColVector_double b(nbO);
	ColVector_double I_Bar(nbO);

	Line2 LB_I1;
	Line2 LB_I2;

	int I1, I2;

	ColVector_double			I_point_LB;

	for (int i = 0; i < itsFacets.size(); i++)
	{

		if (itsFacets[i].get_isActive() == 0 )
		{
			 std::cout << "\t Facet " << itsFacets[i].get_facetID() << " is not active \n " ;
			continue;
		}
		else if (itsFacets[i].get_isActive() == 0 || itsFacets[i].get_isAnalyzed_intersect() == 1)
		{
			 std::cout << "\t Facet " << itsFacets[i].get_facetID() << " is analized before \n " ;
			continue;
		}

		I1 = itsFacets[i].get_planID(0);
		I2 = itsFacets[i].get_planID(1);

		for (int j = 0; j < nbO; j++)
		{
			A(0,j) = itsPlans[I1].get_its_LB_o(j);
			A(1,j) = itsPlans[I2].get_its_LB_o(j);

			mat_Weight(0,j) = itsPlans[I1].get_itemWeight_o(j);
			mat_Weight(1,j) = itsPlans[I2].get_itemWeight_o(j);

		}

		b[0] = A.row(0) *  mat_Weight.row(0).transpose();
		b[1] = A.row(1) *  mat_Weight.row(1).transpose();

		LB_I1 = Line2(mat_Weight.row(0), A.row(0));
		LB_I2 = Line2(mat_Weight.row(1), A.row(1));
		I_point_LB = LB_I1.intersection(LB_I2);

		itsFacets[i].set_I_point_LB(I_point_LB);
		itsFacets[i].set_isAnalyzed_intersect(1);

	}

}

// Copies the RMP state (columns, x, active set, gradients, violations, objective data, lower
// bounds, BCG parameters) from the BCG object into a plan.
void PCGSolver::transfer_BCG_To_Plan(BCG & mrBCG, Plan & plan){

	plan.set_itsRun(mrBCG.get_itsRun());

	plan.set_mpGamma(mrBCG.get_mpGamma());

	plan.set_mpGamma_dense(mrBCG.get_mpGamma_dense());

	plan.set_gamma(mrBCG.get_gamma());
	plan.set_St(mrBCG.get_St());
	plan.set_f_dense(mrBCG.get_f_dense());
	plan.set_grad_mpGamma_dense(mrBCG.get_grad_mpGamma_dense());
	plan.set_mpVuPNorm_dense(mrBCG.get_mpVuPNorm_dense());
	plan.set_mpVuPTum_dense(mrBCG.get_mpVuPTum_dense());
	plan.set_mpVlow_dense(mrBCG.get_mpVlow_dense());
	plan.set_mpZ_dense(mrBCG.get_mpZ_dense());
	plan.set_A_Con_Z_j_dense(mrBCG.get_A_Con_Z_j_dense());
	plan.set_A_Con_VupNorm_j_dense(mrBCG.get_A_Con_VupNorm_j_dense());
	plan.set_A_Con_VupTum_j_dense(mrBCG.get_A_Con_VupTum_j_dense());
	plan.set_A_Con_Vlow_j_dense(mrBCG.get_A_Con_Vlow_j_dense());
	plan.set_mpGamma_select_dense(mrBCG.get_mpGamma_select_dense());
	plan.set_delta_f_select_dense(mrBCG.get_delta_f_select_dense());

	plan.set_delta_f_select_dense_s(mrBCG.get_delta_f_select_dense_s());
	plan.set_delta_f_select_dense_o(mrBCG.get_delta_f_select_dense_o());
	plan.set_A_Con_VupNorm_j_select_dense(mrBCG.get_A_Con_VupNorm_j_select_dense());
	plan.set_A_Con_VupTum_j_select_dense(mrBCG.get_A_Con_VupTum_j_select_dense());
	plan.set_A_Con_Vlow_j_select_dense(mrBCG.get_A_Con_Vlow_j_select_dense());

	plan.set_f_VupNorm_j_dense(mrBCG.get_f_VupNorm_j_dense());
	plan.set_f_VupTum_j_dense(mrBCG.get_f_VupTum_j_dense());
	plan.set_f_Vlow_j_dense(mrBCG.get_f_Vlow_j_dense());

	plan.set_g_VupNorm_j_dense(mrBCG.get_g_VupNorm_j_dense());
	plan.set_g_VupTum_j_dense(mrBCG.get_g_VupTum_j_dense());
	plan.set_g_Vlow_j_dense(mrBCG.get_g_Vlow_j_dense());

	plan.set_f_VupNorm_j_s_dense(mrBCG.get_f_VupNorm_j_s_dense());
	plan.set_f_VupTum_j_s_dense(mrBCG.get_f_VupTum_j_s_dense());
	plan.set_f_Vlow_j_s_dense(mrBCG.get_f_Vlow_j_s_dense());

	plan.set_f_VupNorm_j_o_dense(mrBCG.get_f_VupNorm_j_o_dense());
	plan.set_f_VupTum_j_o_dense(mrBCG.get_f_VupTum_j_o_dense());
	plan.set_f_Vlow_j_o_dense(mrBCG.get_f_Vlow_j_o_dense());

	plan.set_A_Con_Z_j_Total(mrBCG.get_A_Con_Z_j_Total());

	plan.set_its_obj_s( mrBCG.get_mpObj_s() );
	plan.set_its_obj_o( mrBCG.get_mpObj_o() );
	plan.set_its_obj( mrBCG.get_mpObj() );

	plan.set_its_LB_s ( mrBCG.get_value_LB_s() );
	plan.set_its_LB_o ( mrBCG.get_value_LB_o() );
	plan.set_its_LB_s2 ( mrBCG.get_value_LB_s2() );
	plan.set_its_LB ( mrBCG.get_value_LB() );

	plan.set_FW_dualGapEst_phi ( mrBCG.get_FW_dualGapEst_phi() );

	plan.set_flag_update_LB ( mrBCG.get_flag_update_LB() );
	plan.set_flag_skipPricing ( mrBCG.get_flag_skipPricing() );

}

// Loads the stored RMP state of a plan into the BCG object (inverse of transfer_BCG_To_Plan).
void PCGSolver::transfer_Plan_TO_BCG(BCG & mrBCG, Plan & plan){

	std:: cout << "\t \t \t transfer_Plan_TO_BCG" << std::endl;

	mrBCG.set_itsRun(plan.get_itsRun());

	mrBCG.set_mpPoolApertures(plan.get_mpPoolApertures());

	mrBCG.set_mpGamma(plan.get_mpGamma());

	mrBCG.set_mpGamma_dense(plan.get_mpGamma_dense());

	mrBCG.set_gamma(plan.get_gamma());
	mrBCG.set_St(plan.get_St());
	mrBCG.set_f_dense(plan.get_f_dense());
	mrBCG.set_grad_mpGamma_dense(plan.get_grad_mpGamma_dense());
	mrBCG.set_mpVuPNorm_dense(plan.get_mpVuPNorm_dense());
	mrBCG.set_mpVuPTum_dense(plan.get_mpVuPTum_dense());
	mrBCG.set_mpVlow_dense(plan.get_mpVlow_dense());
	mrBCG.set_mpZ_dense(plan.get_mpZ_dense());
	mrBCG.set_A_Con_Z_j_dense(plan.get_A_Con_Z_j_dense());
	mrBCG.set_A_Con_VupNorm_j_dense(plan.get_A_Con_VupNorm_j_dense());
	mrBCG.set_A_Con_VupTum_j_dense(plan.get_A_Con_VupTum_j_dense());
	mrBCG.set_A_Con_Vlow_j_dense(plan.get_A_Con_Vlow_j_dense());
	mrBCG.set_mpGamma_select_dense(plan.get_mpGamma_select_dense());
	mrBCG.set_delta_f_select_dense(plan.get_delta_f_select_dense());

	mrBCG.set_delta_f_select_dense_s(plan.get_delta_f_select_dense_s());
	mrBCG.set_delta_f_select_dense_o(plan.get_delta_f_select_dense_o());
	mrBCG.set_A_Con_VupNorm_j_select_dense(plan.get_A_Con_VupNorm_j_select_dense());
	mrBCG.set_A_Con_VupTum_j_select_dense(plan.get_A_Con_VupTum_j_select_dense());
	mrBCG.set_A_Con_Vlow_j_select_dense(plan.get_A_Con_Vlow_j_select_dense());

	mrBCG.set_f_VupNorm_j_dense(plan.get_f_VupNorm_j_dense());
	mrBCG.set_f_VupTum_j_dense(plan.get_f_VupTum_j_dense());
	mrBCG.set_f_Vlow_j_dense(plan.get_f_Vlow_j_dense());

	mrBCG.set_g_VupNorm_j_dense(plan.get_g_VupNorm_j_dense());
	mrBCG.set_g_VupTum_j_dense(plan.get_g_VupTum_j_dense());
	mrBCG.set_g_Vlow_j_dense(plan.get_g_Vlow_j_dense());

	mrBCG.set_f_VupNorm_j_s_dense(plan.get_f_VupNorm_j_s_dense());
	mrBCG.set_f_VupTum_j_s_dense(plan.get_f_VupTum_j_s_dense());
	mrBCG.set_f_Vlow_j_s_dense(plan.get_f_Vlow_j_s_dense());

	mrBCG.set_f_VupNorm_j_o_dense(plan.get_f_VupNorm_j_o_dense());
	mrBCG.set_f_VupTum_j_o_dense(plan.get_f_VupTum_j_o_dense());
	mrBCG.set_f_Vlow_j_o_dense(plan.get_f_Vlow_j_o_dense());

	mrBCG.set_A_Con_Z_j_Total(plan.get_A_Con_Z_j_Total());

	mrBCG.set_mpObj_s( plan.get_its_obj_s() );
	mrBCG.set_mpObj_o( plan.get_its_obj_o() );
	mrBCG.set_mpObj( plan.get_its_obj() );

	mrBCG.set_value_LB_s( plan.get_its_LB_s() );
	mrBCG.set_value_LB_o( plan.get_its_LB_o() );
	mrBCG.set_value_LB ( plan.get_its_LB() );

	mrBCG.set_FW_dualGapEst_phi ( plan.get_FW_dualGapEst_phi() );

	mrBCG.set_flag_update_LB ( plan.get_flag_update_LB() );
	mrBCG.set_flag_skipPricing ( plan.get_flag_skipPricing() );

}

// Sorts the active plans by f1, sets the extreme plans and, for each pair of consecutive plans
// (vector_I), returns the normalised normal vector of the segment between their points, i.e. the
// weight vector of the facet (also in actualWeight).
vector < ColVector_double > PCGSolver::computeFacetWeights(vector < Plan > & itsPlans, vector < TwoInt > & vector_I, vector < ColVector_double > & actualWeight){

	std::cout << "\t determineInterval_II_54" << std::endl;
	int I1, I2;
	int objidx;

	ColVector_double tempNormalVector(nbO);
	ColVector_double y_I1_I2;

	ColVector_double old_Weight_I1(nbO);
	ColVector_double old_Weight_I2(nbO);

	vector < ColVector_double > newNormalVector;
	vector < int > solutions_Plans; 				// active plans

	int planIdx;

	for ( int i = 0 ; i < itsPlans.size(); i++ )
	{
		if ( itsPlans[i].get_isActive() == 1 )
		{
			solutions_Plans.push_back(i);
		}
	}

	vector < double > sort_vector (solutions_Plans.size()) ;
	vector < int > sort_index (solutions_Plans.size());

	for (int i = 0; i < solutions_Plans.size(); i++)
	{
		planIdx = solutions_Plans[i];
		sort_vector[i] = itsPlans[planIdx].get_its_obj_o(0);
		sort_index[i] = i ;

 	}

	std::sort(sort_index.begin(), sort_index.end(),
		[&](int lhs, int rhs) {
		return sort_vector.at(lhs) < sort_vector.at(rhs); });

	ColVector_double y_I1(nbO);
	ColVector_double y_I2(nbO);

	bool	check_newW_in_OldWeights;

	vector_I.clear();

	extremePlan_0 = solutions_Plans[sort_index[0]];
	extremePlan_1 = solutions_Plans[sort_index[solutions_Plans.size() - 1]];

	std::cout << "\t extremePlan_0 = " << extremePlan_0 << std::endl;
	std::cout << "\t extremePlan_1 = " << extremePlan_1 << std::endl;

	for (int k1 = 0; k1 < solutions_Plans.size() - 1 ; k1 ++)
	{
		I1 = solutions_Plans[sort_index[k1]];
		I2 = solutions_Plans[sort_index[k1+1]];

		vector_I.push_back(TwoInt(I1, I2));

		for (int objidx2 = 0 ; objidx2 < nbO; objidx2++)
		{

			y_I1[objidx2] = itsPlans[I1].get_its_obj_o(objidx2);
			y_I2[objidx2] = itsPlans[I2].get_its_obj_o(objidx2);

			old_Weight_I1[objidx2] = itsPlans[I1].get_itemWeight_o(objidx2);
			old_Weight_I2[objidx2] = itsPlans[I2].get_itemWeight_o(objidx2);

		}

		y_I1_I2 = (y_I1 - y_I2);
		y_I1_I2[0] *= (-1);

		y_I1_I2 /= (y_I1 - y_I2).cwiseAbs().sum();

		tempNormalVector[0] = y_I1_I2[1];
		tempNormalVector[1] = y_I1_I2[0];

		actualWeight.push_back(tempNormalVector);

		check_newW_in_OldWeights = 1;

		newNormalVector.push_back(tempNormalVector);

		for (int i = 0; i < newNormalVector[k1].size(); i++)
		{
		}
	}

	return newNormalVector;
}
