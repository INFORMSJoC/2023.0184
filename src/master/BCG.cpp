#include "BCG.h"
#include "GlibcRand.h"

// Positive part max(0, v); applied element-wise to dose violations.
double PosExp(double elem)
{
	return elem < 0.0 ? 0.0 : elem;
}

// Allocates the containers of the restricted master problem (sparse vectors over all
// voxels, dense vectors over the sampled voxels, per structure (_s) and per objective (_o));
// with algorithm 3 it also creates the CPLEX model.
BCG::BCG(MyData & itsData):ModelBasic(itsData)
{
	/* initialize variables */

	itsRun = 0;

	if (algorithmId  == 3){
#ifdef PCG_WITH_CPLEX
		ModelMast = IloModel(env);
		cplex = IloCplex (ModelMast);
		cmp_exp_obj_s = IloExprArray (env);

		for (int idxObj = 0 ; idxObj < nbT; idxObj++)
			cmp_exp_obj_s.add(IloExpr(env));
#else
		std::cerr << "Algorithm 3 (CG with CPLEX) requires building with PCG_WITH_CPLEX." << std::endl;
		exit(1);
#endif

		voxelInvolved_vLowCon_CPLEX = SpDoubleVec(nbTotalVox);  		// resize to all voxels
		voxelInvolved_vLowCon_CPLEX.reserve(nbTumorVox);			// reserve the sparse vector to tumor voxels

		voxelInvolved_vUpNorCon_CPLEX = SpDoubleVec(nbTotalVox);		// resize to all voxels
		voxelInvolved_vUpNorCon_CPLEX.reserve(nbNormalVox);		// reserve the sparse vector to tumor voxels

		voxelInvolved_vUpTumCon_CPLEX = SpDoubleVec(nbTotalVox);		// resize to all voxels
		voxelInvolved_vUpTumCon_CPLEX.reserve(nbTumorVox);		// reserve the sparse vector to tumor voxels

		voxelInvolved_vZCon_CPLEX = SpIntVec(nbTotalVox);
		voxelInvolved_vZCon_CPLEX.reserve(nbNormalVox + nbTumorVox);

	}

	voxelInvolved_vLowCon = SpDoubleVec(nbTotalVox);  		// resize to all voxels
	voxelInvolved_vLowCon.reserve(nbTumorVox);			// reserve the sparse vector to tumor voxels

	voxelInvolved_vUpNorCon = SpDoubleVec(nbTotalVox);		// resize to all voxels
	voxelInvolved_vUpNorCon.reserve(nbNormalVox);		// reserve the sparse vector to tumor voxels

	voxelInvolved_vUpTumCon = SpDoubleVec(nbTotalVox);		// resize to all voxels
	voxelInvolved_vUpTumCon.reserve(nbTumorVox);		// reserve the sparse vector to tumor voxels

	voxelInvolved_vLowCon_Int = SpDoubleVec(nbTotalVox);  		// resize to all voxels
	voxelInvolved_vLowCon_Int.reserve(nbTumorVox);			// reserve the sparse vector to tumor voxels
	voxelInvolved_vLowCon_Int.setZero();

	voxelInvolved_vUpNorCon_Int = SpDoubleVec(nbTotalVox);		// resize to all voxels
	voxelInvolved_vUpNorCon_Int.reserve(nbNormalVox);		// reserve the sparse vector to tumor voxels
	voxelInvolved_vUpNorCon_Int.setZero();

	voxelInvolved_vUpTumCon_Int = SpDoubleVec(nbTotalVox);		// resize to all voxels
	voxelInvolved_vUpTumCon_Int.reserve(nbTumorVox);		// reserve the sparse vector to tumor voxels
	voxelInvolved_vUpTumCon_Int.setZero();

	b_Con_VupNorm_j = SpDoubleVec(nbTotalVox);
	b_Con_VupNorm_j.reserve(nbNormalVox);

	b_Con_VupTum_j = SpDoubleVec(nbTotalVox);
	b_Con_VupTum_j.reserve(nbTumorVox);

	b_Con_Vlow_j = SpDoubleVec(nbTotalVox);
	b_Con_Vlow_j.reserve(nbTumorVox);

	f_VupNorm_j = SpDoubleVec(nbTotalVox);
	f_VupNorm_j.reserve(nbNormalVox);

	f_VupTum_j = SpDoubleVec(nbTotalVox);
	f_VupTum_j.reserve(nbTumorVox);

	f_Vlow_j = SpDoubleVec(nbTotalVox);
	f_Vlow_j.reserve(nbTumorVox);

	g_VupNorm_j = SpDoubleVec(nbTotalVox);
	g_VupNorm_j.reserve(nbNormalVox);

	g_VupTum_j = SpDoubleVec(nbTotalVox);
	g_VupTum_j.reserve(nbTumorVox);

	g_Vlow_j = SpDoubleVec(nbTotalVox);
	g_Vlow_j.reserve(nbTumorVox);

	f_VupNorm_j_s.resize(nbT);
	f_VupTum_j_s.resize(nbT);
	f_Vlow_j_s.resize(nbT);

	g_VupNorm_j_s.resize(nbT);
	g_VupTum_j_s.resize(nbT);
	g_Vlow_j_s.resize(nbT);

	f_VupNorm_j_o.resize(nbO);
	f_VupTum_j_o.resize(nbO);
	f_Vlow_j_o.resize(nbO);

	g_VupNorm_j_o.resize(nbO);
	g_VupTum_j_o.resize(nbO);
	g_Vlow_j_o.resize(nbO);

	mpObj_s.resize(nbT);
	mpObj_o.resize(nbO);
	value_LB_s.resize(nbT);
	value_LB_s2.resize(nbT);
	value_LB_o.resize(nbO);
	grad_mpGamma_dense_s.resize(nbT);

	deltaF_at_s.resize(nbT);
	deltaF_st_s.resize(nbT);
	deltaF_wt_s.resize(nbT);
	deltaF_xt_s.resize(nbT);
	delta_f_select_dense_s.resize(nbT);

	deltaF_at_o.resize(nbO);
	deltaF_st_o.resize(nbO);
	deltaF_wt_o.resize(nbO);
	deltaF_xt_o.resize(nbO);
	delta_f_select_dense_o.resize(nbO);

	for (int tissIdx = 0 ; tissIdx < nbT; tissIdx++ )
	{
		f_VupNorm_j_s[tissIdx] = SpDoubleVec(nbTotalVox);
		f_VupNorm_j_s[tissIdx].reserve(myData.get_tissue(tissIdx).get_itsNbVoxels());

		f_VupTum_j_s[tissIdx] = SpDoubleVec(nbTotalVox);
		f_VupTum_j_s[tissIdx].reserve(myData.get_tissue(tissIdx).get_itsNbVoxels());

		f_Vlow_j_s[tissIdx] = SpDoubleVec(nbTotalVox);
		f_Vlow_j_s[tissIdx].reserve(myData.get_tissue(tissIdx).get_itsNbVoxels());

		g_VupNorm_j_s[tissIdx] = SpDoubleVec(nbTotalVox);
		g_VupNorm_j_s[tissIdx].reserve(myData.get_tissue(tissIdx).get_itsNbVoxels());

		g_VupTum_j_s[tissIdx] = SpDoubleVec(nbTotalVox);
		g_VupTum_j_s[tissIdx].reserve(myData.get_tissue(tissIdx).get_itsNbVoxels());

		g_Vlow_j_s[tissIdx] = SpDoubleVec(nbTotalVox);
		g_Vlow_j_s[tissIdx].reserve(myData.get_tissue(tissIdx).get_itsNbVoxels());
	}

	for (int objIdx = 0 ; objIdx < nbO; objIdx++ )
	{
		f_VupNorm_j_o[objIdx] = SpDoubleVec(nbTotalVox);
		f_VupNorm_j_o[objIdx].reserve(myData.get_itsObjects(objIdx).get_its_nb_voxels());

		f_VupTum_j_o[objIdx] = SpDoubleVec(nbTotalVox);
		f_VupTum_j_o[objIdx].reserve(myData.get_itsObjects(objIdx).get_its_nb_voxels());

		f_Vlow_j_o[objIdx] = SpDoubleVec(nbTotalVox);
		f_Vlow_j_o[objIdx].reserve(myData.get_itsObjects(objIdx).get_its_nb_voxels());

		g_VupNorm_j_o[objIdx] = SpDoubleVec(nbTotalVox);
		g_VupNorm_j_o[objIdx].reserve(myData.get_itsObjects(objIdx).get_its_nb_voxels());

		g_VupTum_j_o[objIdx] = SpDoubleVec(nbTotalVox);
		g_VupTum_j_o[objIdx].reserve(myData.get_itsObjects(objIdx).get_its_nb_voxels());

		g_Vlow_j_o[objIdx] = SpDoubleVec(nbTotalVox);
		g_Vlow_j_o[objIdx].reserve(myData.get_itsObjects(objIdx).get_its_nb_voxels());
	}

	mpGamma = SpDoubleVec(maxIter);



	voxelOriginRepresentative_Int_j = SpIntVec(nbTotalVox);
	voxelOriginRepresentative_Int_j.reserve(int (initialAggregTumorRate * nbTumorVox + initialAggregNormRate * nbNormalVox ) );

	voxelOriginRepresentative_Bool_j = SpBoolVec(nbTotalVox);
	voxelOriginRepresentative_Bool_j.reserve(int (initialAggregTumorRate * nbTumorVox + initialAggregNormRate * nbNormalVox ) );

	voxelRepresentative_Int_j = SpIntVec(nbTotalVox);
	voxelRepresentative_Int_j.reserve ( nbTumorVox + nbNormalVox  );


	DVH_obj_diff.resize( 2 , vector<double>( nbT , 0 ) );

	itsSetNameFlag = 0;
	itsprintModelFlag = 0;
	itsPrintResultsFalag = 0;



	FW_dualGap_acuracy_Q = 3;

	itsStructObj = itsData.get_itsStructObj();
	itsActStructObj = itsData.get_itsActStructObj();
	itsObjects = itsData.get_itsObjects();
	itsTissue = itsData.get_tissues();

	its_PS_surf_strategy = itsData.get_its_PS_surf_strategy();

	itsEpsilon_PS = itsData.get_itsEpsilon_PS();

	itsPhi_initial_PS = itsData.get_itsPhi_initial_PS();

	itsWeightsStruct_s.resize(itsActStructObj.size());
	itsWeightsStruct_o.resize(nbO);

}

BCG::~BCG(void)
{

#ifdef PCG_WITH_CPLEX
	if (algorithmId  == 3){
		for (int idx = 0 ; idx < cmp_exp_obj_s.getSize(); idx++)
			cmp_exp_obj_s[idx].end();
		cmp_exp_obj_s.end();
	}
#endif
}

// Sizes the dense RMP data for the sampled voxels: dose matrices A (one column per
// aperture, initially none), thresholds b, penalty weights f and gradient weights g = 2f,
// and violation vectors; then registers the sampled voxels (registerSampledVoxels).
// Used by CG-FW and CG-BCG.
void BCG::buildRMP()
{
	std::cout << "buildRMP" << std::endl;

	mpGamma_dense = ColVector_double();
	mpd_dense = ColVector_double();
	mpGamma_select_dense = ColVector_double();
	delta_f_select_dense = ColVector_double();

	mpGamma_dense.resize(0);
	mpd_dense.resize(0);
	mpGamma_select_dense.resize(0);
	delta_f_select_dense.resize(0);

	nbAggNNZ = voxelOriginRepresentative_Int_j.nonZeros();

	nbVupNNZ = 0 ;
	nbVupTNNZ = 0;
	nbVlowNNZ = 0 ;

	int voxelIdx;
	int idTumor;
	int idNormal;

	for (SpIntVec::InnerIterator it(voxelOriginRepresentative_Int_j); it; ++it)	{

		voxelIdx = it.index();

		idNormal = myData.get_voxelInTissue(voxelIdx).get_itsNormalTissue();
		idTumor = myData.get_voxelInTissue(voxelIdx).get_itsTumorTissue();

		if (idTumor >= 0 && myData.get_tissue(idTumor).get_itsWeight() > 0){

			nbVlowNNZ++;
			nbVupTNNZ++;

		} //end if (idTumor >= 0)

		if (idNormal >= 0 && myData.get_tissue(idNormal).get_itsWeight() > 0)	{

			nbVupNNZ++;
		}// end if (idNorm >0)
	}

	std::cout << "voxelOriginRepresentative_Int_j.nonZeros() = " << voxelOriginRepresentative_Int_j.nonZeros() << std::endl;
	std::cout << "voxelRepresentative_Int_j.nonZeros() = " <<voxelRepresentative_Int_j.nonZeros()<< std::endl;

	std::cout << "nbVupNNZ = " << nbVupNNZ << std::endl;
	std::cout << "nbVupTNNZ = " << nbVupTNNZ << std::endl;
	std::cout << "nbVlowNNZ = " << nbVlowNNZ << std::endl;

	voxelInvolved_vLowCon_dense = ColVector_double(nbVlowNNZ);
	voxelInvolved_vUpNorCon_dense = ColVector_double(nbVupNNZ);
	voxelInvolved_vUpTumCon_dense = ColVector_double(nbVupTNNZ);

	voxelInvolved_vTum_Z_dense = ColVector_double(nbVupTNNZ);
	voxelInvolved_vNor_Z_dense  = ColVector_double(nbVupNNZ);


	newAperture_A_Con_VupNorm_j_2_dense = ColVector_double(nbVupNNZ);
	newAperture_A_Con_VupTum_j_2_dense = ColVector_double(nbVupTNNZ);
	newAperture_A_Con_Vlow_j_2_dense = ColVector_double(nbVlowNNZ);
	newAperture_A_Con_Z_j_2_dense = ColVector_double(nbAggNNZ);

	newAperture_A_Con_Z_j_2_Total = SpDoubleVec(voxelRepresentative_Int_j.nonZeros());

	A_Con_VupNorm_j_dense = densMatrix_double(nbVupNNZ,0);
	A_Con_VupTum_j_dense = densMatrix_double(nbVupTNNZ,0);
	A_Con_Vlow_j_dense = densMatrix_double(nbVlowNNZ,0);
	A_Con_Z_j_dense = densMatrix_double(nbAggNNZ,0);

	A_Con_Z_j_Total = DoseMatrix(voxelRepresentative_Int_j.nonZeros(), 0);

	b_Con_VupNorm_j_dense = ColVector_double(nbVupNNZ);
	b_Con_VupTum_j_dense = ColVector_double(nbVupTNNZ);
	b_Con_Vlow_j_dense = ColVector_double(nbVlowNNZ);

	f_VupNorm_j_dense = ColVector_double(nbVupNNZ);
	f_VupTum_j_dense = ColVector_double(nbVupTNNZ);
	f_Vlow_j_dense = ColVector_double(nbVlowNNZ);

	g_VupNorm_j_dense = ColVector_double(nbVupNNZ);
	g_VupTum_j_dense = ColVector_double(nbVupTNNZ);
	g_Vlow_j_dense = ColVector_double(nbVlowNNZ);

	f_VupNorm_j_s_dense.resize(nbT);
	f_VupTum_j_s_dense.resize(nbT);
	f_Vlow_j_s_dense.resize(nbT);

	f_VupNorm_j_o_dense.resize(nbO);
	f_VupTum_j_o_dense.resize(nbO);
	f_Vlow_j_o_dense.resize(nbO);

	g_VupNorm_j_s_dense.resize(nbT);
	g_VupTum_j_s_dense.resize(nbT);
	g_Vlow_j_s_dense.resize(nbT);

	g_VupNorm_j_o_dense.resize(nbO);
	g_VupTum_j_o_dense.resize(nbO);
	g_Vlow_j_o_dense.resize(nbO);

	for (int tissIdx = 0 ; tissIdx < nbT; tissIdx++ )
	{
		f_VupNorm_j_s_dense[tissIdx] = ColVector_double(nbVupNNZ);
		f_VupTum_j_s_dense[tissIdx] = ColVector_double(nbVupTNNZ);
		f_Vlow_j_s_dense[tissIdx] = ColVector_double(nbVlowNNZ);

		g_VupNorm_j_s_dense[tissIdx] = ColVector_double(nbVupNNZ);
		g_VupTum_j_s_dense[tissIdx] = ColVector_double(nbVupTNNZ);
		g_Vlow_j_s_dense[tissIdx] = ColVector_double(nbVlowNNZ);
	}

	for (int objIdx = 0 ; objIdx < nbO; objIdx++ )
	{
		f_VupNorm_j_o_dense[objIdx] = ColVector_double(nbVupNNZ);
		f_VupTum_j_o_dense[objIdx] = ColVector_double(nbVupTNNZ);
		f_Vlow_j_o_dense[objIdx] = ColVector_double(nbVlowNNZ);

		g_VupNorm_j_o_dense[objIdx] = ColVector_double(nbVupNNZ);
		g_VupTum_j_o_dense[objIdx] = ColVector_double(nbVupTNNZ);
		g_Vlow_j_o_dense[objIdx] = ColVector_double(nbVlowNNZ);
	}

	mpVuPNorm_dense = ColVector_double(nbVupNNZ);
	mpVuPTum_dense = ColVector_double(nbVupTNNZ);
	mpVlow_dense = ColVector_double(nbVlowNNZ);

	/*
	because all tumor voxels should be considered,
	we have to be sure are considered in the model.
	*/
	registerSampledVoxels();
}

// Algorithm 3 counterpart of buildRMP: creates the CPLEX variables, the constraint
// sum(x) = doseRate_MAX and the objective, then sizes the same dense data.
#ifdef PCG_WITH_CPLEX
void BCG::buildRMP_CPLEX()
{
	if (algorithmId  == 3){

		// define variables
		defineVarVupNorm();
		defineVarVupTum();
		defineVarZ();
		defineVarVlow();
		defineVarGamma();

		//define constraints
		define_cmp_Con_vUpNorm_j();
		define_cmp_Con_vUpTum_j();
		define_cmp_Con_vLow_j();
		define_cmp_Con_vZ_j();
		define_cmp_Con_obj_s();

		define_Con_sumGamma();

		//define the objective function
		define_cplex_objective();

		// Add constraints to the model
		ModelMast.add(cmp_Con_sumGamma);
	}

	mpGamma_dense = ColVector_double();
	mpd_dense = ColVector_double();
	mpGamma_select_dense = ColVector_double();
	delta_f_select_dense = ColVector_double();

	mpGamma_dense.resize(0);
	mpd_dense.resize(0);
	mpGamma_select_dense.resize(0);
	delta_f_select_dense.resize(0);

	nbAggNNZ = voxelOriginRepresentative_Int_j.nonZeros();

	nbVupNNZ = 0 ;
	nbVupTNNZ = 0;
	nbVlowNNZ = 0 ;

	int voxelIdx;
	int idTumor;
	int idNormal;

	for (SpIntVec::InnerIterator it(voxelOriginRepresentative_Int_j); it; ++it)	{

		voxelIdx = it.index();

		idNormal = myData.get_voxelInTissue(voxelIdx).get_itsNormalTissue();
		idTumor = myData.get_voxelInTissue(voxelIdx).get_itsTumorTissue();

		if (idTumor >= 0 && myData.get_tissue(idTumor).get_itsWeight() > 0){

			nbVlowNNZ++;
			nbVupTNNZ++;

		} //end if (idTumor >= 0)
		if (idNormal >= 0 && myData.get_tissue(idNormal).get_itsWeight() > 0)	{

			nbVupNNZ++;
		}// end if (idNorm >0)
	}

	voxelInvolved_vLowCon_dense = ColVector_double(nbVlowNNZ);
	voxelInvolved_vUpNorCon_dense = ColVector_double(nbVupNNZ);
	voxelInvolved_vUpTumCon_dense = ColVector_double(nbVupTNNZ);

	voxelInvolved_vTum_Z_dense = ColVector_double(nbVupTNNZ);
	voxelInvolved_vNor_Z_dense  = ColVector_double(nbVupNNZ);


	newAperture_A_Con_VupNorm_j_2_dense = ColVector_double(nbVupNNZ);
	newAperture_A_Con_VupTum_j_2_dense = ColVector_double(nbVupTNNZ);
	newAperture_A_Con_Vlow_j_2_dense = ColVector_double(nbVlowNNZ);
	newAperture_A_Con_Z_j_2_dense = ColVector_double(nbAggNNZ);

	newAperture_A_Con_Z_j_2_Total = SpDoubleVec(voxelRepresentative_Int_j.nonZeros());

	A_Con_VupNorm_j_dense = densMatrix_double(nbVupNNZ,0);
	A_Con_VupTum_j_dense = densMatrix_double(nbVupTNNZ,0);
	A_Con_Vlow_j_dense = densMatrix_double(nbVlowNNZ,0);
	A_Con_Z_j_dense = densMatrix_double(nbAggNNZ,0);

	b_Con_VupNorm_j_dense = ColVector_double(nbVupNNZ);
	b_Con_VupTum_j_dense = ColVector_double(nbVupTNNZ);
	b_Con_Vlow_j_dense = ColVector_double(nbVlowNNZ);

	f_VupNorm_j_dense = ColVector_double(nbVupNNZ);
	f_VupTum_j_dense = ColVector_double(nbVupTNNZ);
	f_Vlow_j_dense = ColVector_double(nbVlowNNZ);

	g_VupNorm_j_dense = ColVector_double(nbVupNNZ);
	g_VupTum_j_dense = ColVector_double(nbVupTNNZ);
	g_Vlow_j_dense = ColVector_double(nbVlowNNZ);

	f_VupNorm_j_s_dense.resize(nbT);
	f_VupTum_j_s_dense.resize(nbT);
	f_Vlow_j_s_dense.resize(nbT);

	g_VupNorm_j_s_dense.resize(nbT);
	g_VupTum_j_s_dense.resize(nbT);
	g_Vlow_j_s_dense.resize(nbT);

	for (int tissIdx = 0 ; tissIdx < nbT; tissIdx++ )
	{
		f_VupNorm_j_s_dense[tissIdx] = ColVector_double(nbVupNNZ);
		f_VupTum_j_s_dense[tissIdx] = ColVector_double(nbVupTNNZ);
		f_Vlow_j_s_dense[tissIdx] = ColVector_double(nbVlowNNZ);

		g_VupNorm_j_s_dense[tissIdx] = ColVector_double(nbVupNNZ);
		g_VupTum_j_s_dense[tissIdx] = ColVector_double(nbVupTNNZ);
		g_Vlow_j_s_dense[tissIdx] = ColVector_double(nbVlowNNZ);
	}

	mpVuPNorm_dense = ColVector_double(nbVupNNZ);
	mpVuPTum_dense = ColVector_double(nbVupTNNZ);
	mpVlow_dense = ColVector_double(nbVlowNNZ);

	f_VupNorm_j_dense_CPLEX = ColVector_double(nbVupNNZ);
	f_VupTum_j_dense_CPLEX = ColVector_double(nbVupTNNZ);
	f_Vlow_j_dense_CPLEX = ColVector_double(nbVlowNNZ);

	/*
	because all tumor voxels should be considered,
	we have to be sure are considered in the model.
	*/

	if (algorithmId  == 3)
		registerSampledVoxels_CPLEX();
	else
		registerSampledVoxels();

}
#endif // PCG_WITH_CPLEX

// Empties the RMP before column generation for a new initial plan: removes all columns,
// intensities and the active set, and resets the lower bounds (value_LB = 1 for prostate,
// 0.1 for H&N; value_LB2 = -inf) and the pricing-skip counter.
void BCG::resetRMP(MyData & myData, int plan, bool & flag_closedAperture)
{

	std::cout << "\t resetRMP " <<  std::endl;

	mpGamma.setZero();

	mpGamma_dense.resize(0);
	mpGamma_select_dense.resize(0);
	mpd_dense.resize(0);
	delta_f_select_dense.resize(0);

	flag_skipPricing = 0;

	gamma.clear();

	int nbTotalNormalVoxels_plan = 0;
	int nbTotalTumorVoxels_plan = 0;

	vector <unsigned short int> tumorTissues = myData.get_tumorTissues();
	vector <unsigned short int> normalTissues = myData.get_normalTissues();

	for (int orgIdx = 0; orgIdx < tumorTissues.size(); orgIdx++)
	{
		int k = tumorTissues[orgIdx];

		if (myData.get_itsPlans(plan).get_ItemWeight(k) > 0 )
			nbTotalTumorVoxels_plan += myData.get_tissue(k).get_itsNbVoxels();

	}

	for (int orgIdx = 0; orgIdx < normalTissues.size(); orgIdx++)
	{
		int k = normalTissues[orgIdx];

		if (myData.get_itsPlans(plan).get_ItemWeight(k) > 0 )
			nbTotalNormalVoxels_plan += myData.get_tissue(k).get_itsNbVoxels();

	}

	A_Con_Z_j_dense.resize(Eigen::NoChange, 0);
	A_Con_Vlow_j_dense.resize(Eigen::NoChange, 0);
	A_Con_VupTum_j_dense.resize(Eigen::NoChange, 0);
	A_Con_VupNorm_j_dense.resize(Eigen::NoChange, 0);




	mpVuPNorm_dense.setZero();
	mpVuPTum_dense.setZero();
	mpVlow_dense.setZero();


	A_Con_Z_j_dense.resize(Eigen::NoChange, 0);

	DoseMatrix tempMatrix = A_Con_Z_j_Total;
	A_Con_Z_j_Total.resize(tempMatrix.rows(), 0);

	mpPoolApertures.clear();

	flag_closedAperture = 0;
	flag_update_LB = 0;

	value_LB2 = (- std::numeric_limits<double>::infinity());
	if (itscaseIdx == 5)
		value_LB = 1;
	else
		value_LB = 0.1;
	std::fill(value_LB_s2.begin(), value_LB_s2.end(), value_LB2);
	std::fill(value_LB_s.begin(), value_LB_s.end(), value_LB);
	std::fill(value_LB_o.begin(), value_LB_o.end(), value_LB);
}

// PCG: used after a stored plan has been loaded into the RMP (continueColumnGeneration); keeps the
// columns and resets only the pricing-skip counter and the lower bounds.
void BCG::resetBoundsForLoadedPlan(MyData & myData, int plan)
{

	std::cout << "\t \t \t resetBoundsForLoadedPlan" <<  std::endl;

	flag_skipPricing = 0;

	value_LB2 = (- std::numeric_limits<double>::infinity());
	if (itscaseIdx == 5)
		value_LB = 1;
	else
		value_LB = 0.1;
	std::fill(value_LB_s2.begin(), value_LB_s2.end(), value_LB2);
	std::fill(value_LB_s.begin(), value_LB_s.end(), value_LB);
	std::fill(value_LB_o.begin(), value_LB_o.end(), value_LB);

}

// Algorithm 3 counterpart of resetRMP (keeps A_Con_Z_j_Total; value_LB_o is not reset).
void BCG::resetRMP_CPLEX(MyData & myData, int plan, bool & flag_closedAperture)
{

	std::cout << "resetRMP_CPLEX " <<  std::endl;

	mpGamma.setZero();

	mpGamma_dense.resize(0);
	mpGamma_select_dense.resize(0);
	mpd_dense.resize(0);
	delta_f_select_dense.resize(0);

	flag_skipPricing = 0;

	gamma.clear();

	int nbTotalNormalVoxels_plan = 0;
	int nbTotalTumorVoxels_plan = 0;

	vector <unsigned short int> tumorTissues = myData.get_tumorTissues();
	vector <unsigned short int> normalTissues = myData.get_normalTissues();

	for (int orgIdx = 0; orgIdx < tumorTissues.size(); orgIdx++)
	{
		int k = tumorTissues[orgIdx];

		if (myData.get_itsPlans(plan).get_ItemWeight(k) > 0 )
			nbTotalTumorVoxels_plan += myData.get_tissue(k).get_itsNbVoxels();

	}

	for (int orgIdx = 0; orgIdx < normalTissues.size(); orgIdx++)
	{
		int k = normalTissues[orgIdx];

		if (myData.get_itsPlans(plan).get_ItemWeight(k) > 0 )
			nbTotalNormalVoxels_plan += myData.get_tissue(k).get_itsNbVoxels();

	}

	A_Con_Z_j_dense.resize(Eigen::NoChange, 0);
	A_Con_Vlow_j_dense.resize(Eigen::NoChange, 0);
	A_Con_VupTum_j_dense.resize(Eigen::NoChange, 0);
	A_Con_VupNorm_j_dense.resize(Eigen::NoChange, 0);




	mpVuPNorm_dense.setZero();
	mpVuPTum_dense.setZero();
	mpVlow_dense.setZero();


	A_Con_Z_j_dense.resize(Eigen::NoChange, 0);

	mpPoolApertures.clear();

	flag_closedAperture = 0;

	flag_update_LB = 0;

	value_LB2 = (- std::numeric_limits<double>::infinity());
	if (itscaseIdx == 5)
		value_LB = 1;
	else
		value_LB = 0.1;
	std::fill(value_LB_s.begin(), value_LB_s.end(), value_LB);
	std::fill(value_LB_s2.begin(), value_LB_s2.end(), value_LB2);

}

// Sets the RMP objective for plan planID. For each sampled voxel and term (target underdose,
// target overdose, healthy overdose): f = plan weight of the structure x penalty of the term /
// #voxels of the structure x #voxels the sample voxel represents, g = 2f. Fills the scalarised
// vectors (f, g), the per-structure (_s) and per-objective (_o) vectors without plan weights,
// sparse and dense.
void BCG::setPlanObjective(int planID)
{
	std::cout << "\t setPlanObjective"<< std::endl;

	int 	voxelIdx;
	int 	tissIdx;
	int 	objIdx;

	Tissue 	currTissue;
	double 	tissLowThr, tissUpThr;
	double 	tissWeigAuto;
	double 	tissWeigAuto2;

	int 	nbGroupVoxels;
	int 	idTumor, idNormal;
	int 	aggVox;
	int 	denseIdx;
	int 	nbVoxels;
	double 	bValue;
	int 	i,j;
	int 	nbTissVoxel;

	f_VupNorm_j.setZero();
	f_VupTum_j.setZero();
	f_Vlow_j.setZero();

	f_VupNorm_j_dense.setZero();
	f_VupTum_j_dense.setZero();
	f_Vlow_j_dense.setZero();

	g_VupNorm_j.setZero();
	g_VupTum_j.setZero();
	g_Vlow_j.setZero();

	g_VupNorm_j_dense.setZero();
	g_VupTum_j_dense.setZero();
	g_Vlow_j_dense.setZero();

	for (int tissIdx = 0; tissIdx < nbT; tissIdx++)
	{
		f_VupNorm_j_s[tissIdx].setZero();
		f_VupTum_j_s[tissIdx].setZero();
		f_Vlow_j_s[tissIdx].setZero();

		g_VupNorm_j_s[tissIdx].setZero();
		g_VupTum_j_s[tissIdx].setZero();
		g_Vlow_j_s[tissIdx].setZero();

		f_VupNorm_j_s_dense[tissIdx].setZero();
		f_VupTum_j_s_dense[tissIdx].setZero();
		f_Vlow_j_s_dense[tissIdx].setZero();

		g_VupNorm_j_s_dense[tissIdx].setZero();
		g_VupTum_j_s_dense[tissIdx].setZero();
		g_Vlow_j_s_dense[tissIdx].setZero();
	}

	for (int objIdx2 = 0; objIdx2 < nbO; objIdx2++)
	{
		f_VupNorm_j_o[objIdx2].setZero();
		f_VupTum_j_o[objIdx2].setZero();
		f_Vlow_j_o[objIdx2].setZero();

		g_VupNorm_j_o[objIdx2].setZero();
		g_VupTum_j_o[objIdx2].setZero();
		g_Vlow_j_o[objIdx2].setZero();

		f_VupNorm_j_o_dense[objIdx2].setZero();
		f_VupTum_j_o_dense[objIdx2].setZero();
		f_Vlow_j_o_dense[objIdx2].setZero();

		g_VupNorm_j_o_dense[objIdx2].setZero();
		g_VupTum_j_o_dense[objIdx2].setZero();
		g_Vlow_j_o_dense[objIdx2].setZero();
	}

	for (SpIntVec::InnerIterator it( voxelInvolved_vLowCon_Int); it; ++it)	{

		voxelIdx = it.index();
		denseIdx = it.value() - 1;

		aggVox = voxelOriginRepresentative_Int_j.coeffRef(voxelIdx) - 1;
		nbGroupVoxels = voxelAgg[aggVox].get_nbitsVoxels();

		idTumor = myData.get_voxelInTissue(voxelIdx).get_itsTumorTissue();
		currTissue = myData.get_tissue(idTumor);
		tissIdx = currTissue.get_itsIndex();
		objIdx = currTissue.get_itsObject() - 1;

		if (itscaseIdx == 6 )
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsTumorUnderWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() * currTissue.get_itsNbVoxels()));

		tissWeigAuto2 = myData.get_itsPlans(planID).get_itsTumorUnderWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() * currTissue.get_itsNbVoxels()));
		}
		else
		{
		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsTumorUnderWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		tissWeigAuto2 = myData.get_itsPlans(planID).get_itsTumorUnderWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));
		}

		f_Vlow_j.coeffRef( voxelIdx ) = nbGroupVoxels * tissWeigAuto;
		f_Vlow_j_dense.coeffRef(denseIdx) = nbGroupVoxels * tissWeigAuto;

		g_Vlow_j.coeffRef( voxelIdx ) = 2 * nbGroupVoxels * tissWeigAuto;
		g_Vlow_j_dense.coeffRef( denseIdx ) = 2 * nbGroupVoxels * tissWeigAuto;

		f_Vlow_j_s[tissIdx].coeffRef( voxelIdx ) = nbGroupVoxels * tissWeigAuto2;
		f_Vlow_j_s_dense[tissIdx].coeffRef( denseIdx ) = nbGroupVoxels * tissWeigAuto2;

		g_Vlow_j_s[tissIdx].coeffRef( voxelIdx ) = 2 * nbGroupVoxels * tissWeigAuto2;
		g_Vlow_j_s_dense[tissIdx].coeffRef( denseIdx ) = 2* nbGroupVoxels * tissWeigAuto2;

		if (objIdx >= 0)
		{
			f_Vlow_j_o[objIdx].coeffRef( voxelIdx ) = nbGroupVoxels * tissWeigAuto2;
			f_Vlow_j_o_dense[objIdx].coeffRef( denseIdx ) = nbGroupVoxels * tissWeigAuto2;

			g_Vlow_j_o[objIdx].coeffRef( voxelIdx ) = 2 * nbGroupVoxels * tissWeigAuto2;
			g_Vlow_j_o_dense[objIdx].coeffRef( denseIdx ) = 2* nbGroupVoxels * tissWeigAuto2;
		}

	}

	for (SpIntVec::InnerIterator it(voxelInvolved_vUpTumCon_Int); it; ++it)	{

		voxelIdx = it.index();
		denseIdx = it.value() - 1;

		aggVox = voxelOriginRepresentative_Int_j.coeffRef(voxelIdx) - 1;
		nbGroupVoxels = voxelAgg[aggVox].get_nbitsVoxels();

		idTumor = myData.get_voxelInTissue(voxelIdx).get_itsTumorTissue();
		currTissue = myData.get_tissue(idTumor);

		tissIdx = currTissue.get_itsIndex();
		objIdx = currTissue.get_itsObject() - 1;

		if (itscaseIdx == 6 )
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsTumorOverWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));

		tissWeigAuto2 = myData.get_itsPlans(planID).get_itsTumorOverWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));

		}
		else
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsTumorOverWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		tissWeigAuto2 = myData.get_itsPlans(planID).get_itsTumorOverWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		}

		f_VupTum_j.coeffRef( voxelIdx ) = nbGroupVoxels * tissWeigAuto;
		f_VupTum_j_dense.coeffRef( denseIdx ) = nbGroupVoxels * tissWeigAuto;

		g_VupTum_j.coeffRef( voxelIdx ) = 2 * nbGroupVoxels * tissWeigAuto;
		g_VupTum_j_dense.coeffRef(denseIdx) = 2 * nbGroupVoxels * tissWeigAuto;

		f_VupTum_j_s[tissIdx].coeffRef(voxelIdx) = nbGroupVoxels * tissWeigAuto2;
		f_VupTum_j_s_dense[tissIdx].coeffRef(denseIdx) = nbGroupVoxels * tissWeigAuto2;

		g_VupTum_j_s[tissIdx].coeffRef(voxelIdx) = 2 * nbGroupVoxels * tissWeigAuto2;
		g_VupTum_j_s_dense[tissIdx].coeffRef(denseIdx) = 2 * nbGroupVoxels * tissWeigAuto2;

		if (objIdx >=0 )
		{
			f_VupTum_j_o[objIdx].coeffRef(voxelIdx) = nbGroupVoxels * tissWeigAuto2;
			f_VupTum_j_o_dense[objIdx].coeffRef(denseIdx) = nbGroupVoxels * tissWeigAuto2;

			g_VupTum_j_o[objIdx].coeffRef(voxelIdx) = 2 * nbGroupVoxels * tissWeigAuto2;
			g_VupTum_j_o_dense[objIdx].coeffRef(denseIdx) = 2 * nbGroupVoxels * tissWeigAuto2;
		}
	}

	for (SpIntVec::InnerIterator it(voxelInvolved_vUpNorCon_Int); it; ++it)	{

		voxelIdx = it.index();
		denseIdx = it.value() - 1;

		aggVox = voxelOriginRepresentative_Int_j.coeffRef(voxelIdx) - 1;
		nbGroupVoxels = voxelAgg[aggVox].get_nbitsVoxels();

		idNormal = myData.get_voxelInTissue(voxelIdx).get_itsNormalTissue();
		currTissue = myData.get_tissue(idNormal);

		tissIdx = currTissue.get_itsIndex();
		objIdx = currTissue.get_itsObject() - 1;

		if (itscaseIdx == 6 )
		{

			tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
							myData.get_itsPlans(planID).get_itsNorOverWeight() *
							( 1/ ((double)currTissue.get_itsPercentage() * currTissue.get_itsNbVoxels()));

			tissWeigAuto2 =	myData.get_itsPlans(planID).get_itsNorOverWeight() *
							( 1/ ((double)currTissue.get_itsPercentage() * currTissue.get_itsNbVoxels()));
		}
		else
		{
			tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
							myData.get_itsPlans(planID).get_itsNorOverWeight() *
							( 1/ ((double)currTissue.get_itsNbVoxels()));

			tissWeigAuto2 =	myData.get_itsPlans(planID).get_itsNorOverWeight() *
							( 1/ ((double)currTissue.get_itsNbVoxels()));
		}

		f_VupNorm_j.coeffRef( voxelIdx ) = nbGroupVoxels * tissWeigAuto;
		f_VupNorm_j_dense.coeffRef( denseIdx ) = nbGroupVoxels * tissWeigAuto;

		g_VupNorm_j.coeffRef( voxelIdx ) = 2 * nbGroupVoxels * tissWeigAuto;
		g_VupNorm_j_dense.coeffRef( denseIdx ) = 2 * nbGroupVoxels * tissWeigAuto;

		f_VupNorm_j_s[tissIdx].coeffRef(voxelIdx) = nbGroupVoxels * tissWeigAuto2;
		f_VupNorm_j_s_dense[tissIdx].coeffRef(denseIdx) = nbGroupVoxels * tissWeigAuto2;

		g_VupNorm_j_s[tissIdx].coeffRef(voxelIdx) = 2 * nbGroupVoxels * tissWeigAuto2;
		g_VupNorm_j_s_dense[tissIdx].coeffRef(denseIdx) = 2* nbGroupVoxels * tissWeigAuto2;

		if (objIdx >=0 )
		{
			f_VupNorm_j_o[objIdx].coeffRef(voxelIdx) = nbGroupVoxels * tissWeigAuto2;
			f_VupNorm_j_o_dense[objIdx].coeffRef(denseIdx) = nbGroupVoxels * tissWeigAuto2;

			g_VupNorm_j_o[objIdx].coeffRef(voxelIdx) = 2 * nbGroupVoxels * tissWeigAuto2;
			g_VupNorm_j_o_dense[objIdx].coeffRef(denseIdx) = 2* nbGroupVoxels * tissWeigAuto2;
		}
	}

	voxelInvolved_vLowCon_Int.prune(0);
	voxelInvolved_vUpNorCon_Int.prune(0);
	voxelInvolved_vUpTumCon_Int.prune(0);

}

// As setPlanObjective, but updates only the dense vectors; used in the PCG loop when a plan
// is loaded into the RMP.
void BCG::setPlanObjective_denseOnly(int planID)
{
	std::cout << "\t\t\t setPlanObjective_denseOnly" << std::endl;

	int 	voxelIdx;
	int 	tissIdx;
	int 	objIdx2;

	Tissue 	currTissue;
	double 	tissLowThr, tissUpThr;
	double 	tissWeigAuto;
	double 	tissWeigAuto2;

	int 	nbGroupVoxels;
	int 	idTumor, idNormal;
	int 	aggVox;
	int 	denseIdx;
	int 	nbVoxels;
	double 	bValue;
	int 	i,j;

	f_VupNorm_j_dense.setZero();
	f_VupTum_j_dense.setZero();
	f_Vlow_j_dense.setZero();

	g_VupNorm_j_dense.setZero();
	g_VupTum_j_dense.setZero();
	g_Vlow_j_dense.setZero();

	for (int tissIdx = 0; tissIdx < nbT; tissIdx++)
	{

		f_VupNorm_j_s_dense[tissIdx].setZero();
		f_VupTum_j_s_dense[tissIdx].setZero();
		f_Vlow_j_s_dense[tissIdx].setZero();

		g_VupNorm_j_s_dense[tissIdx].setZero();
		g_VupTum_j_s_dense[tissIdx].setZero();
		g_Vlow_j_s_dense[tissIdx].setZero();
	}

	for (int objIdx = 0; objIdx < nbO; objIdx++)
	{

		f_VupNorm_j_o_dense[objIdx].setZero();
		f_VupTum_j_o_dense[objIdx].setZero();
		f_Vlow_j_o_dense[objIdx].setZero();

		g_VupNorm_j_o_dense[objIdx].setZero();
		g_VupTum_j_o_dense[objIdx].setZero();
		g_Vlow_j_o_dense[objIdx].setZero();
	}

	for (SpIntVec::InnerIterator it( voxelInvolved_vLowCon_Int); it; ++it)	{

		voxelIdx = it.index();
		denseIdx = it.value() - 1;

		aggVox = voxelOriginRepresentative_Int_j.coeffRef(voxelIdx) - 1;
		nbGroupVoxels = voxelAgg[aggVox].get_nbitsVoxels();

		idTumor = myData.get_voxelInTissue(voxelIdx).get_itsTumorTissue();
		currTissue = myData.get_tissue(idTumor);
		tissIdx = currTissue.get_itsIndex();
		objIdx2 = currTissue.get_itsObject() - 1;

		if (itscaseIdx == 6 )
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsTumorUnderWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() * currTissue.get_itsNbVoxels()));

		tissWeigAuto2 = myData.get_itsPlans(planID).get_itsTumorUnderWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() * currTissue.get_itsNbVoxels()));

		}
		else
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsTumorUnderWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		tissWeigAuto2 = myData.get_itsPlans(planID).get_itsTumorUnderWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));
		}

		f_Vlow_j_dense.coeffRef(denseIdx) = nbGroupVoxels * tissWeigAuto;

		g_Vlow_j_dense.coeffRef( denseIdx ) = 2 * nbGroupVoxels * tissWeigAuto;

		f_Vlow_j_s_dense[tissIdx].coeffRef( denseIdx ) = nbGroupVoxels * tissWeigAuto2;

		g_Vlow_j_s_dense[tissIdx].coeffRef( denseIdx ) = 2* nbGroupVoxels * tissWeigAuto2;

		if (objIdx2 >=0)
		{
		f_Vlow_j_o_dense[objIdx2].coeffRef( denseIdx ) = nbGroupVoxels * tissWeigAuto2;

		g_Vlow_j_o_dense[objIdx2].coeffRef( denseIdx ) = 2* nbGroupVoxels * tissWeigAuto2;
		}

	}

	for (SpIntVec::InnerIterator it(voxelInvolved_vUpTumCon_Int); it; ++it)	{

		voxelIdx = it.index();
		denseIdx = it.value() - 1;

		aggVox = voxelOriginRepresentative_Int_j.coeffRef(voxelIdx) - 1;
		nbGroupVoxels = voxelAgg[aggVox].get_nbitsVoxels();

		idTumor = myData.get_voxelInTissue(voxelIdx).get_itsTumorTissue();
		currTissue = myData.get_tissue(idTumor);

		tissIdx = currTissue.get_itsIndex();
		objIdx2 = currTissue.get_itsObject() - 1;

		if (itscaseIdx == 6 )
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsTumorOverWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));

		tissWeigAuto2 = myData.get_itsPlans(planID).get_itsTumorOverWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));

		}
		else
		{
		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsTumorOverWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		tissWeigAuto2 = myData.get_itsPlans(planID).get_itsTumorOverWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));
		}

		f_VupTum_j_dense.coeffRef( denseIdx ) = nbGroupVoxels * tissWeigAuto;

		g_VupTum_j_dense.coeffRef(denseIdx) = 2 * nbGroupVoxels * tissWeigAuto;

		f_VupTum_j_s_dense[tissIdx].coeffRef(denseIdx) = nbGroupVoxels * tissWeigAuto2;

		g_VupTum_j_s_dense[tissIdx].coeffRef(denseIdx) = 2 * nbGroupVoxels * tissWeigAuto2;

		if (objIdx2 >=0)
		{
		f_VupTum_j_o_dense[objIdx2].coeffRef(denseIdx) = nbGroupVoxels * tissWeigAuto2;

		g_VupTum_j_o_dense[objIdx2].coeffRef(denseIdx) = 2 * nbGroupVoxels * tissWeigAuto2;
		}
	}

	for (SpIntVec::InnerIterator it(voxelInvolved_vUpNorCon_Int); it; ++it)	{

		voxelIdx = it.index();
		denseIdx = it.value() - 1;

		aggVox = voxelOriginRepresentative_Int_j.coeffRef(voxelIdx) - 1;
		nbGroupVoxels = voxelAgg[aggVox].get_nbitsVoxels();

		idNormal = myData.get_voxelInTissue(voxelIdx).get_itsNormalTissue();
		currTissue = myData.get_tissue(idNormal);

		tissIdx = currTissue.get_itsIndex();
		objIdx2 = currTissue.get_itsObject() - 1;

		if (itscaseIdx == 6 )
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsNorOverWeight () *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));

		tissWeigAuto2 =	myData.get_itsPlans(planID).get_itsNorOverWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));

		}
		else
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsNorOverWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		tissWeigAuto2 =	myData.get_itsPlans(planID).get_itsNorOverWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		}

		f_VupNorm_j_dense.coeffRef( denseIdx ) = nbGroupVoxels * tissWeigAuto;

		g_VupNorm_j_dense.coeffRef( denseIdx ) = 2 * nbGroupVoxels * tissWeigAuto;

		f_VupNorm_j_s_dense[tissIdx].coeffRef(denseIdx) = nbGroupVoxels * tissWeigAuto2;

		g_VupNorm_j_s_dense[tissIdx].coeffRef(denseIdx) = 2* nbGroupVoxels * tissWeigAuto2;

		if (objIdx2 >=0)
		{

		f_VupNorm_j_o_dense[objIdx2].coeffRef(denseIdx) = nbGroupVoxels * tissWeigAuto2;

		g_VupNorm_j_o_dense[objIdx2].coeffRef(denseIdx) = 2* nbGroupVoxels * tissWeigAuto2;
		}
	}

	voxelInvolved_vLowCon_Int.prune(0);
	voxelInvolved_vUpNorCon_Int.prune(0);
	voxelInvolved_vUpTumCon_Int.prune(0);

}

// Algorithm 3: builds the quadratic CPLEX objective for plan planID and fills the dense f / g
// vectors as setPlanObjective.
#ifdef PCG_WITH_CPLEX
void BCG::setPlanObjective_CPLEX(int planID)
{
	std::cout << "\n setPlanObjective_CPLEX \n " ;

	int 	voxelIdx;
	int 	tissIdx;

	IloExpr objExp10(env);
	IloExprArray objExp11(env);
	cmp_exp_obj_s.endElements();

	for (int idxObj = 0 ; idxObj < nbT; idxObj++)
		cmp_exp_obj_s.add(IloExpr(env));

	Tissue 	currTissue;
	double 	tissLowThr, tissUpThr;
	double 	tissWeigAuto;
	double 	tissWeigAuto2;

	int 	nbGroupVoxels;
	int 	idTumor, idNormal;
	int 	aggVox;
	int 	denseIdx;
	int 	nbVoxels;
	int 	consIdx;

	double 	bValue;
	int 	i,j;

	for (SpDoubleVec::InnerIterator it(voxelInvolved_vLowCon_CPLEX); it; ++it)	{

		consIdx = int(it.value()) - 1;
		if (consIdx < 0)
			continue;

		voxelIdx = it.index();

		aggVox = voxelOriginRepresentative_Int_j.coeffRef(voxelIdx) - 1;
		nbGroupVoxels = voxelAgg[aggVox].get_nbitsVoxels();

		idTumor = myData.get_voxelInTissue(voxelIdx).get_itsTumorTissue();
		currTissue = myData.get_tissue(idTumor);
		tissIdx = currTissue.get_itsIndex();

		if (itscaseIdx == 6 )
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsTumorUnderWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));

		tissWeigAuto2 = myData.get_itsPlans(planID).get_itsTumorUnderWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));
		}
		else
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsTumorUnderWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		tissWeigAuto2 = myData.get_itsPlans(planID).get_itsTumorUnderWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		}

		f_Vlow_j_dense_CPLEX[consIdx] = nbGroupVoxels * tissWeigAuto;

		objExp10 += (nbGroupVoxels * tissWeigAuto * cmpVlow[consIdx] * cmpVlow[consIdx]);

		cmp_exp_obj_s[tissIdx] += (nbGroupVoxels * tissWeigAuto2 * cmpVlow[consIdx] *  cmpVlow[consIdx]);

	}

	for (SpDoubleVec::InnerIterator it(voxelInvolved_vUpTumCon_CPLEX); it; ++it)	{

		consIdx = int( it.value() ) - 1;
		if (consIdx < 0)
			continue;

		voxelIdx = it.index();

		aggVox = voxelOriginRepresentative_Int_j.coeffRef(voxelIdx) - 1;
		nbGroupVoxels = voxelAgg[aggVox].get_nbitsVoxels();

		idTumor = myData.get_voxelInTissue(voxelIdx).get_itsTumorTissue();
		currTissue = myData.get_tissue(idTumor);

		tissIdx = currTissue.get_itsIndex();

		if (itscaseIdx == 6 )
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsTumorOverWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));

		tissWeigAuto2 = myData.get_itsPlans(planID).get_itsTumorOverWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));

		}
		else
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsTumorOverWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		tissWeigAuto2 = myData.get_itsPlans(planID).get_itsTumorOverWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		}

		f_VupTum_j_dense_CPLEX[consIdx] = nbGroupVoxels * tissWeigAuto;

		objExp10 += (nbGroupVoxels * tissWeigAuto * cmpVuPTum[consIdx] * cmpVuPTum[consIdx]);
		cmp_exp_obj_s[tissIdx] += (nbGroupVoxels * tissWeigAuto2 * cmpVuPTum[consIdx] * cmpVuPTum[consIdx]);
	}

	for (SpDoubleVec::InnerIterator it(voxelInvolved_vUpNorCon_CPLEX); it; ++it)	{

		consIdx = int (it.value()) - 1;

		if (consIdx < 0)
			continue;

		voxelIdx = it.index();

		aggVox = voxelOriginRepresentative_Int_j.coeffRef(voxelIdx) - 1;
		nbGroupVoxels = voxelAgg[aggVox].get_nbitsVoxels();

		idNormal = myData.get_voxelInTissue(voxelIdx).get_itsNormalTissue();
		currTissue = myData.get_tissue(idNormal);

		tissIdx = currTissue.get_itsIndex();

		if (itscaseIdx == 6 )
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsNorOverWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));

		tissWeigAuto2 =	myData.get_itsPlans(planID).get_itsNorOverWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));

		}
		else
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsNorOverWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		tissWeigAuto2 =	myData.get_itsPlans(planID).get_itsNorOverWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		}

		f_VupNorm_j_dense_CPLEX[consIdx] = nbGroupVoxels * tissWeigAuto;

		objExp10 += (nbGroupVoxels * tissWeigAuto * cmpVuPNorm[consIdx] * cmpVuPNorm[consIdx]);
		cmp_exp_obj_s[tissIdx] += (nbGroupVoxels * tissWeigAuto2 * cmpVuPNorm[consIdx] * cmpVuPNorm[consIdx]);
	}

	cmpObj.setExpr(objExp10);
	objExp10.end();

	f_VupNorm_j.setZero();
	f_VupTum_j.setZero();
	f_Vlow_j.setZero();

	f_VupNorm_j_dense.setZero();
	f_VupTum_j_dense.setZero();
	f_Vlow_j_dense.setZero();

	g_VupNorm_j.setZero();
	g_VupTum_j.setZero();
	g_Vlow_j.setZero();

	g_VupNorm_j_dense.setZero();
	g_VupTum_j_dense.setZero();
	g_Vlow_j_dense.setZero();

	for (int tissIdx = 0; tissIdx < nbT; tissIdx++)
	{
		f_VupNorm_j_s[tissIdx].setZero();
		f_VupTum_j_s[tissIdx].setZero();
		f_Vlow_j_s[tissIdx].setZero();

		f_VupNorm_j_s_dense[tissIdx].setZero();
		f_VupTum_j_s_dense[tissIdx].setZero();
		f_Vlow_j_s_dense[tissIdx].setZero();

		g_VupNorm_j_s[tissIdx].setZero();
		g_VupTum_j_s[tissIdx].setZero();
		g_Vlow_j_s[tissIdx].setZero();

		g_VupNorm_j_s_dense[tissIdx].setZero();
		g_VupTum_j_s_dense[tissIdx].setZero();
		g_Vlow_j_s_dense[tissIdx].setZero();
	}

	for (SpIntVec::InnerIterator it( voxelInvolved_vLowCon_Int); it; ++it)	{

		voxelIdx = it.index();
		denseIdx = it.value() - 1;

		aggVox = voxelOriginRepresentative_Int_j.coeffRef(voxelIdx) - 1;
		nbGroupVoxels = voxelAgg[aggVox].get_nbitsVoxels();

		idTumor = myData.get_voxelInTissue(voxelIdx).get_itsTumorTissue();
		currTissue = myData.get_tissue(idTumor);
		tissIdx = currTissue.get_itsIndex();

		if (itscaseIdx == 6 )
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsTumorUnderWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));

		tissWeigAuto2 = myData.get_itsPlans(planID).get_itsTumorUnderWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));

		}
		else
		{
		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsTumorUnderWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		tissWeigAuto2 = myData.get_itsPlans(planID).get_itsTumorUnderWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		}

		f_Vlow_j.coeffRef( voxelIdx ) = nbGroupVoxels * tissWeigAuto;
		f_Vlow_j_dense.coeffRef(denseIdx) = nbGroupVoxels * tissWeigAuto;

		g_Vlow_j.coeffRef( voxelIdx ) = 2 * nbGroupVoxels * tissWeigAuto;
		g_Vlow_j_dense.coeffRef( denseIdx ) = 2 * nbGroupVoxels * tissWeigAuto;

		f_Vlow_j_s[tissIdx].coeffRef( voxelIdx ) = nbGroupVoxels * tissWeigAuto2;
		f_Vlow_j_s_dense[tissIdx].coeffRef( denseIdx ) = nbGroupVoxels * tissWeigAuto2;

		g_Vlow_j_s[tissIdx].coeffRef( voxelIdx ) = 2 * nbGroupVoxels * tissWeigAuto2;
		g_Vlow_j_s_dense[tissIdx].coeffRef( denseIdx ) = 2 * nbGroupVoxels * tissWeigAuto2;

	}

	for (SpIntVec::InnerIterator it(voxelInvolved_vUpTumCon_Int); it; ++it)	{

		voxelIdx = it.index();
		denseIdx = it.value() - 1;

		aggVox = voxelOriginRepresentative_Int_j.coeffRef(voxelIdx) - 1;
		nbGroupVoxels = voxelAgg[aggVox].get_nbitsVoxels();

		idTumor = myData.get_voxelInTissue(voxelIdx).get_itsTumorTissue();
		currTissue = myData.get_tissue(idTumor);

		tissIdx = currTissue.get_itsIndex();

		if (itscaseIdx == 6 )
		{
		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsTumorOverWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));

		tissWeigAuto2 = myData.get_itsPlans(planID).get_itsTumorOverWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));

		}
		else
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsTumorOverWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		tissWeigAuto2 = myData.get_itsPlans(planID).get_itsTumorOverWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		}

		f_VupTum_j.coeffRef( voxelIdx ) = nbGroupVoxels * tissWeigAuto;
		f_VupTum_j_dense.coeffRef( denseIdx ) = nbGroupVoxels * tissWeigAuto;

		g_VupTum_j.coeffRef( voxelIdx ) = 2 * nbGroupVoxels * tissWeigAuto;
		g_VupTum_j_dense.coeffRef(denseIdx) = 2 * nbGroupVoxels * tissWeigAuto;

		f_VupTum_j_s[tissIdx].coeffRef(voxelIdx) = nbGroupVoxels * tissWeigAuto2;
		f_VupTum_j_s_dense[tissIdx].coeffRef(denseIdx) = nbGroupVoxels * tissWeigAuto2;

		g_VupTum_j_s[tissIdx].coeffRef(voxelIdx) = 2 * nbGroupVoxels * tissWeigAuto2;
		g_VupTum_j_s_dense[tissIdx].coeffRef(denseIdx) =  2 * nbGroupVoxels * tissWeigAuto2;
	}

	for (SpIntVec::InnerIterator it(voxelInvolved_vUpNorCon_Int); it; ++it)	{

		voxelIdx = it.index();
		denseIdx = it.value() - 1;

		aggVox = voxelOriginRepresentative_Int_j.coeffRef(voxelIdx) - 1;
		nbGroupVoxels = voxelAgg[aggVox].get_nbitsVoxels();

		idNormal = myData.get_voxelInTissue(voxelIdx).get_itsNormalTissue();
		currTissue = myData.get_tissue(idNormal);

		tissIdx = currTissue.get_itsIndex();

		if (itscaseIdx == 6 )
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsNorOverWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));

		tissWeigAuto2 =	myData.get_itsPlans(planID).get_itsNorOverWeight() *
						( 1/ ((double)currTissue.get_itsPercentage() *currTissue.get_itsNbVoxels()));

		}
		else
		{

		tissWeigAuto = myData.get_itsPlans(planID).get_ItemWeight(tissIdx) *
						myData.get_itsPlans(planID).get_itsNorOverWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));

		tissWeigAuto2 =	myData.get_itsPlans(planID).get_itsNorOverWeight() *
						( 1/ ((double)currTissue.get_itsNbVoxels()));
		}

		f_VupNorm_j.coeffRef( voxelIdx ) = nbGroupVoxels * tissWeigAuto;
		f_VupNorm_j_dense.coeffRef( denseIdx ) = nbGroupVoxels * tissWeigAuto;

		g_VupNorm_j.coeffRef( voxelIdx ) = 2 * nbGroupVoxels * tissWeigAuto;
		g_VupNorm_j_dense.coeffRef( denseIdx ) = 2 * nbGroupVoxels * tissWeigAuto;

		f_VupNorm_j_s[tissIdx].coeffRef(voxelIdx) = nbGroupVoxels * tissWeigAuto2;
		f_VupNorm_j_s_dense[tissIdx].coeffRef(denseIdx) = nbGroupVoxels * tissWeigAuto2;

		g_VupNorm_j_s[tissIdx].coeffRef(voxelIdx) = 2 * nbGroupVoxels * tissWeigAuto2;
		g_VupNorm_j_s_dense[tissIdx].coeffRef(denseIdx) = 2 * nbGroupVoxels * tissWeigAuto2;
	}

	voxelInvolved_vLowCon_Int.prune(0);
	voxelInvolved_vUpNorCon_Int.prune(0);
	voxelInvolved_vUpTumCon_Int.prune(0);

}
#endif // PCG_WITH_CPLEX

// Registers every sampled voxel of a structure with positive weight in the RMP terms: target
// voxels in the underdose (vLow) and target-overdose (vUpTum) terms, healthy voxels in the
// overdose (vUpNorm) term. Stores the thresholds b and the maps voxel index -> dense row
// (voxelInvolved_*) and dense row -> sample index (voxelInvolved_v*_Z_dense).
void BCG::registerSampledVoxels()
{
	char varName[64];
	int voxelIdx;
	Tissue currTissue;
	double tissLowThr, tissUpThr;
	double tissWeig;
	int nbGroupVoxels;
	int idTumor, idNormal;
	int aggVox;
	int nbVoxels;
	double tissWeigAuto;

	int normVoxIdx = 0;
	int tumorUpVoxIdx = 0;
	int tumorLowVoxIdx = 0;

	std::cout << "registerSampledVoxels" << std::endl;

	std::cout << "voxelOriginRepresentative_Int_j nnz = "
				<< voxelOriginRepresentative_Int_j.nonZeros()
				<< std::endl;;

	for (SpIntVec::InnerIterator it(voxelOriginRepresentative_Int_j); it; ++it)	{

		voxelIdx = it.index();
		aggVox = it.value() - 1;

		idNormal = myData.get_voxelInTissue(voxelIdx).get_itsNormalTissue();
		idTumor = myData.get_voxelInTissue(voxelIdx).get_itsTumorTissue();

		if (idTumor >= 0){

			currTissue = myData.get_tissue(idTumor);

			tissWeig = currTissue.get_itsWeight() * ( 1/ ((double)currTissue.get_itsNbVoxels()));

			if (tissWeig > 0){

				tissLowThr = currTissue.get_itsDoseLowerThreshold();
				tissUpThr = currTissue.get_itsDoseUpperThresold();

				b_Con_Vlow_j.coeffRef(voxelIdx) = tissLowThr;
				b_Con_Vlow_j_dense.coeffRef(tumorLowVoxIdx) = tissLowThr;

				voxelInvolved_vLowCon.coeffRef(voxelIdx) = 1;
				voxelInvolved_vLowCon_Int.coeffRef(voxelIdx) = tumorLowVoxIdx+1 ;
				voxelInvolved_vLowCon_dense[tumorLowVoxIdx] = voxelIdx;
				voxelInvolved_vTum_Z_dense[tumorLowVoxIdx] = aggVox;
				tumorLowVoxIdx++;

				b_Con_VupTum_j.coeffRef(voxelIdx) = tissUpThr;
				b_Con_VupTum_j_dense.coeffRef(tumorUpVoxIdx) = tissUpThr;

				voxelInvolved_vUpTumCon.coeffRef(voxelIdx) = 1;
				voxelInvolved_vUpTumCon_Int.coeffRef(voxelIdx) = tumorUpVoxIdx+1;
				voxelInvolved_vUpTumCon_dense[tumorUpVoxIdx] = voxelIdx;

				tumorUpVoxIdx++;

			}// end if (tissWeig > 0 )

		} //end if (idTumor >= 0)
		if (idNormal >= 0 )	{

			currTissue = myData.get_tissue(idNormal);
			tissWeig = currTissue.get_itsWeight() * (1/ ((double) currTissue.get_itsNbVoxels()));

			if (tissWeig > 0 ){

				tissUpThr = currTissue.get_itsDoseUpperThresold();

				b_Con_VupNorm_j.coeffRef( voxelIdx ) = tissUpThr;
				b_Con_VupNorm_j_dense.coeffRef( normVoxIdx ) = tissUpThr;

				voxelInvolved_vUpNorCon.coeffRef( voxelIdx ) = 1;
				voxelInvolved_vUpNorCon_Int.coeffRef( voxelIdx ) = normVoxIdx+1;
				voxelInvolved_vUpNorCon_dense[normVoxIdx] = voxelIdx;
				voxelInvolved_vNor_Z_dense[normVoxIdx] = aggVox;

				normVoxIdx++;

			}//end if (tissWei > 0)
		}// end if (idNorm >0)
	}

	b_Con_VupNorm_j.prune(0.0);
	b_Con_VupTum_j.prune(0.0);
	b_Con_Vlow_j.prune(0.0);

	voxelInvolved_vLowCon.prune(0.0);
	voxelInvolved_vUpNorCon.prune(0.0);
	voxelInvolved_vUpTumCon.prune(0.0);

	voxelInvolved_vLowCon_Int.prune(0);
	voxelInvolved_vUpNorCon_Int.prune(0);
	voxelInvolved_vUpNorCon_Int.prune(0);

}

// Algorithm 3 counterpart of registerSampledVoxels: also creates the violation variables,
// constraints and dose expressions in the CPLEX model.
#ifdef PCG_WITH_CPLEX
void BCG::registerSampledVoxels_CPLEX()
{
	char 	varName[64];
	int 	voxelIdx;
	Tissue 	currTissue;
	double 	tissLowThr, tissUpThr;
	double 	tissWeig;
	int 	nbGroupVoxels;
	int 	idTumor, idNormal;
	int 	aggVox;
	int 	nbVoxels;
	double 	tissWeigAuto;
	int		voxelOriginRepresentative_Int_j_nnZ;

	int normVoxIdx = 0;
	int tumorUpVoxIdx = 0;
	int tumorLowVoxIdx = 0;

	voxelOriginRepresentative_Int_j_nnZ= voxelOriginRepresentative_Int_j.nonZeros();

	cmp_exp_Z_j = IloExprArray (env, voxelOriginRepresentative_Int_j_nnZ);

	for (SpIntVec::InnerIterator it(voxelOriginRepresentative_Int_j); it; ++it)	{

		voxelIdx = it.index();
		aggVox = it.value() - 1;

		if (aggVox < 0 )
			continue;

		cmp_exp_Z_j[aggVox] = IloExpr(env);
		voxelInvolved_vZCon_CPLEX.coeffRef(voxelIdx) = aggVox + 1;

		idNormal = myData.get_voxelInTissue(voxelIdx).get_itsNormalTissue();
		idTumor = myData.get_voxelInTissue(voxelIdx).get_itsTumorTissue();

		if (idTumor >= 0){

			currTissue = myData.get_tissue(idTumor);

			tissWeig = currTissue.get_itsWeight() * ( 1/ ((double)currTissue.get_itsNbVoxels()));

			if (tissWeig > 0){

				tissLowThr = currTissue.get_itsDoseLowerThreshold();
				tissUpThr = currTissue.get_itsDoseUpperThresold();

				cmpVlow.add(IloNumVar(env, 0 , IloInfinity, ILOFLOAT));
				cmp_Con_Vlow_j.add( tissLowThr - cmpVlow[cmpVlow.getSize() - 1] <= 0);

				/* set name */
				if (itsSetNameFlag == 1){

					snprintf(varName, sizeof(varName), "Vlow_%d_%d_%ld", voxelIdx, currTissue.get_itsIndex(),(long) (cmpVlow.getSize() - 1));
					cmpVlow[cmpVlow.getSize() - 1].setName(varName);
					snprintf(varName, sizeof(varName), "mp_Con_Vlow_%d_%d_%ld", voxelIdx, currTissue.get_itsIndex(), (long) (cmp_Con_Vlow_j.getSize() - 1));
					cmp_Con_Vlow_j[cmp_Con_Vlow_j.getSize() - 1].setName(varName);
				}

				ModelMast.add(cmp_Con_Vlow_j[cmp_Con_Vlow_j.getSize() - 1]);

				voxelInvolved_vLowCon_CPLEX.coeffRef(voxelIdx) = (int) cmpVlow.getSize();

				cmpVuPTum.add(IloNumVar(env, 0 , minTumorTreshold, ILOFLOAT));
				cmp_Con_VupTum_j.add(- tissUpThr - cmpVuPTum[cmpVuPTum.getSize() - 1] <= 0);

				voxelInvolved_vUpTumCon_CPLEX.coeffRef(voxelIdx) = (int) cmpVuPTum.getSize();

				/* set name */
				if (itsSetNameFlag == 1)
				{
					snprintf(varName, sizeof(varName), "VuPTumor_%d_%d_%ld", voxelIdx, currTissue.get_itsIndex(), (long) (cmpVuPTum.getSize() - 1));
					cmpVuPTum[cmpVuPTum.getSize() - 1].setName(varName);
					snprintf(varName, sizeof(varName), "mp_Con_VupTumor_%d_%d_%ld", voxelIdx, currTissue.get_itsIndex(),(long) (cmp_Con_VupTum_j.getSize() - 1));
					cmp_Con_VupTum_j[cmp_Con_VupTum_j.getSize() - 1].setName(varName);
				}

				ModelMast.add(cmp_Con_VupTum_j[voxelInvolved_vUpTumCon_CPLEX.coeffRef(voxelIdx) - 1]);

				b_Con_Vlow_j.coeffRef(voxelIdx) = tissLowThr;
				b_Con_Vlow_j_dense.coeffRef(tumorLowVoxIdx) = tissLowThr;

				voxelInvolved_vLowCon.coeffRef(voxelIdx) = 1;
				voxelInvolved_vLowCon_Int.coeffRef(voxelIdx) = tumorLowVoxIdx+1 ;
				voxelInvolved_vLowCon_dense[tumorLowVoxIdx] = voxelIdx;
				voxelInvolved_vTum_Z_dense[tumorLowVoxIdx] = aggVox;
				tumorLowVoxIdx++;

				b_Con_VupTum_j.coeffRef(voxelIdx) = tissUpThr;
				b_Con_VupTum_j_dense.coeffRef(tumorUpVoxIdx) = tissUpThr;

				voxelInvolved_vUpTumCon.coeffRef(voxelIdx) = 1;
				voxelInvolved_vUpTumCon_Int.coeffRef(voxelIdx) = tumorUpVoxIdx+1;
				voxelInvolved_vUpTumCon_dense[tumorUpVoxIdx] = voxelIdx;

				tumorUpVoxIdx++;

			}// end if (tissWeig > 0 )

		} //end if (idTumor >= 0)

		if (idNormal >= 0 )	{

			currTissue = myData.get_tissue(idNormal);
			tissWeig = currTissue.get_itsWeight() * (1/ ((double) currTissue.get_itsNbVoxels()));

			if (tissWeig > 0 ){

				tissUpThr = currTissue.get_itsDoseUpperThresold();

				cmpVuPNorm.add(IloNumVar(env, 0 , minTumorTreshold, ILOFLOAT));
				cmp_Con_VupNorm_j.add(- tissUpThr - cmpVuPNorm[cmpVuPNorm.getSize() - 1] <= 0);

				voxelInvolved_vUpNorCon_CPLEX.coeffRef(voxelIdx) = (int) cmpVuPNorm.getSize();

				/* set name */
				if (itsSetNameFlag == 1)
				{
					snprintf(varName, sizeof(varName), "VuPnorm_%d_%d_%ld", voxelIdx, currTissue.get_itsIndex(), (long) (cmpVuPNorm.getSize() - 1));
					cmpVuPNorm[cmpVuPNorm.getSize() - 1].setName(varName);
					snprintf(varName, sizeof(varName), "mp_Con_VupNorm_%d_%d_%ld", voxelIdx, currTissue.get_itsIndex(), (long) (cmp_Con_VupNorm_j.getSize() - 1));
					cmp_Con_VupNorm_j[cmp_Con_VupNorm_j.getSize() - 1].setName(varName);
				}

				ModelMast.add(cmp_Con_VupNorm_j[voxelInvolved_vUpNorCon_CPLEX.coeffRef(voxelIdx) - 1]);

				b_Con_VupNorm_j.coeffRef( voxelIdx ) = tissUpThr;
				b_Con_VupNorm_j_dense.coeffRef( normVoxIdx ) = tissUpThr;

				voxelInvolved_vUpNorCon.coeffRef( voxelIdx ) = 1;
				voxelInvolved_vUpNorCon_Int.coeffRef( voxelIdx ) = normVoxIdx+1;
				voxelInvolved_vUpNorCon_dense[normVoxIdx] = voxelIdx;
				voxelInvolved_vNor_Z_dense[normVoxIdx] = aggVox;

				normVoxIdx++;

			}//end if (tissWei > 0)
		}// end if (idNorm >0)
	}

	cmp_exp_Z_j_Total = IloExprArray (env, voxelRepresentative_Int_j.nonZeros());

	for (SpIntVec::InnerIterator it(voxelRepresentative_Int_j); it; ++it)	{

		voxelIdx = it.index();
		aggVox = it.value() - 1;

		if (aggVox < 0 )
			continue;

		cmp_exp_Z_j_Total[aggVox] = IloExpr(env);

	}

	b_Con_VupNorm_j.prune(0.0);
	b_Con_VupTum_j.prune(0.0);
	b_Con_Vlow_j.prune(0.0);

	voxelInvolved_vLowCon.prune(0.0);
	voxelInvolved_vUpNorCon.prune(0.0);
	voxelInvolved_vUpTumCon.prune(0.0);

	voxelInvolved_vLowCon_Int.prune(0);
	voxelInvolved_vUpNorCon_Int.prune(0);
	voxelInvolved_vUpNorCon_Int.prune(0);

	voxelInvolved_vLowCon_CPLEX.prune(0.0);
	voxelInvolved_vUpNorCon_CPLEX.prune(0.0);
	voxelInvolved_vUpTumCon_CPLEX.prune(0.0);

}
#endif // PCG_WITH_CPLEX

// Appends the aperture prepared by prepareApertureColumn (apertures[0]) as a new RMP column with
// intensity 0: extends x, gamma and the dense matrices A, and stores it in the column pool.
void BCG::addApertureColumn( vector < Aperture > & apertures, short int iter )
{
	char 	varName[64];
	int 	nbNewApertures = (int) apertures.size();  						// nb new apertures
	double 	t1, t2, tTotal;	// to calculate local times
	int 	tempInt;
	int 	tempInt1, tempInt2;
	double 	tempDouble;
	int 	tumorTissue, normalTissue;
	int		voxelIdx;

	int gamma_size_before = gamma.size();
	int k = 0;

		gamma.push_back(TwoDouble(0));
		gamma[gamma.size() - 1].setLBUB(0,RMAX);

		mpGamma_dense.conservativeResize(gamma_size_before + 1);
		mpGamma_dense[gamma_size_before] = 0;

		mpPoolApertures.push_back(apertures[k]);			// add the aperture to the column pool
		mpPoolApertures[mpPoolApertures.size() - 1].set_itsIndex(mpPoolApertures.size() - 1); // column index of the aperture
		mpPoolApertures[mpPoolApertures.size() - 1].set_itsIterGen(iter); 				// iteration in which the column was generated

	A_Con_Vlow_j_dense.conservativeResize(Eigen::NoChange, gamma_size_before+1);
	A_Con_Vlow_j_dense.col(gamma_size_before) = newAperture_A_Con_Vlow_j_2_dense;

	A_Con_VupTum_j_dense.conservativeResize(Eigen::NoChange, gamma_size_before+1);
	A_Con_VupTum_j_dense.col(gamma_size_before) = newAperture_A_Con_VupTum_j_2_dense;

	A_Con_VupNorm_j_dense.conservativeResize(Eigen::NoChange, gamma_size_before+1);
	A_Con_VupNorm_j_dense.col(gamma_size_before) = newAperture_A_Con_VupNorm_j_2_dense;

	// Z Expressions dense
	A_Con_Z_j_dense.conservativeResize(Eigen::NoChange, gamma_size_before+1);

	A_Con_Z_j_dense.col(gamma_size_before) = newAperture_A_Con_Z_j_2_dense;

}

// Appends the new column to A_Con_Z_j_Total (dose of all evaluation voxels).
void BCG::addApertureColumn_allVoxels( vector < Aperture > & apertures, short int iter )
{

	// Z Expressions Total

	DoseMatrix tempMatrix = A_Con_Z_j_Total;
	A_Con_Z_j_Total.resize(tempMatrix.rows(), tempMatrix.cols() + 1);
	A_Con_Z_j_Total.setZero();
	A_Con_Z_j_Total.prune(0.0);

	for (int k = 0; k < tempMatrix.cols(); k++ )
		A_Con_Z_j_Total.col(k) = tempMatrix.col(k);

	A_Con_Z_j_Total.col(A_Con_Z_j_Total.cols() - 1) = newAperture_A_Con_Z_j_2_Total;

}

// Algorithm 3 counterpart of addApertureColumn: also adds the column to the CPLEX constraints
// and to sum(x) = doseRate_MAX.
#ifdef PCG_WITH_CPLEX
void BCG::addApertureColumn_CPLEX( vector < Aperture > & apertures, short int iter )
{
	char 	varName[64];
	int 	nbNewApertures = (int) apertures.size();  	// nb new apertures
	double 	t1, t2, tTotal;		// to calculate local times
	int 	tempInt;
	int 	tempInt1, tempInt2;
	double 	tempDouble;
	int 	tumorTissue, normalTissue;
	int		voxelIdx;
	int 	denseIdx;
	int 	aggVox;
	double 	value;

	int gamma_size_before = gamma.size();
	int nbNewColumns = 1;
	IloNumColumnArray colGamma(env, nbNewColumns); // gamma column as mpGamma

	int k = 0;

 		colGamma[k] = IloNumColumn(env);		// add gamma column

		gamma.push_back(TwoDouble(0));
		gamma[gamma.size() - 1].setLBUB(0,RMAX);

		mpGamma_dense.conservativeResize(gamma_size_before + 1);
		mpGamma_dense[gamma_size_before] = 0;

		mpGamma.resize(gamma_size_before + 1);

		mpPoolApertures.push_back(apertures[k]);												// add the aperture to the column pool
		mpPoolApertures[mpPoolApertures.size() - 1].set_itsIndex(mpPoolApertures.size() - 1); 	// column index of the aperture
		mpPoolApertures[mpPoolApertures.size() - 1].set_itsIterGen(iter); 						// iteration in which the column was generated

		for (SpDoubleVec::InnerIterator it(voxelInvolved_vZCon_CPLEX); it; ++it)  	{

			voxelIdx = it.index();
			denseIdx = int (it.value()) - 1;

			value = newAperture_A_Con_Z_j_2_dense[denseIdx];

			tumorTissue = myData.get_voxelInTissue(voxelIdx).get_itsTumorTissue();
			normalTissue = myData.get_voxelInTissue(voxelIdx).get_itsNormalTissue();

			if (tumorTissue >= 0)	{


				tempInt = voxelInvolved_vLowCon_CPLEX.coeffRef(voxelIdx);
				if ( tempInt > 0)
					colGamma[k] += cmp_Con_Vlow_j[tempInt- 1]( - value);

				tempInt = voxelInvolved_vUpTumCon_CPLEX.coeffRef(voxelIdx);
				if ( tempInt > 0)
					colGamma[k] += cmp_Con_VupTum_j[tempInt - 1]( value);

			}

			// healthy voxel: coefficient in its overdose constraint
			if (normalTissue >= 0) {

				tempInt = voxelInvolved_vUpNorCon_CPLEX.coeffRef(voxelIdx);
				if ( tempInt > 0)
					colGamma[k] += cmp_Con_VupNorm_j[tempInt - 1](value);

			}

		} // end for matrix

		// cons: cmp_Con_sumGamma : Sum(k) gamma_k <= gamma_max
		colGamma[k] += cmp_Con_sumGamma(1);

		cmpGamma.add(IloNumVar(colGamma[k], 0, (RMAX), ILOFLOAT));

		if (itsSetNameFlag == 1)
		{
			snprintf(varName, sizeof(varName), "gamma_%ld", (long) (cmpGamma.getSize() - 1));
			cmpGamma[cmpGamma.getSize() - 1].setName(varName);
		}

		ModelMast.add(cmpGamma[cmpGamma.getSize() - 1]);
		cplex.getNcols();  // to flush some garbage values; it was useful to make model construction more efficient

	// release the temporary column objects
	for (int k = 0; k < nbNewColumns; k++)	  {
		colGamma[k].end();
	}
	colGamma.end();

	A_Con_Vlow_j_dense.conservativeResize(Eigen::NoChange, gamma_size_before+1);
	A_Con_Vlow_j_dense.col(gamma_size_before) = newAperture_A_Con_Vlow_j_2_dense;

	A_Con_VupTum_j_dense.conservativeResize(Eigen::NoChange, gamma_size_before+1);
	A_Con_VupTum_j_dense.col(gamma_size_before) = newAperture_A_Con_VupTum_j_2_dense;

	A_Con_VupNorm_j_dense.conservativeResize(Eigen::NoChange, gamma_size_before+1);
	A_Con_VupNorm_j_dense.col(gamma_size_before) = newAperture_A_Con_VupNorm_j_2_dense;

	// Z Expressions dense
	A_Con_Z_j_dense.conservativeResize(Eigen::NoChange, gamma_size_before+1);
	A_Con_Z_j_dense.col(gamma_size_before) = newAperture_A_Con_Z_j_2_dense;

}
#endif // PCG_WITH_CPLEX

// Algorithm 3: adds the new column to the dose expressions of the sampled and of all
// evaluation voxels.
#ifdef PCG_WITH_CPLEX
void BCG::addApertureColumn_allVoxels_CPLEX( vector < Aperture > & apertures, short int iter )
{
	int		voxelIdx;
	int 	denseIdx;
	int 	aggVox;
	double 	value;

		for (SpDoubleVec::InnerIterator it(voxelInvolved_vZCon_CPLEX); it; ++it)  	{

			voxelIdx = it.index();
			denseIdx = int (it.value()) - 1;
			value = newAperture_A_Con_Z_j_2_dense[denseIdx];
			cmp_exp_Z_j[denseIdx] += (value * cmpGamma[cmpGamma.getSize() - 1]);
		}

		for (SpIntVec::InnerIterator it(voxelRepresentative_Int_j); it; ++it)  	{

			voxelIdx = it.index();
			aggVox = int (it.value()) - 1;
			value = newAperture_A_Con_Z_j_2_Total.coeffRef(aggVox);
			cmp_exp_Z_j_Total[aggVox] += (value * cmpGamma[cmpGamma.getSize() - 1]);
		}
}
#endif // PCG_WITH_CPLEX

// Evaluates the DVH criteria of plan `plan` for the dose voxelDose_Z (stored in the plan);
// returns true if some criterion is not met.
bool BCG::reportDVH_plan( SpDoubleVec & voxelDose_Z, int plan)
{

	bool 	flag_change = false;
	bool	tempBool;
	int 	i,j;
	double 	desire;

	// reset DVH_obj_diff to 0
	for (auto& sub : DVH_obj_diff)	{
		std::fill(sub.begin(), sub.end(), 0);
	}

	// reset dvh obj actual value to 0
	vector < DVHobj >  & itsDVHObj = myData.get_itsPlans(plan).get_itsDVHObj();

	vector < double > itsDVHunsat(itsDVHObj.size(),0);

	for (int p = 0; p < itsDVHObj.size(); p++){
		itsDVHObj[p].set_itsActFrac(0);
	}

	// iterate on all tissues
	for (int tissIdx = 0; tissIdx < nbT; tissIdx++)  	{
		calcul_DVHobj_tissue(tissIdx, voxelDose_Z, itsDVHObj);
	}

	for (int p = 0; p < itsDVHObj.size(); p++)  {

		tempBool = itsDVHObj[p].get_itsOverLower();
		i = ( tempBool == false ? 0 : 1);
		j = itsDVHObj[p].get_itsTissue();

		itsDVHunsat[p] = itsDVHObj[p].calcul_diff();

		DVH_obj_diff[i][j] += itsDVHunsat[p];

	}

	double totalDiff = 0;
	for (j = 0; j < nbT; j++ )
		for (i  = 0 ; i < 2; i++){
			totalDiff += DVH_obj_diff[i][j];
		}

	if (totalDiff > 0)
	{

		flag_change = true;
	}

	return flag_change;

}

// Computes the DVH values of the criteria itsDVHObj for voxelDose_Z and writes them to
// BCG_DetailsFile; always returns false.
bool BCG::writeDVHValues(SpDoubleVec & voxelDose_Z, int plan,
				ofstream & BCG_DetailsFile, vector < DVHobj > & itsDVHObj)
{

	bool 	flag_change = false;
	bool	tempBool;
	int 	i,j;
	double 	desire;

	vector < double > itsDVHunsat(itsDVHObj.size(),0);

	for (int p = 0; p < itsDVHObj.size(); p++){
		itsDVHObj[p].set_itsActFrac(0);
	}

	// iterate on all tissues
	for (int tissIdx = 0; tissIdx < nbT; tissIdx++)  	{
		calcul_DVHobj_tissue(tissIdx, voxelDose_Z, itsDVHObj);
	}

	for (int p = 0; p < itsDVHObj.size(); p++)  {

		BCG_DetailsFile << itsDVHObj[p].get_itsActFrac() << "\t";

	}

	return flag_change;

}

// For each voxel of structure tissIdx, takes the dose of its sample representative and adds
// its volume share to the DVH criteria of the structure that it satisfies.
void BCG::calcul_DVHobj_tissue(int tissIdx, SpDoubleVec & voxelDose_Z, vector < DVHobj > & itsDVHObj)
{
	int  	aggVox;
	int  	originIndex;
	bool 	flag;
	double 	doseVox;
	int 	voxIdx;
	double 	dose;
	int		indexInDVH;

	Tissue & tissue = myData.get_tissue_mutable(tissIdx);
	vector <TwoDouble> itsOverDVHpoints, itsLowerDVHpoints;

	itsOverDVHpoints = tissue.get_itsDVH_Over();
	itsLowerDVHpoints = tissue.get_itsDVH_Lower();
	if (itsOverDVHpoints.size() == 0 && itsLowerDVHpoints.size() == 0  )
		return;

	vector <Voxel> & tissueVoxels = tissue.get_itsVoxel();

	vector <AdjList> & tissueVoxelsDose = tissue.get_itsVoxelsActDose();

	tissueVoxelsDose.clear();

	flag = tissue.get_itsTumorFlag();

	// iterate on tissue voxels
	for (vector<Voxel>::iterator itVoxel = tissueVoxels.begin(); itVoxel != tissueVoxels.end(); ++itVoxel)	{

		voxIdx = itVoxel -> get_VoxelIndex() - 1;
		aggVox = voxelRepresentative_Int_j.coeffRef(voxIdx) - 1;
		originIndex = voxelAgg[aggVox].get_itsOriginIndex();

		if (itscaseIdx == 6 & ( originIndex < 0 || aggVox < 0))
			continue;

		doseVox = voxelDose_Z.coeffRef(originIndex);

		tissueVoxelsDose.push_back(AdjList(voxIdx, doseVox));

		if (flag == 0)	{

			for (int k = 0; k < itsOverDVHpoints.size() ; k++ )	{
				dose = itsOverDVHpoints[k].getV1();
				indexInDVH = itsOverDVHpoints[k].get_indexInDVH();
				if (doseVox >= dose){
					itsDVHObj[indexInDVH].add_itsActFrac(100/ ((double) tissue.get_itsNbVoxels()));
				}
			}
		}
		else{
			for (int k = 0; k < itsLowerDVHpoints.size() ; k++ )	{
				dose = itsLowerDVHpoints[k].getV1();
				indexInDVH = itsLowerDVHpoints[k].get_indexInDVH();
				if (doseVox >= dose){
					itsDVHObj[indexInDVH].add_itsActFrac(100/((double) tissue.get_itsNbVoxels()));
				}
			}
			for (int k = 0; k < itsOverDVHpoints.size() ; k++ )	{
				dose = itsOverDVHpoints[k].getV1();
				indexInDVH = itsOverDVHpoints[k].get_indexInDVH();
				if (doseVox >= dose){
					itsDVHObj[indexInDVH].add_itsActFrac(100/ ((double) tissue.get_itsNbVoxels()));
				}
			}
		}

	}

}

// CG-BCG, first part of an iteration (before pricing). On the first iteration builds the active
// set S_t and the violations. Finds a_t / s_t. If a simplex-descent step is possible (see the
// decision below) pricing is skipped (flag_pricing_run = 0); otherwise the pricing duals are
// computed (computePricingDuals) and flag_pricing_run = 1. timeInFunc returns the time spent here.
double BCG::bcgStep_beforePricing(DualValues & dualValues1, bool dualGetFlag,
							bool flag_alarm, SpDoubleVec & voxelDose_Vup_Normal,
							SpDoubleVec & voxelDose_vLow_Tumor, SpDoubleVec & voxelDose_Z,
							int nbIteration , ofstream & BCG_DetailsFile, bool & flag_pricing_run,
							double & timeInFunc , ofstream & BCG_testFile)
{
	char logname[700];
	int nbThreads = myData.get_parameter().get_itsNbThreads();
	double t1, t2, tTotal;	// to calculate local times
	int objidx;

	bcg_time.resize(27, 0);
	std::fill(bcg_time.begin(), bcg_time.end(), 0);

	t1 = getWallTime();

	itsRun ++; 		// keeps nb iterations master model will run

	std::cout << "\n \t \t \t \t \t solve BCG itsRun = " << itsRun << "\t";

	/* begin solving */

	int St_size ;

	if (nbIteration == 1)
	{
		St.clear();

		// active set S_t: columns with positive intensity; reset the column bounds
		for (int k = 0; k < mpPoolApertures.size(); k++)	{

			if (gamma[k].getV1() > 0)
			{
				St.push_back(k);
			}

			gamma[k].setV2 (0); // lower bound
			gamma[k].setV3 (RMAX); // upper bound

		}

		St_size = St.size();

		mpGamma_select_dense.resize(St_size);
		mpGamma_select_dense.setZero();

		delta_f_select_dense.resize(St_size);
		delta_f_select_dense.setZero();

		for (int objidx2 = 0; objidx2 < itsActStructObj.size(); objidx2++)
		{
			objidx = itsActStructObj[objidx2];

			delta_f_select_dense_s[objidx].resize(St_size);
			delta_f_select_dense_s[objidx].setZero();
		}

		for (int objidx2 = 0; objidx2 < nbO; objidx2++)
		{

			delta_f_select_dense_o[objidx2].resize(St_size);
			delta_f_select_dense_o[objidx2].setZero();

		}

		int k;
		for (int k2 = 0; k2 < St_size; k2++)	{
			k = St[k2];
			mpGamma_select_dense.coeffRef(k2) = gamma[k].getV1();

		}

		std::cout << std::endl;

		/* Calculate mpVuPNorm, mpVuPTum, mpVlow */
		mpVuPNorm_dense.noalias() = A_Con_VupNorm_j_dense * mpGamma_dense  - b_Con_VupNorm_j_dense;
		mpVuPTum_dense.noalias() = A_Con_VupTum_j_dense * mpGamma_dense  - b_Con_VupTum_j_dense;
		mpVlow_dense.noalias() = b_Con_Vlow_j_dense + A_Con_Vlow_j_dense * mpGamma_dense;

		mpVuPNorm_dense = mpVuPNorm_dense.unaryExpr(&PosExp);
		mpVlow_dense = mpVlow_dense.unaryExpr(&PosExp);
		mpVuPTum_dense = mpVuPTum_dense.unaryExpr(&PosExp);

		z_x1_dense.noalias() = A_Con_Z_j_dense * mpGamma_dense;

		FW_dualGapEst_phi = std::numeric_limits<double>::infinity();
		flag_finalObjsolved = 0;

		if ( myData.get_parameter().get_flag_ParetoSurface() == 1 )
		{

			mpObj = updateViolationsAndObjective(mpGamma_dense, 1, 1);
			flag_finalObjsolved = 1;
		}

	}

	t2 = getWallTime();
	tTotal = t2 - t1;
	bcg_time[0] = tTotal; // BCG_0_Initial

	t1 = getWallTime();

	St_size = St.size();

	// gradient restricted to S_t (delta_f_select_dense) from the previous iteration (zero in the first)

	// a_t / s_t: active columns with the largest / smallest partial derivative
	at = -1;
	deltaF_at = -9999999999;
	st = -1;
	deltaF_st = 9999999999;

	int at_select = -1;
	int st_select = -1;

	double deltaF;

	for (int  idx = 0; idx < St_size; idx++)
	{
		deltaF = delta_f_select_dense.coeffRef(idx);

		if (deltaF > deltaF_at)
		{
			deltaF_at = deltaF;
			at = St[idx];
			at_select = idx;
		}
		if (deltaF < deltaF_st)
		{
			deltaF_st = deltaF;
			st = St[idx];
			st_select = idx;
		}

	}

	for (int objidx2 = 0; objidx2 < itsActStructObj.size(); objidx2++)
	{
		objidx = itsActStructObj[objidx2];

		deltaF_at_s[objidx] = delta_f_select_dense_s[objidx].coeffRef(at_select);
		deltaF_st_s[objidx] = delta_f_select_dense_s[objidx].coeffRef(st_select);
	}

	for (int  objidx2 = 0; objidx2 < nbO; objidx2++)
	{

		deltaF_at_o[objidx2] = delta_f_select_dense_o[objidx2].coeffRef(at_select);
		deltaF_st_o[objidx2] = delta_f_select_dense_o[objidx2].coeffRef(st_select);
	}

	t2 = getWallTime();
	tTotal = t2 - t1;
	bcg_time[1] = tTotal; // BCG_1_CalculdeltaFatst

	t1 = getWallTime();

	deltaF_xt = delta_f_select_dense.transpose() * mpGamma_select_dense;	// <grad f(x), x>

	if (myData.get_parameter().get_flag_ParetoSurface() == 1 )
	{
		for (int  objidx2 = 0; objidx2 < itsActStructObj.size(); objidx2++)
		{
			objidx = itsActStructObj[objidx2];

			deltaF_xt_s[objidx] = delta_f_select_dense_s[objidx].transpose() * mpGamma_select_dense;
		}

		for (int  objidx2 = 0; objidx2 < nbO; objidx2++)
		{

			deltaF_xt_o[objidx2] = delta_f_select_dense_o[objidx2].transpose() * mpGamma_select_dense;
		}

	}

	t2 = getWallTime();
	tTotal = t2 - t1;
	bcg_time[2] = tTotal; // BCG_2_deltaF_xt

	std::cout << "\n \t \t \t \t flag_skipPricing  = " << flag_skipPricing
			 << "\t max_nonColumnIterations  = " << myData.get_parameter().get_max_nonColumnIterations()
			<< std::endl;

	BCG_testFile << "flag_skipPricing  = " << flag_skipPricing
			 << "\t max_nonColumnIterations  = " << myData.get_parameter().get_max_nonColumnIterations()
			<< std::endl;

	t1 = getWallTime();

	// BCG decision: simplex-descent step (skip pricing) while a_t - s_t >= phi / Q, the iteration
	// limit is not reached, at most max_nonColumnIterations steps were skipped in a row and the
	// lower bound need not be refreshed (flag_update_LB); otherwise run the pricing.
	if ((deltaF_at - deltaF_st) < (FW_dualGapEst_phi / FW_dualGap_acuracy_Q) )
		std::cout << " \n \t \t \t \t The reason is FW_dualGap.\n";
	else if (nbIteration == myData.get_parameter().get_itsMaxIter())
		std::cout << " \n \t \t \t \t The reason is nbIteration.\n";
	else if (flag_skipPricing >= myData.get_parameter().get_max_nonColumnIterations())
		std::cout << " \n \t \t \t \t The reason is max_nonColumnIterations.\n";
	else if (flag_update_LB != 0)
		std::cout << " \n \t \t \t \t The reason is flag_update_LB.\n";

	if ( (deltaF_at - deltaF_st) >= (FW_dualGapEst_phi / FW_dualGap_acuracy_Q)
		&& (nbIteration != myData.get_parameter().get_itsMaxIter() )
		&& (flag_skipPricing < myData.get_parameter().get_max_nonColumnIterations())
		&& (flag_update_LB == 0)
		)
	{
		flag_pricing_run = 0; // do not run the pricing sub problem

		avg_delta_f = delta_f_select_dense.sum();

		avg_delta_f /=  St_size;
		flag_skipPricing ++;

		t2 = getWallTime();
		tTotal = t2 - t1;
		bcg_time[3] = tTotal; // BCG_3_(if_NO_pricing)_avg_deltaF

	}
	else{

		flag_pricing_run = 1;// run the pricing sub problem

		flag_skipPricing = 0;
		computePricingDuals(dualValues1);

		t2 = getWallTime();
		tTotal = t2 - t1;
		bcg_time[4] = tTotal; // BCG_4_(if_Yes_pricing)_dual_dfun

		flag_update_LB = 0;

	}

	std::cout << "\t \t \t \t  flag_pricing_run = " << flag_pricing_run
				<< "\t flag_skipPricing = " << flag_skipPricing
				<< "\t flag_update_LB = " << flag_update_LB
				<< std::endl;

	timeInFunc = bcg_time[0] + bcg_time[1] + bcg_time[2] + bcg_time[3] + bcg_time[4];

	return (0);
}

// CG-FW, first part of an iteration: on the first iteration builds S_t and the gradient; finds
// a_t / s_t and computes the pricing duals (pricing is run in every CG-FW iteration).
double BCG::fwStep_beforePricing(DualValues & dualValues1, bool dualGetFlag,
									bool flag_alarm, SpDoubleVec & voxelDose_vUp_Normal,
									SpDoubleVec & voxelDose_vLow_Tumor,
									SpDoubleVec & voxelDose_Z, int nbIteration,
									ofstream & BCG_DetailsFile, double & timeInFunc)
{
	char logname[700];
	int nbThreads = myData.get_parameter().get_itsNbThreads();
	double t1, t2, tTotal;	// to calculate local times

	fw_time.resize(20, 0);
	std::fill(fw_time.begin(), fw_time.end(), 0);

	t1 = getWallTime();

	itsRun ++; 		// keeps nb iterations master model will run

	std::cout << " ---------------------------------- " << std::endl;
	std::cout << "\n itsRun = " << itsRun << std::endl;
	std::cout << " ---------------------------------- " << std::endl;

	/* begin solving */

	int St_size ;

	std::cout << "nbIteration = " << nbIteration << std::endl;

	if (nbIteration == 1)
	{
		St.clear();
		std::cout << "St = " ;

		// active set S_t: columns with positive intensity; reset the column bounds
		for (int k = 0; k < mpPoolApertures.size(); k++)	{

			if (gamma[k].getV1() > 0)
			{
				St.push_back(k);
				std::cout << k << "\t";
			}

			gamma[k].setV2 (0); // lower bound
			gamma[k].setV3 (RMAX); // upper bound

		}

		St_size = St.size();

		mpGamma_select_dense.resize(St_size);
		mpGamma_select_dense.setZero();

		delta_f_select_dense.resize(St_size);
		delta_f_select_dense.setZero();

		int k;
		for (int k2 = 0; k2 < St_size; k2++)	{
			k = St[k2];
			mpGamma_select_dense.coeffRef(k2) = gamma[k].getV1();

		}

		std::cout << std::endl;

		/* Calculate mpVuPNorm, mpVuPTum, mpVlow */
		mpVuPNorm_dense.noalias() = A_Con_VupNorm_j_dense * mpGamma_dense  - b_Con_VupNorm_j_dense;
		mpVuPTum_dense.noalias() = A_Con_VupTum_j_dense * mpGamma_dense  - b_Con_VupTum_j_dense;
		mpVlow_dense.noalias() = b_Con_Vlow_j_dense + A_Con_Vlow_j_dense * mpGamma_dense;

		mpVuPTum_dense = mpVuPTum_dense.unaryExpr(&PosExp);
		mpVlow_dense = mpVlow_dense.unaryExpr(&PosExp);

		z_x1_dense.noalias() = A_Con_Z_j_dense * mpGamma_dense;

		computeGradient(mpGamma_dense, grad_mpGamma_dense, grad_mpGamma_dense_s);

	}

	t2 = getWallTime();
	tTotal = t2 - t1;
	fw_time[0] = tTotal; // FW0

	t1 = getWallTime();

	St_size = St.size();

	// gradient restricted to S_t (delta_f_select_dense): from the previous iteration, or computed above

	// a_t / s_t: active columns with the largest / smallest partial derivative
	at = -1;
	deltaF_at = -9999999999;
	st = -1;
	deltaF_st = 9999999999;

	double deltaF;

	for (int  idx = 0; idx < St_size; idx++)
	{

		deltaF = delta_f_select_dense[idx];
		if (deltaF > deltaF_at)
		{
			deltaF_at = deltaF;
			at = St[idx];
		}
		if (deltaF < deltaF_st)
		{
			deltaF_st = deltaF;
			st = St[idx];
		}
	}

	t2 = getWallTime();
	tTotal = t2 - t1;
	fw_time[1] = tTotal; // F1

	t1 = getWallTime();

	deltaF_xt = delta_f_select_dense.transpose() * mpGamma_select_dense;	// <grad f(x), x>

	t2 = getWallTime();
	tTotal = t2 - t1;
	fw_time[2] = tTotal; // FW2

	t1 = getWallTime();

	computePricingDuals(dualValues1);

	t2 = getWallTime();
	tTotal = t2 - t1;
	fw_time[3] = tTotal; // FW3

	BCG_DetailsFile << "\t ";
	BCG_DetailsFile << "\t " << fw_time[0];
	BCG_DetailsFile << "\t " << fw_time[1];
	BCG_DetailsFile << "\t " << fw_time[2];
	BCG_DetailsFile << "\t " << fw_time[3];

	timeInFunc = fw_time[0]+ fw_time[1] + fw_time[2] + fw_time[3];

	return (0);
}

// CG-BCG, second part of an iteration (after pricing). With an improving aperture: adds it as a
// column and line-searches towards its vertex (FW step), updating phi. Otherwise: simplex-descent
// step on S_t. Then updates x, the objective(s), the gradient and the Lemma-1 lower bounds
// (value_LB, value_LB_s, value_LB_o) and sets flag_optimality. Returns the objective.
double BCG::bcgStep_afterPricing(DualValues & dualValues1, bool dualGetFlag,
									bool flag_alarm, SpDoubleVec & voxelDose_vUp_Normal, SpDoubleVec & voxelDose_vLow_Tumor,
									SpDoubleVec & voxelDose_Z, int nbIteration, Aperture & newAperture, bool & flag_apertureAdd , int nbApertureSize,
									double & deltaF_at_out, double & deltaF_st_out, double & deltaF_xt_out, double & deltaF_wt_out,
									ofstream & BCG_DetailsFile, bool & flag_optimality,
									bool flag_pricing_run, int planCounter, double & timeInFunc)
{

	char logname[700];
	int nbThreads = myData.get_parameter().get_itsNbThreads();
	double t1, t2, tTotal;	// to calculate local times
	double t3, t4, tTotal2;	// to calculate local times

	double tempDouble;
	int w;
	int objidx;

	ColVector_double tempVec_dense_Normal;
	ColVector_double tempVec_dense_Tumor;

	ColVector_double x1_dense;
	ColVector_double x2_dense;
	ColVector_double x_prev_dense;

	ColVector_double finalx_dense;
	ColVector_double grad_finalx_dense;
	vector < ColVector_double > grad_finalx_dense_s (nbT);
	vector < ColVector_double > grad_finalx_dense_o (nbO);

	ColVector_double grad_x1_dense;
	ColVector_double grad_x_prev_dense;

	ColVector_double zx1_Normal_dense, zx2_Normal_dense,
					zx1_Tumor_dense, zx2_Tumor_dense;

	double fx1, fx2, ffinalx;
	vector < double > fx1_s;
	vector < double > fx1_o;

	double Nu = 999999999999;
	double tempNu;

	int St_size = St.size();

	t1 = getWallTime();

	double newAlpha = double( 2 ) / 3;
	double min_alpha = std::max(std::pow(0.9, St_size) * 0.15, 0.01);
	double final_lambda;

	int 	newToleranceIter = nbIteration % myData.get_parameter().get_lineSearch_tolerance_powere();
	double 	newTolerance = std::pow(myData.get_parameter().get_lineSearch_tolerance_base(), newToleranceIter);
	double 	newTolerance10 = std::pow(myData.get_parameter().get_lineSearch_tolerance_base(), newToleranceIter);
			newTolerance10 = std::max( newTolerance10, myData.get_parameter().get_lineSearch_tolerance_min() );
	double 	newalpha10 = myData.get_parameter().get_lineSearch_alpha();
	int 	final_ls_iter = 1;

	bool 	flag_inObjCheck = 0;

	double final_squaredNorm_gerad_gamma = grad_mpGamma_dense.squaredNorm();

	deltaF_at_out = deltaF_at;
	deltaF_st_out = deltaF_st;
	deltaF_xt_out = deltaF_xt;

	t2 = getWallTime();
	tTotal = t2 - t1;
	bcg_time[5] = tTotal; // BCG_5_Init2

	std::cout << "\t \t \t \t mpObj = " << mpObj << std::endl;

	for (int objidx2 = 0; objidx2 < mpObj_o.size(); objidx2++)
	{
		std::cout << "\t \t \t \t \t objidx2 = "<< objidx2 << "\t mpObj_o[objidx2] = " << mpObj_o[objidx2] << std::endl;

	}

	std::cout << "\t \t \t \t flag_pricing_run = " << flag_pricing_run << std::endl;
	if (nbApertureSize > 0)
		std::cout << "\t \t \t \t newAperture itsObj = " << newAperture.get_itsObj() << std::endl;

	// pricing found no improving aperture and the gradient is small: x is optimal
	if ( flag_pricing_run == 1 && newAperture.get_itsObj() >= 0 && final_squaredNorm_gerad_gamma < myData.get_parameter().get_bcg_tolerance1() )
	{
		flag_apertureAdd = 0;

		flag_optimality = 1;
		return mpObj;
	}
	// pricing step: add the new aperture and line-search from x towards its vertex (doseRate_MAX on it)
	else if (flag_pricing_run == 1 && newAperture.get_itsObj() < 0)
	{
		t1 = getWallTime();
		fx1 = mpObj;
		fx1_s = mpObj_s;
		fx1_o = mpObj_o;

		vector <Aperture> newApertures2;
		if (nbApertureSize > 0 )
		{
			deltaF_wt = newAperture.get_itsObj();
			deltaF_wt_s = newAperture.get_itsObj_s();
			deltaF_wt_o = newAperture.get_itsObj_o();

			newApertures2.push_back(newAperture);
		}

		deltaF_wt_out = deltaF_wt;

		flag_apertureAdd = 1;

		t2 = getWallTime();
		tTotal = t2 - t1;
		bcg_time[6] = tTotal; // BCG_6_Yes_Pricing_newColumnPushBack

		t1 = getWallTime();

		prepareApertureColumn(newAperture);

		t2 = getWallTime();
		tTotal = t2 - t1;
		bcg_time[7] = tTotal; // BCG_7_Yes_Pricing_addArc

		t1 = getWallTime();

		prepareApertureColumn_allVoxels(newAperture);

		t2 = getWallTime();
		tTotal = t2 - t1;

		t1 = getWallTime();

		addApertureColumn(newApertures2, nbIteration);

			myData.get_itsPlans(planCounter).add_itsApertures(mpPoolApertures[mpPoolApertures.size()-1].get_itsIndex());
			myData.get_itsPlans(planCounter).add_itsSectorApertures(mpPoolApertures[mpPoolApertures.size()-1].get_itsSec(), mpPoolApertures[mpPoolApertures.size()-1].get_itsIndex());

		t2 = getWallTime();
		tTotal = t2 - t1;
		bcg_time[7] += tTotal; // BCG_7_Yes_Pricing_addArc
		std::cout << "\t \t \t \t addApertureColumn Time = " << tTotal << std::endl;

		t1 = getWallTime();

		addApertureColumn_allVoxels(newApertures2, nbIteration);

		t2 = getWallTime();
		tTotal = t2 - t1;

		std::cout << "\t \t \t \t addApertureColumn_allVoxels Time = " << tTotal << std::endl;

		t1 = getWallTime();

		x1_dense = mpGamma_dense;

		x2_dense.resize(mpGamma_dense.size());
		x2_dense.setZero();
		w = gamma.size() - 1;
		x2_dense[w] = myData.get_parameter().get_doseRate_MAX();

		t2 = getWallTime();
		tTotal = t2 - t1;
		bcg_time[8] = tTotal; // BCG_8_Yes_Pricing_X2

		t1 = getWallTime();

		zx1_Normal_dense.resize(A_Con_VupNorm_j_dense.rows());
		zx1_Normal_dense.noalias() = A_Con_VupNorm_j_dense * x1_dense;
		zx2_Normal_dense.resize(A_Con_VupNorm_j_dense.rows());
		zx2_Normal_dense.noalias() = A_Con_VupNorm_j_dense * x2_dense;
		zx1_Tumor_dense.resize(A_Con_VupTum_j_dense.rows());
		zx1_Tumor_dense.noalias() =  A_Con_VupTum_j_dense * x1_dense;
		zx2_Tumor_dense.resize(A_Con_VupTum_j_dense.rows());
		zx2_Tumor_dense.noalias() =  A_Con_VupTum_j_dense * x2_dense;

		tempVec_dense_Normal = zx1_Normal_dense - zx2_Normal_dense;
		tempVec_dense_Tumor = zx1_Tumor_dense - zx2_Tumor_dense;

		g_VupNorm_10_j_dense.resize(g_VupNorm_j_dense.size());
		g_VupNorm_10_j_dense = g_VupNorm_j_dense.cwiseProduct(tempVec_dense_Normal);

		g_VupTum_10_j_dense.resize(g_VupTum_j_dense.size());
		g_VupTum_10_j_dense = g_VupTum_j_dense.cwiseProduct(tempVec_dense_Tumor);

		g_Vlow_10_j_dense.resize(g_Vlow_j_dense.size());
		g_Vlow_10_j_dense = g_Vlow_j_dense.cwiseProduct(tempVec_dense_Tumor);
		g_Vlow_10_j_dense = (-1) * g_Vlow_10_j_dense;

		t2 = getWallTime();
		tTotal = t2 - t1;
		bcg_time[9] = tTotal; // BCG_9_Yes_Pricing_LS_Calcul_1_LS

		t1 = getWallTime();

		lambda_up = 1;
		lambda_low = 0;

		double value_x1 = lineSearchDerivative(1, zx1_Normal_dense, zx2_Normal_dense,
											zx1_Tumor_dense, zx2_Tumor_dense);

		t2 = getWallTime();
		tTotal = t2 - t1;
		bcg_time[10] = tTotal; // BCG_10_Yes_Pricing_LS_Calcul_2_LineFunc_LS

		t1 = getWallTime();

		final_lambda = lineSearchBisection(x1_dense, x2_dense, value_x1,
							newalpha10, newTolerance10, final_ls_iter, fx1,
							zx1_Normal_dense, zx2_Normal_dense, zx1_Tumor_dense, zx2_Tumor_dense);

		t2 = getWallTime();
		tTotal = t2 - t1;
		bcg_time[11] = tTotal; // BCG_11_Yes_Pricing_LS

		t1 = getWallTime();

		finalx_dense = final_lambda * x1_dense + (1 - final_lambda) * x2_dense;

		t2 = getWallTime();
		tTotal = t2 - t1;
		bcg_time[12] = tTotal; // BCG_12_Yes_Pricing_finalX

		t1 = getWallTime();

		// update of the dual-gap estimate phi
		if (nbIteration == 1)
		{
			FW_dualGapEst_phi = (deltaF_xt - deltaF_wt) / 2;
		}

		if ( (deltaF_xt - deltaF_wt) < (FW_dualGapEst_phi / FW_dualGap_acuracy_Q) )
		{
			FW_dualGapEst_phi /= 2;

		}

		t2 = getWallTime();
		tTotal = t2 - t1;
		bcg_time[13] = tTotal; // BCG_13_Yes_Pricing_Update_Phi

	}
	else // simplex-descent step on the active set (no pricing, or no improving aperture)
	{
		flag_apertureAdd = 0;

		t1 = getWallTime();

		if (flag_pricing_run == 1)
		{
			avg_delta_f = delta_f_select_dense.sum();
			avg_delta_f /=  St_size;

		}

		x1_dense = mpGamma_dense;
		deltaF_wt = (- std::numeric_limits<double>::infinity());
		deltaF_wt_out = deltaF_wt;

		if (myData.get_parameter().get_flag_ParetoSurface() == 1 )
		{
			for (int objidx2 = 0; objidx2 < itsActStructObj.size(); objidx2++)
			{
				objidx = itsActStructObj[objidx2];

				deltaF_wt_s[objidx] = -std::numeric_limits<double>::infinity();
			}
			for (int objidx2 = 0; objidx2 < nbO; objidx2++)
			{

				deltaF_wt_o[objidx2] = -std::numeric_limits<double>::infinity();
			}
		}

		flag_columnAdd = 0;

		t2 = getWallTime();
		tTotal = t2 - t1;
		bcg_time[14] = tTotal; // BCG_14_NO_Pricing_Init

		t1 = getWallTime();

		// direction d = grad - mean(grad) on S_t; Nu = largest step keeping x >= 0
		// (column 0 absorbs the remainder of the simplex constraint)
		mpd_dense.resize(x1_dense.size());
		mpd_dense.setZero();

		tempDouble = 0;

		for (int i = 0; i < St_size; i++)
		{
			mpd_dense[St[i]] = delta_f_select_dense[i] - avg_delta_f;

			if ( mpd_dense[St[i]] > 0)
			{
				tempNu = x1_dense[St[i]] / mpd_dense[St[i]];
				if ( tempNu < Nu)
					Nu = tempNu;
			}
			else if (mpd_dense[St[i]] < 0)
			{
				tempDouble += mpd_dense[St[i]];
			}

		}

		tempNu = x1_dense[0] / ( (-1) * tempDouble);

		if ( tempNu < Nu )
			Nu = tempNu;

		t2 = getWallTime();
		tTotal = t2 - t1;
		bcg_time[15] = tTotal; // BCG_15_NO_Pricing_Calcul_d_Nu

		t1 = getWallTime();

		x2_dense.resize(x1_dense.size());
		x2_dense = x1_dense - Nu * mpd_dense;

		tempDouble  = x2_dense.sum() - x2_dense.coeffRef(0);

		x2_dense[0] = myData.get_parameter().get_doseRate_MAX() - tempDouble;

		t2 = getWallTime();
		tTotal = t2 - t1;
		bcg_time[16] = tTotal; // BCG_16_NO_Pricing_calcul_x2

		t1 = getWallTime();

		if ( myData.get_parameter().get_flag_ParetoSurface() == 1 && flag_finalObjsolved == 0 )
		{
			mpObj = updateViolationsAndObjective(finalx_dense, 1, 1);
			fx1_s = mpObj_s;
			fx1_o = mpObj_o;

		}
		else if ( flag_finalObjsolved == 0 )
		{
			fx1 = evaluateObjective(x1_dense);
		}
		else {

			fx1 = mpObj;
			fx1_s = mpObj_s;
			fx1_o = mpObj_o;

		}

		t2 = getWallTime();
		tTotal = t2 - t1;
		bcg_time[17] = tTotal; // BCG_17_NO_Pricing_calcul_f_x1_(if required)

		t1 = getWallTime();

		fx2 = evaluateObjective(x2_dense);

		t2 = getWallTime();
		tTotal = t2 - t1;
		bcg_time[18] = tTotal; // BCG_18_NO_Pricing_calcul_f_x2

		// accept the full step if it decreases the objective, otherwise line search
		if (fx2 < fx1)
		{
			t1 = getWallTime();

			flag_inObjCheck = 1;
			finalx_dense = x2_dense;
			ffinalx = fx2;

			t2 = getWallTime();
			tTotal = t2 - t1;
			bcg_time[19] = tTotal; // BCG_19_NO_Pricing_finalx_if_fx2<fx1

		}
		else
		{
			t1 = getWallTime();

			zx1_Normal_dense.resize(A_Con_VupNorm_j_dense.rows());
			zx1_Normal_dense.noalias() = A_Con_VupNorm_j_dense * x1_dense;
			zx2_Normal_dense.resize(A_Con_VupNorm_j_dense.rows());
			zx2_Normal_dense.noalias() = A_Con_VupNorm_j_dense * x2_dense;
			zx1_Tumor_dense.resize(A_Con_VupTum_j_dense.rows());
			zx1_Tumor_dense.noalias() =  A_Con_VupTum_j_dense * x1_dense;
			zx2_Tumor_dense.resize(A_Con_VupTum_j_dense.rows());
			zx2_Tumor_dense.noalias() =  A_Con_VupTum_j_dense * x2_dense;

			tempVec_dense_Normal = zx1_Normal_dense - zx2_Normal_dense;
			tempVec_dense_Tumor = zx1_Tumor_dense - zx2_Tumor_dense;

			g_VupNorm_10_j_dense.resize(g_VupNorm_j_dense.size());
			g_VupNorm_10_j_dense = g_VupNorm_j_dense.cwiseProduct(tempVec_dense_Normal);

			g_VupTum_10_j_dense.resize(g_VupTum_j_dense.size());
			g_VupTum_10_j_dense = g_VupTum_j_dense.cwiseProduct(tempVec_dense_Tumor);

			g_Vlow_10_j_dense.resize(g_Vlow_j_dense.size());
			g_Vlow_10_j_dense = g_Vlow_j_dense.cwiseProduct(tempVec_dense_Tumor);
			g_Vlow_10_j_dense = (-1) * g_Vlow_10_j_dense;

			t2 = getWallTime();
			tTotal = t2 - t1;
			bcg_time[20] = tTotal; // BCG_20_NO_Pricing_LS_Calcul_1_LS

			t1 = getWallTime();

			lambda_up = 1;
			lambda_low = 0;

			double value_x1 = lineSearchDerivative(1, zx1_Normal_dense, zx2_Normal_dense, zx1_Tumor_dense, zx2_Tumor_dense);

			t2 = getWallTime();
			tTotal = t2 - t1;
			bcg_time[21] = tTotal; // BCG_21_NO_Pricing_LS_Calcul_2_LineFunc_LS

			t1 = getWallTime();

			final_lambda = lineSearchBisection(x1_dense, x2_dense, value_x1,
							newalpha10, newTolerance10, final_ls_iter, fx1,
							zx1_Normal_dense, zx2_Normal_dense, zx1_Tumor_dense, zx2_Tumor_dense);
			finalx_dense = final_lambda * x1_dense + (1 - final_lambda) * x2_dense;

			t2 = getWallTime();
			tTotal = t2 - t1;
			bcg_time[22] = tTotal; // BCG_22_NO_Pricing_LS

		}

	}

	t1 = getWallTime();

	mpGamma_dense = finalx_dense;

	for (int idx = 0; idx < gamma.size(); idx++)
	{
		gamma[idx].setV1(mpGamma_dense[idx]);
	}

	t2 = getWallTime();
	tTotal = t2 - t1;
	bcg_time[23] = tTotal; // BCG_23_update_x

	t1 = getWallTime();

	if ( myData.get_parameter().get_flag_ParetoSurface() == 1 )
	{

		mpObj = updateViolationsAndObjective(finalx_dense, 1, 1);
		flag_finalObjsolved = 1;
	}
	else if ( ( nbIteration % myData.get_parameter().get_bcgFinalObjCalculIter() == 0 )
		|| nbIteration == myData.get_parameter().get_itsMaxIter () - 1
		)
	{
		std::cout << "\t \t \t \t  In 20 iteration " << std::endl;
		std::cout << "\t \t \t \t flag_pricing_run =  " << flag_pricing_run  << std::endl;

		mpObj = updateViolationsAndObjective(finalx_dense, 1, 0);
		flag_finalObjsolved = 1;
	}
	else
	{
		std::cout << "\t \t \t \t Out 20 iteration " << std::endl;
		std::cout << "\t \t \t \t flag_pricing_run =  " << flag_pricing_run  << std::endl;

		mpObj = updateViolationsAndObjective(finalx_dense, 0, 0);
		flag_finalObjsolved = 0;
	}

	t2 = getWallTime();
	tTotal = t2 - t1;
	bcg_time[24] = tTotal; // BCG_24_FinalObjectivefunction5

	t1 = getWallTime();

	computeGradient_perObjective(finalx_dense, grad_finalx_dense, grad_finalx_dense_s, grad_finalx_dense_o);
	grad_mpGamma_dense = grad_finalx_dense;
	grad_mpGamma_dense_s = grad_finalx_dense_s;
	grad_mpGamma_dense_o = grad_finalx_dense_o;

	t2 = getWallTime();
	tTotal = t2 - t1;
	bcg_time[25] = tTotal; // BCG_25_geradian_function7

	t1 = getWallTime();

	double final_squaredNorm_gerad_midx = grad_mpGamma_dense.squaredNorm();

	// Lemma-1 lower bound: f(x) - <grad f(x), x> + min(reduced cost of the new aperture, derivative
	// at s_t), kept as the best value so far; per structure (_s) and per objective (_o) in PCG mode.
	// flag_optimality: relative gap <= 0.5 % or small gradient.
	if ( myData.get_parameter().get_flag_ParetoSurface() == 1 && fx1 >= 0)
	{

		double avg_LB = 0;

		if (fx1 - deltaF_xt + std::min( deltaF_wt ,  deltaF_st ) > value_LB2)
		{
			value_LB2 = fx1 - deltaF_xt + std::min( deltaF_wt ,  deltaF_st );

			if (deltaF_wt <= deltaF_st)
			{

				for (int objidx2 = 0; objidx2 < itsActStructObj.size(); objidx2++)
				{
					objidx = itsActStructObj[objidx2];

					value_LB_s2[objidx] = fx1_s[objidx] - deltaF_xt_s[objidx] + deltaF_wt_s[objidx];

				}

			}
			else
			{

				for (int objidx2 = 0; objidx2 < itsActStructObj.size(); objidx2++)
				{
					objidx = itsActStructObj[objidx2];

					value_LB_s2[objidx] = fx1_s[objidx] - deltaF_xt_s[objidx] + deltaF_st_s[objidx];

				}

			}

		}

		if (fx1 - deltaF_xt + std::min( deltaF_wt ,  deltaF_st ) > value_LB)
		{
			value_LB = fx1 - deltaF_xt + std::min( deltaF_wt ,  deltaF_st );

			if (deltaF_wt <= deltaF_st)
			{

				for (int objidx2 = 0; objidx2 < itsActStructObj.size(); objidx2++)
				{
					objidx = itsActStructObj[objidx2];
					value_LB_s[objidx] = fx1_s[objidx] - deltaF_xt_s[objidx] + deltaF_wt_s[objidx];

					avg_LB += value_LB_s[objidx] * myData.get_itsPlans(planCounter).get_ItemWeight(objidx);
				}

				for (int objidx2 = 0; objidx2 < nbO; objidx2++)
				{
					value_LB_o[objidx2] = fx1_o[objidx2] - deltaF_xt_o[objidx2] + deltaF_wt_o[objidx2];
				}

			}
			else
			{
				for (int objidx2 = 0; objidx2 < itsActStructObj.size(); objidx2++)
				{
					objidx = itsActStructObj[objidx2];

					value_LB_s[objidx] = fx1_s[objidx] - deltaF_xt_s[objidx] + deltaF_st_s[objidx];
					avg_LB += value_LB_s[objidx] * myData.get_itsPlans(planCounter).get_ItemWeight(objidx);

				}

				for (int objidx2 = 0; objidx2 < nbO; objidx2++)
				{

					value_LB_o[objidx2] = fx1_o[objidx2] - deltaF_xt_o[objidx2] + deltaF_st_o[objidx2];

				}

			}
		}

		if ( ((fx1 - value_LB) / fx1) * 100 <= 0.5  ||  final_squaredNorm_gerad_midx < myData.get_parameter().get_bcg_tolerance1())
				flag_optimality = 1;
		else
				flag_optimality = 0;

	}
	else if (fx1 >= 0)	{

		value_LB = std::max(value_LB , fx1 - deltaF_xt + std::min( deltaF_wt ,  deltaF_st ) );

		if ( ((fx1 - value_LB) / fx1) * 100 <= 0.5  ||  final_squaredNorm_gerad_midx < myData.get_parameter().get_bcg_tolerance1())
				flag_optimality = 1;
		else
				flag_optimality = 0;

	}
	else{

		if ( final_squaredNorm_gerad_midx < myData.get_parameter().get_bcg_tolerance1() )
			flag_optimality = 1;
		else
			flag_optimality = 0;
	}

	t2 = getWallTime();
	tTotal = t2 - t1;
	bcg_time[26] = tTotal; // BCG_26_update_flag_optimality

	timeInFunc = bcg_time[5]+bcg_time[6]+bcg_time[7]+bcg_time[8]+bcg_time[9]+bcg_time[10]+bcg_time[11]+
	bcg_time[12]+bcg_time[13]+bcg_time[14]+bcg_time[15]+bcg_time[16]+bcg_time[17]+bcg_time[18]+
	bcg_time[19]+bcg_time[20]+bcg_time[21]+bcg_time[22]+bcg_time[23]+bcg_time[24]+bcg_time[25]+bcg_time[26];

	return (mpObj);

}

// Algorithm 3: solves the RMP (convex QP) with CPLEX and reads x and the pricing duals
// (print_results_MOCG_CPLEX). Returns the CPLEX objective value.
#ifdef PCG_WITH_CPLEX
double BCG::cplexStep(DualValues & dualValues1, bool dualGetFlag,
									bool flag_alarm, SpDoubleVec & voxelDose_vUp_Normal, SpDoubleVec & voxelDose_vLow_Tumor,
									SpDoubleVec & voxelDose_Z, int nbIteration, Aperture & newAperture, bool & flag_apertureAdd , int nbApertureSize,
									double & deltaF_at_out, double & deltaF_st_out, double & deltaF_xt_out, double & deltaF_wt_out,
									ofstream & BCG_DetailsFile, bool & flag_optimality,
									bool flag_pricing_run, int planCounter)
{

	char logname[700];
	int nbThreads = 1;

	double t1, t2, tTotal;	// to calculate local times
	double t3, t4, tTotal2;	// to calculate local times

	itsRun ++; 		// keeps nb iterations master model will run

	std::cout << "\n ---------------------------------- " << std::endl;
	std::cout << "\n itsRun = " << itsRun << std::endl;
	std::cout << " ---------------------------------- " << std::endl;

	/* begin solving */
	std::cout << "nbIteration = " << nbIteration << std::endl;

	snprintf(logname, sizeof(logname), "%s/master_log//Instance_CPLEX_%d_%f_%f_%f_%f_%f_%f_%f_%f_master_log_%d.log", pcgResultsDir(), argum_series,
					argum1, argum2, argum3, algorithmId, argum5, argum6, argum7, argum8, itsRun);

	// print master model in the following destinations
	snprintf(logname, sizeof(logname), "%s/Instance_CPLEX_%d_%f_%f_%f_%f_%f_%f_%f_%f_MasterModel_%d.lp", pcgResultsDir(),
	argum_series, argum1, argum2, argum3, algorithmId, argum5, argum6,argum7, argum8, itsRun);

	/* cplex options */

	/* cplex set parameters */
	cplex.setParam(IloCplex::Param::Threads, nbThreads);			// It takes only 1 thread to solve

	// barrier parameters
	cplex.setParam(IloCplex::RootAlg, IloCplex::Barrier ) ; 	// IloCplex::Concurrent IloCplex::Barrier Equal : cplex.setParam(IloCplex::RootAlg, 4) ;
	cplex.setParam(IloCplex::Param::Barrier::Crossover, -1) ;
	cplex.setParam(IloCplex::Param::Preprocessing::Dependency, -1) ; // -1:automatic, 0 off (default), 1 : urn on only at the beginning of preprocessing, ,2: turn on only at the end of preprocessing ,3: turn on at beginning and at end of preprocessing
	cplex.setParam(IloCplex::Param::Barrier::ColNonzeros, 20);// 0: (default automatic);  30, 300, 3000
	cplex.setParam(IloCplex::Param::Barrier::Ordering, 1);// 0: (default automatic);  1: AMD) , 2: AMF), 3: ND)
	cplex.setParam(IloCplex::Param::Barrier::StartAlg, 3);// 1: Dual 0 default, 2 Estimate dual,3 Avg primal estimate, 4 Avg primal estimate

	/* begin solving */
	cout << "\n \t nb constraints: " << cplex.getNrows() << "\t" << "nb variables:  " << cplex.getNcols() << endl;

	/* SOLVE */

	cplex.getNcols();  // to flush some garbage

	if (itsprintModelFlag == 1)
		cplex.exportModel(logname);

	cplex.getNcols();  // to flush some garbage values; it was useful to make model construction more efficient

	// on failure retry with default settings
	if (!cplex.solve()) {

		env.out() << "\t Solution Status: " << cplex.getStatus() << "\t";

		cplex.setParam(IloCplex::RootAlg, 1);

		cplex.setParam(IloCplex::RootAlg, 0 ) ; 	// IloCplex::Concurrent IloCplex::Barrier Equal : cplex.setParam(IloCplex::RootAlg, 4) ;
		cplex.setParam(IloCplex::Param::Preprocessing::Dependency, 0) ; // -1:automatic, 0 off (default), 1 : urn on only at the beginning of preprocessing, ,2: turn on only at the end of preprocessing ,3: turn on at beginning and at end of preprocessing
		cplex.setParam(IloCplex::Param::Barrier::ColNonzeros, 0);// 0: (default automatic);  30, 300, 3000
		cplex.setParam(IloCplex::Param::Barrier::Ordering, 0);// 0: (default automatic);  1: AMD) , 2: AMF), 3: ND)
		cplex.setParam(IloCplex::Param::Barrier::StartAlg, 1);// 1: Dual 0 default, 2 Estimate dual,3 Avg primal estimate, 4 Avg primal estimate
		cplex.setParam(IloCplex::Param::Advance, 0);// 0: do from scratch

		if (!cplex.solve()) {

			env.out() << "\t Solution Status: " << cplex.getStatus() << "\t";

			env.error() << "Failed to optimize the Master QP by default parameters also." << endl;
			cplex.exportModel(logname);

			throw(-1);

		}

	}

	/*Print status */

	if  ( ( cplex.getStatus() == IloAlgorithm::Infeasible ) ||
           ( cplex.getStatus() == IloAlgorithm::InfeasibleOrUnbounded  ) )
         env.out() << "\t No Solution" << endl;

    env.out() << "\t Solution Status: " << cplex.getStatus() << "\n";

	// print results
	print_results_MOCG_CPLEX(dualValues1, dualGetFlag);

    std::cout << "\t objective value = " << cplex.getObjValue() << "\n";

	return (cplex.getObjValue());

}
#endif // PCG_WITH_CPLEX

// CG-FW, second part of an iteration: if the new aperture improves (reduced cost < 0 and below
// the derivative at s_t) it is added and x moves towards its vertex, otherwise towards the vertex
// of s_t. Step: bisection line search (flag_FW_LS_strategy = 1) or 2/(t+2). Updates x, the
// objective, the gradient and the scalar lower bound value_LB. Returns the objective.
double BCG::fwStep_afterPricing(DualValues & dualValues1, bool dualGetFlag,
									bool flag_alarm, SpDoubleVec & voxelDose_vUp_Normal, SpDoubleVec & voxelDose_vLow_Tumor,
									SpDoubleVec & voxelDose_Z, int nbIteration, Aperture & newAperture, bool & flag_apertureAdd , int nbApertureSize,
									double & deltaF_at_out, double & deltaF_st_out, double & deltaF_xt_out, double & deltaF_wt_out,
									ofstream & BCG_DetailsFile, bool & flag_optimality, int planCounter, double & timeInFunc)
{

	char 	logname[700];
	int 	nbThreads = myData.get_parameter().get_itsNbThreads();
	double 	t1, t2, tTotal;	// to calculate local times
	double 	tempDouble;
	int 	w;
	SpDoubleVec tempVec;

	t1 = getWallTime();

	std::cout << "Frank-wolf  333 " << std::endl;

	vector < Aperture > newApertures2;

	if (nbApertureSize > 0)
	{
		deltaF_wt = newAperture.get_itsObj();
		newApertures2.push_back(newAperture);
	}
	else
	{
		deltaF_wt = 9999999999999;
		std::cout << "Be careful there was no new column!!!"<< std::endl;
		exit(1);
	}

	if ( flag_optimality == 1 &&  deltaF_wt >= 0)
	{
		return mpObj;
	}

	t2 = getWallTime(); // FW_2_1
	tTotal = t2 - t1;
	fw_time[4] = tTotal; // FW4

	t1 = getWallTime();

	std::cout << "deltaF_at = " << deltaF_at << std::endl;
	std::cout << "deltaF_st = " << deltaF_st << std::endl;
	std::cout << "deltaF_xt = " << deltaF_xt << std::endl;
	std::cout << "deltaF_wt = " << deltaF_wt << std::endl;

	deltaF_at_out = deltaF_at;
	deltaF_st_out = deltaF_st;
	deltaF_xt_out = deltaF_xt;
	deltaF_wt_out = deltaF_wt;

	std::cout << "deltaF_at -  deltaF_st = " << deltaF_at - deltaF_st << std::endl;
	std::cout << "deltaF_xt - deltaF_wt = " << deltaF_xt - deltaF_wt << std::endl;
	std::cout << "condition =  " << ((deltaF_at - deltaF_st) - (deltaF_xt - deltaF_wt) > 0.000001) << std::endl;

	ColVector_double x1_dense;
	ColVector_double x2_dense;
	ColVector_double x_prev_dense;

	ColVector_double finalx_dense;
	ColVector_double grad_finalx_dense;
	vector < ColVector_double > grad_finalx_dense_s;

	ColVector_double grad_x1_dense;
	ColVector_double grad_x_prev_dense;

	double fx1, fx2, ffinalx;

	ColVector_double zx1_Normal_dense, zx2_Normal_dense,
					zx1_Tumor_dense, zx2_Tumor_dense;

	ColVector_double tempVec_dense_Normal;
	ColVector_double tempVec_dense_Tumor;

	int St_size = St.size();

	double newAlpha = double( 2 ) / (2 + nbIteration);
	double newAlpha_LS = 1 - newAlpha;

	double final_lambda;

	int 	newToleranceIter = nbIteration % myData.get_parameter().get_lineSearch_tolerance_powere();
	int 	final_ls_iter = 1;

	double 	newTolerance10 = std::pow(myData.get_parameter().get_lineSearch_tolerance_base(), newToleranceIter);
			newTolerance10 = std::max( newTolerance10, myData.get_parameter().get_lineSearch_tolerance_min() );

	t2 = getWallTime();
	tTotal = t2 - t1;
	fw_time[5] = tTotal; // FW5

	t1 = getWallTime();

	fx1 = mpObj;
	double final_squaredNorm_gerad_x1_dense = grad_mpGamma_dense.squaredNorm();

	if ( deltaF_wt > 0 && final_squaredNorm_gerad_x1_dense < myData.get_parameter().get_bcg_tolerance1() ) // x1 = optimal
	{
		std::cout << "x1 is optimal. " << std::endl;

		flag_optimality = 1;
		flag_apertureAdd = 1;

		t2 = getWallTime();
		tTotal = t2 - t1;
		fw_time[6] = tTotal; // FW6

		return (mpObj);
	}
	else if ( deltaF_wt < deltaF_st && deltaF_wt < 0)  // direction to the vertex of the new aperture
	{
		std::cout << "Direction to wt 1 " << std::endl;
		flag_apertureAdd = 1;

		prepareApertureColumn(newAperture);

		t2 = getWallTime();
		tTotal = t2 - t1;
		fw_time[7] = tTotal; // FW7

		prepareApertureColumn_allVoxels(newAperture);

		t1 = getWallTime();

		addApertureColumn(newApertures2, nbIteration);

		t2 = getWallTime();
		tTotal = t2 - t1;
		fw_time[7] += tTotal; // FW7

		addApertureColumn_allVoxels(newApertures2, nbIteration);

		t1 = getWallTime();

		x1_dense = mpGamma_dense;

		x2_dense.resize(mpGamma_dense.size());
		x2_dense.setZero();
		w = gamma.size() - 1;
		x2_dense[w] = myData.get_parameter().get_doseRate_MAX();

		t2 = getWallTime();
		tTotal = t2 - t1;
		fw_time[8] = tTotal; // FW8

	}
	else // direction to the vertex of s_t
	{
		std::cout << "Direction to wt 2" << std::endl;
		flag_apertureAdd = 0;

		t2 = getWallTime();
		tTotal = t2 - t1;
		fw_time[9] = tTotal; // FW9

		t1 = getWallTime();

		x1_dense = mpGamma_dense;

		x2_dense.resize(mpGamma_dense.size());
		x2_dense.setZero();
		x2_dense[st] = myData.get_parameter().get_doseRate_MAX();

		t2 = getWallTime();
		tTotal = t2 - t1;
		fw_time[10] = tTotal; // FW10

	}

	t1 = getWallTime();

	if (myData.get_parameter().get_flag_FW_LS_strategy() == 0)
	{
		std::cout << "FW 1 iteration" << std::endl;

		finalx_dense = ( 1 - newAlpha) * x1_dense + newAlpha * x2_dense;
	}
	else
	{
		std::cout << "FW Line Search iteration" << std::endl;

		zx1_Normal_dense.resize(A_Con_VupNorm_j_dense.rows());
		zx1_Normal_dense.noalias() = A_Con_VupNorm_j_dense * x1_dense;
		zx2_Normal_dense.resize(A_Con_VupNorm_j_dense.rows());
		zx2_Normal_dense.noalias() = A_Con_VupNorm_j_dense * x2_dense;
		zx1_Tumor_dense.resize(A_Con_VupTum_j_dense.rows());
		zx1_Tumor_dense.noalias() =  A_Con_VupTum_j_dense * x1_dense;
		zx2_Tumor_dense.resize(A_Con_VupTum_j_dense.rows());
		zx2_Tumor_dense.noalias() =  A_Con_VupTum_j_dense * x2_dense;

		tempVec_dense_Normal = zx1_Normal_dense - zx2_Normal_dense;
		tempVec_dense_Tumor = zx1_Tumor_dense - zx2_Tumor_dense;

		g_VupNorm_10_j_dense.resize(g_VupNorm_j_dense.size());
		g_VupNorm_10_j_dense = g_VupNorm_j_dense.cwiseProduct(tempVec_dense_Normal);

		g_VupTum_10_j_dense.resize(g_VupTum_j_dense.size());
		g_VupTum_10_j_dense = g_VupTum_j_dense.cwiseProduct(tempVec_dense_Tumor);

		g_Vlow_10_j_dense.resize(g_Vlow_j_dense.size());
		g_Vlow_10_j_dense = g_Vlow_j_dense.cwiseProduct(tempVec_dense_Tumor);
		g_Vlow_10_j_dense = (-1) * g_Vlow_10_j_dense;

		lambda_up = 1;
		lambda_low = 0;

		double value_x1 = lineSearchDerivative(1, zx1_Normal_dense, zx2_Normal_dense,
											zx1_Tumor_dense, zx2_Tumor_dense);

		final_lambda = lineSearchBisection(x1_dense, x2_dense, value_x1,
							newAlpha_LS, newTolerance10, final_ls_iter, fx1,
							zx1_Normal_dense, zx2_Normal_dense, zx1_Tumor_dense,
							zx2_Tumor_dense);

		finalx_dense = final_lambda * x1_dense + (1 - final_lambda) * x2_dense;

		std::cout << " final_lambda = " << final_lambda << std::endl;

	}

	t2 = getWallTime(); // FW_2_4
	tTotal = t2 - t1;
	fw_time[11] = tTotal; // FW11

	t1 = getWallTime();

	mpGamma_dense = finalx_dense;

	for (int idx = 0; idx < gamma.size(); idx++)
	{
		gamma[idx].setV1( mpGamma_dense[idx] );
	}

		mpObj = updateViolationsAndObjective(finalx_dense, 1, 0);

	std::cout << "\n the objective function after Line Search in this iteration is : " << mpObj << std::endl;

	t2 = getWallTime();
	tTotal = t2 - t1;
	fw_time[12] = tTotal; // FW12

	t1 = getWallTime();

	computeGradient(finalx_dense, grad_finalx_dense, grad_finalx_dense_s);
	grad_mpGamma_dense = grad_finalx_dense;
	grad_mpGamma_dense_s = grad_finalx_dense_s;

	flag_optimality = 0;

 	double final_squaredNorm_gerad_midx = grad_mpGamma_dense.squaredNorm();

	if ( final_squaredNorm_gerad_midx < myData.get_parameter().get_bcg_tolerance1() )
		flag_optimality = 1;
	else
		flag_optimality = 0;

	t2 = getWallTime();
	tTotal = t2 - t1;
	fw_time[13] = tTotal; // FW13

	BCG_DetailsFile << "\t " << fw_time[4];
	BCG_DetailsFile << "\t " << fw_time[5];
	BCG_DetailsFile << "\t " << fw_time[6];
	BCG_DetailsFile << "\t " << fw_time[7];
	BCG_DetailsFile << "\t " << fw_time[8];
	BCG_DetailsFile << "\t " << fw_time[9];
	BCG_DetailsFile << "\t " << fw_time[10];
	BCG_DetailsFile << "\t " << fw_time[11];
	BCG_DetailsFile << "\t " << fw_time[12];
	BCG_DetailsFile << "\t " << fw_time[13];

	timeInFunc = fw_time[4] + fw_time[5] + fw_time[6]+
				fw_time[7]+fw_time[8]+fw_time[9]+
				fw_time[10] + fw_time[11] + fw_time[12]+fw_time[13];

	BCG_DetailsFile << " \t ";

	BCG_DetailsFile << "\t " << deltaF_at;
	BCG_DetailsFile << "\t " << deltaF_st;
	BCG_DetailsFile << "\t " << deltaF_xt;
	BCG_DetailsFile << "\t " << deltaF_wt;
	BCG_DetailsFile << "\t " << (deltaF_at - deltaF_st);
	BCG_DetailsFile << "\t " << (deltaF_xt - deltaF_wt);

	BCG_DetailsFile << "\t \t ";

	if (fx1 >= 0)	{
		BCG_DetailsFile << "\t " << fx1;
		BCG_DetailsFile << "\t " << fx1 - deltaF_xt + std::min( deltaF_wt ,  deltaF_st ) << "\t";
		value_LB = std::max(value_LB , fx1 - deltaF_xt + std::min( deltaF_wt ,  deltaF_st ) );
	}
	else
		BCG_DetailsFile << "\t NA \t NA \t";

	BCG_DetailsFile << value_LB;

	BCG_DetailsFile << "\t \t ";

	return (mpObj);

}

// Sets intensities <= 1e-6 to zero and returns the number of non-zero columns.
int BCG::cleanAndCountNonZeroIntensities()
{
	int nbNonZeroGamma =0;

	for (int i = 0; i < gamma.size(); i++)
	{
		if (gamma[i].getV1() <= 0.000001)
		{
			gamma[i].setV1(0);
			mpGamma_dense[i] = 0;
		}
		else{
			nbNonZeroGamma++;
		}
	}

	return nbNonZeroGamma;

}

// Gradient of the scalarised objective w.r.t. the column intensities at the stored violations,
// delta_f = sum over the three terms of A^T (g .* violation); also its restriction to S_t and,
// in PCG mode, the per-structure gradients. Returns <delta_f, x>.
double BCG::computeGradient(ColVector_double & x_dense, ColVector_double & delta_f_dense, vector < ColVector_double > & delta_f_dense_s)
{

	ColVector_double tempDeltaf_1;
	ColVector_double tempDeltaf_2;
	ColVector_double tempDeltaf_3;

	double tempDeltaf;

	omp_set_num_threads(3);
	#pragma omp parallel sections
	{
        #pragma omp section
		{
			ColVector_double temp1;
			temp1 = g_VupNorm_j_dense.cwiseProduct(mpVuPNorm_dense);
			tempDeltaf_1 = A_Con_VupNorm_j_dense.transpose() * temp1;

		}

        #pragma omp section
		{
			ColVector_double temp2;
			temp2 = g_Vlow_j_dense.cwiseProduct(mpVlow_dense);
			tempDeltaf_2 = A_Con_Vlow_j_dense.transpose() * temp2;

		}

        #pragma omp section
		{
			ColVector_double temp3;
			temp3 = g_VupTum_j_dense.cwiseProduct(mpVuPTum_dense);
			tempDeltaf_3 = A_Con_VupTum_j_dense.transpose() * temp3;

		}

	}

	delta_f_dense = tempDeltaf_1 + tempDeltaf_2 + tempDeltaf_3;

	tempDeltaf = delta_f_dense.transpose() * x_dense;

	int St_size = St.size();

	delta_f_select_dense.resize(St_size);
	delta_f_select_dense.setZero();

	int k;
	for (int k2 = 0; k2 < St_size; k2++)	{

		k = St[k2];
		delta_f_select_dense[k2] = delta_f_dense[k];
	}

	if (myData.get_parameter().get_flag_ParetoSurface() == 1)
	{

		vector < ColVector_double > tempDeltaf_10 (g_VupNorm_j_s_dense.size());
		vector < ColVector_double > tempDeltaf_20 (g_Vlow_j_s_dense.size());
		vector < ColVector_double > tempDeltaf_30 (g_VupTum_j_s_dense.size());

		omp_set_num_threads(3);
		#pragma omp parallel sections
		{
			#pragma omp section
			{
				ColVector_double temp10;
				for (int obj_Idx1 = 0; obj_Idx1 < g_VupNorm_j_s_dense.size(); obj_Idx1 ++)
				{
					temp10 = g_VupNorm_j_s_dense[obj_Idx1].cwiseProduct(mpVuPNorm_dense);
					tempDeltaf_10[obj_Idx1] = A_Con_VupNorm_j_dense.transpose() * temp10;
				}
			}

			#pragma omp section
			{
				ColVector_double temp20;
				for (int obj_Idx2 = 0; obj_Idx2 < g_Vlow_j_s_dense.size(); obj_Idx2 ++)
				{
					temp20 = g_Vlow_j_s_dense[obj_Idx2].cwiseProduct(mpVlow_dense);
					tempDeltaf_20[obj_Idx2] = A_Con_Vlow_j_dense.transpose() * temp20;
				}
			}

			#pragma omp section
			{
				ColVector_double temp30;
				for (int obj_Idx3 = 0; obj_Idx3 < g_VupTum_j_s_dense.size(); obj_Idx3 ++)
				{
					temp30 = g_VupTum_j_s_dense[obj_Idx3].cwiseProduct(mpVuPTum_dense);
					tempDeltaf_30[obj_Idx3] = A_Con_VupTum_j_dense.transpose() * temp30;
				}
			}

		}

		for (int obj_Idx = 0; obj_Idx < g_Vlow_j_s_dense.size(); obj_Idx ++)
		{
			delta_f_dense_s[obj_Idx] = tempDeltaf_10[obj_Idx] + tempDeltaf_20[obj_Idx] + tempDeltaf_30[obj_Idx];

			delta_f_select_dense_s[obj_Idx].resize(St_size);
			delta_f_select_dense_s[obj_Idx].setZero();

			int k;
			for (int k2 = 0; k2 < St_size; k2++)	{

				k = St[k2];
				delta_f_select_dense_s[obj_Idx][k2] = delta_f_dense_s[obj_Idx][k];
			}
		}

	}

	return (tempDeltaf);

}

// As computeGradient, plus the per-objective gradients (_o) used by the bi-objective
// lower bounds.
double BCG::computeGradient_perObjective(ColVector_double & x_dense, ColVector_double & delta_f_dense, vector < ColVector_double > & delta_f_dense_s, vector < ColVector_double > & delta_f_dense_o)
{

	ColVector_double tempDeltaf_1;
	ColVector_double tempDeltaf_2;
	ColVector_double tempDeltaf_3;

	double tempDeltaf;

	omp_set_num_threads(3);
	#pragma omp parallel sections
	{
        #pragma omp section
		{
			ColVector_double temp1;
			temp1 = g_VupNorm_j_dense.cwiseProduct(mpVuPNorm_dense);
			tempDeltaf_1 = A_Con_VupNorm_j_dense.transpose() * temp1;

		}

        #pragma omp section
		{
			ColVector_double temp2;
			temp2 = g_Vlow_j_dense.cwiseProduct(mpVlow_dense);
			tempDeltaf_2 = A_Con_Vlow_j_dense.transpose() * temp2;

		}

        #pragma omp section
		{
			ColVector_double temp3;
			temp3 = g_VupTum_j_dense.cwiseProduct(mpVuPTum_dense);
			tempDeltaf_3 = A_Con_VupTum_j_dense.transpose() * temp3;

		}

	}

	delta_f_dense = tempDeltaf_1 + tempDeltaf_2 + tempDeltaf_3;

	tempDeltaf = delta_f_dense.transpose() * x_dense;

	int St_size = St.size();

	delta_f_select_dense.resize(St_size);
	delta_f_select_dense.setZero();

	int k;
	for (int k2 = 0; k2 < St_size; k2++)	{

		k = St[k2];
		delta_f_select_dense[k2] = delta_f_dense[k];
	}

	if (myData.get_parameter().get_flag_ParetoSurface() == 1)
	{

		vector < ColVector_double > tempDeltaf_10 (g_VupNorm_j_s_dense.size());
		vector < ColVector_double > tempDeltaf_20 (g_Vlow_j_s_dense.size());
		vector < ColVector_double > tempDeltaf_30 (g_VupTum_j_s_dense.size());

		vector < ColVector_double > tempDeltaf_11 (g_VupNorm_j_o_dense.size());
		vector < ColVector_double > tempDeltaf_21 (g_Vlow_j_o_dense.size());
		vector < ColVector_double > tempDeltaf_31 (g_VupTum_j_o_dense.size());

		omp_set_num_threads(3);
		#pragma omp parallel sections
		{
			#pragma omp section
			{
				ColVector_double temp10;
				for (int obj_Idx1 = 0; obj_Idx1 < g_VupNorm_j_s_dense.size(); obj_Idx1 ++)
				{
					temp10 = g_VupNorm_j_s_dense[obj_Idx1].cwiseProduct(mpVuPNorm_dense);
					tempDeltaf_10[obj_Idx1] = A_Con_VupNorm_j_dense.transpose() * temp10;
				}

				for (int obj_Idx1 = 0; obj_Idx1 < g_VupNorm_j_o_dense.size(); obj_Idx1 ++)
				{
					temp10 = g_VupNorm_j_o_dense[obj_Idx1].cwiseProduct(mpVuPNorm_dense);
					tempDeltaf_11[obj_Idx1] = A_Con_VupNorm_j_dense.transpose() * temp10;
				}

			}

			#pragma omp section
			{
				ColVector_double temp20;
				for (int obj_Idx2 = 0; obj_Idx2 < g_Vlow_j_s_dense.size(); obj_Idx2 ++)
				{
					temp20 = g_Vlow_j_s_dense[obj_Idx2].cwiseProduct(mpVlow_dense);
					tempDeltaf_20[obj_Idx2] = A_Con_Vlow_j_dense.transpose() * temp20;
				}

				for (int obj_Idx2 = 0; obj_Idx2 < g_Vlow_j_o_dense.size(); obj_Idx2 ++)
				{
					temp20 = g_Vlow_j_o_dense[obj_Idx2].cwiseProduct(mpVlow_dense);
					tempDeltaf_21[obj_Idx2] = A_Con_Vlow_j_dense.transpose() * temp20;
				}

			}

			#pragma omp section
			{
				ColVector_double temp30;
				for (int obj_Idx3 = 0; obj_Idx3 < g_VupTum_j_s_dense.size(); obj_Idx3 ++)
				{
					temp30 = g_VupTum_j_s_dense[obj_Idx3].cwiseProduct(mpVuPTum_dense);
					tempDeltaf_30[obj_Idx3] = A_Con_VupTum_j_dense.transpose() * temp30;
				}

				for (int obj_Idx3 = 0; obj_Idx3 < g_VupTum_j_o_dense.size(); obj_Idx3 ++)
				{
					temp30 = g_VupTum_j_o_dense[obj_Idx3].cwiseProduct(mpVuPTum_dense);
					tempDeltaf_31[obj_Idx3] = A_Con_VupTum_j_dense.transpose() * temp30;
				}

			}

		}

		for (int obj_Idx = 0; obj_Idx < g_Vlow_j_s_dense.size(); obj_Idx ++)
		{
			delta_f_dense_s[obj_Idx] = tempDeltaf_10[obj_Idx] + tempDeltaf_20[obj_Idx] + tempDeltaf_30[obj_Idx];

			delta_f_select_dense_s[obj_Idx].resize(St_size);
			delta_f_select_dense_s[obj_Idx].setZero();

			int k;
			for (int k2 = 0; k2 < St_size; k2++)	{

				k = St[k2];
				delta_f_select_dense_s[obj_Idx][k2] = delta_f_dense_s[obj_Idx][k];
			}
		}

		for (int obj_Idx = 0; obj_Idx < g_Vlow_j_o_dense.size(); obj_Idx ++)
		{
			delta_f_dense_o[obj_Idx] = tempDeltaf_11[obj_Idx] + tempDeltaf_21[obj_Idx] + tempDeltaf_31[obj_Idx];

			delta_f_select_dense_o[obj_Idx].resize(St_size);
			delta_f_select_dense_o[obj_Idx].setZero();

			int k;
			for (int k2 = 0; k2 < St_size; k2++)	{

				k = St[k2];
				delta_f_select_dense_o[obj_Idx][k2] = delta_f_dense_o[obj_Idx][k];
			}
		}

	}

	return (tempDeltaf);

}

// Prepares the column of a new aperture for the sampled voxels: dose per unit intensity
// (RMAX2 * nbFrac * voxel effect) and its rows in the overdose and underdose matrices
// (underdose with negative sign).
void BCG::prepareApertureColumn(Aperture & newAperture)
{

	newAperture_A_Con_VupNorm_j_2_dense.setZero();
	newAperture_A_Con_VupTum_j_2_dense.setZero();
	newAperture_A_Con_Vlow_j_2_dense.setZero();
	newAperture_A_Con_Z_j_2_dense.setZero();


	newAperture_A_Con_Z_j_2_dense =  RMAX2 * nbFrac * newAperture.get_tsVoxelEffect_dense();

	int idx;
	for (int i = 0; i < voxelInvolved_vTum_Z_dense.size(); i++)
	{
		idx = voxelInvolved_vTum_Z_dense(i);
		newAperture_A_Con_VupTum_j_2_dense(i) =  newAperture_A_Con_Z_j_2_dense(idx);
	}

	for (int i = 0; i < voxelInvolved_vNor_Z_dense.size(); i++)
	{
		idx = voxelInvolved_vNor_Z_dense(i);
		newAperture_A_Con_VupNorm_j_2_dense(i) =  newAperture_A_Con_Z_j_2_dense(idx);
	}

	newAperture_A_Con_Vlow_j_2_dense = (-1) * newAperture_A_Con_VupTum_j_2_dense;

}

// Prepares the column of a new aperture for all evaluation voxels (A_Con_Z_j_Total).
void BCG::prepareApertureColumn_allVoxels(Aperture & newAperture)
{

	newAperture_A_Con_Z_j_2_Total.setZero();

	SpDoubleVec tempDoubleVec =  RMAX2 * nbFrac * newAperture.get_itsVoxelEffect();

	int voxIdx, aggIdx;
	for (SpIntVec::InnerIterator it(voxelRepresentative_Int_j); it; ++it)	{

		voxIdx = it.index();
		aggIdx = it.value() - 1;

		if (itscaseIdx == 6 && aggIdx < 0)
			continue;

		newAperture_A_Con_Z_j_2_Total.coeffRef(aggIdx) = tempDoubleVec.coeffRef(voxIdx);

	}

	newAperture_A_Con_Z_j_2_Total.prune(0.0);

}

// Pricing duals: for each sampled voxel, the derivative of the scalarised objective w.r.t. its
// dose (g .* violation, underdose with negative sign) times RMAX2 * nbFrac; in PCG mode also
// per structure (_s).
void BCG::computePricingDuals( DualValues & dualValues )
{

	double t1, t2, tTotal;
	int objidx;

	ColVector_double	temp1, temp2, temp3, temp4;
	int					voxelIdx;

	double minvalue;
	int 	minindex;
	int mini;

	temp2 = mpVuPTum_dense.cwiseProduct(g_VupTum_j_dense);
	temp3 = (-1) * mpVlow_dense;
	temp3 = temp3.cwiseProduct(g_Vlow_j_dense);

	temp4 = temp2 + temp3;

	temp1 = mpVuPNorm_dense.cwiseProduct(g_VupNorm_j_dense);

	ColVector_double	temp5(voxelOriginRepresentative_Int_j.nonZeros());
	temp5.setZero();

	int denseIdx;

	for (int i = 0; i < temp4.size(); i++)	{

		denseIdx = voxelInvolved_vTum_Z_dense(i);
		temp5[denseIdx] = (RMAX2 * nbFrac * temp4[i]);

		if (temp5[denseIdx] < minvalue)
		{
			minvalue = temp5[denseIdx];
			minindex = denseIdx;
			mini = i;
		}

	}

	for (int i = 0; i < temp1.size(); i++)	{

		denseIdx = voxelInvolved_vNor_Z_dense(i);
		temp5[denseIdx] += (RMAX2 * nbFrac * temp1[i]);
		if (temp5[denseIdx] < minvalue)
		{
			minvalue = temp5[denseIdx];
			minindex = denseIdx;
			mini = i;
		}

	}

	dualValues.set_voxelDuals_dense(temp5);

	if (myData.get_parameter().get_flag_ParetoSurface() == 1)
	{
		dualValues.resize_voxelDuals_dense_s(nbT);

		for (int objidx2 = 0; objidx2 < itsActStructObj.size(); objidx2++)
		{
			objidx = itsActStructObj[objidx2];

			temp1.setZero();
			temp2.setZero();
			temp3.setZero();
			temp4.setZero();

			temp2 = mpVuPTum_dense.cwiseProduct(g_VupTum_j_s_dense[objidx]);
			temp3 = (-1) * mpVlow_dense;
			temp3 = temp3.cwiseProduct(g_Vlow_j_s_dense[objidx]);

			temp4 = temp2 + temp3;

			temp1 = mpVuPNorm_dense.cwiseProduct(g_VupNorm_j_s_dense[objidx]);

			temp5.setZero();

			for (int i = 0; i < temp4.size(); i++)	{

				denseIdx = voxelInvolved_vTum_Z_dense(i);
				temp5[denseIdx] = (RMAX2 * nbFrac * temp4[i]);
			}

			for (int i = 0; i < temp1.size(); i++)	{

				denseIdx = voxelInvolved_vNor_Z_dense(i);
				temp5[denseIdx] += (RMAX2 * nbFrac * temp1[i]);
			}

			dualValues.set_voxelDuals_dense_s(objidx, temp5);

		}
	}
}

// Scalarised objective (weighted sum of squared violations) at x; does not change the stored
// violations.
double BCG::evaluateObjective(ColVector_double x)
{
	ColVector_double x1 = x;
	ColVector_double x2 = x;
	ColVector_double x3 = x;

	double objective1 = 0;
	double objective2 = 0;
	double objective3 = 0;

	omp_set_num_threads(3);
	#pragma omp parallel sections
	{
        #pragma omp section
		{
			ColVector_double vuPNorm;
			vuPNorm.noalias() = A_Con_VupNorm_j_dense * x1  - b_Con_VupNorm_j_dense;
			ColVector_double vuPNorm2;
			vuPNorm2 = vuPNorm.cwiseAbs2();
			objective1 = f_VupNorm_j_dense.transpose() * vuPNorm2;
		}

        #pragma omp section
		{
			ColVector_double vuPTum;
			vuPTum.noalias() = A_Con_VupTum_j_dense * x2  - b_Con_VupTum_j_dense;
			vuPTum = vuPTum.unaryExpr(&PosExp);

			ColVector_double vuPTum2;
			vuPTum2 = vuPTum.cwiseAbs2();

			objective2 = f_VupTum_j_dense.transpose() * vuPTum2;
		}

        #pragma omp section
		{
			ColVector_double vlow;
			vlow.noalias() = b_Con_Vlow_j_dense + A_Con_Vlow_j_dense * x3;
			vlow = vlow.unaryExpr(&PosExp);

			ColVector_double vlow2;
			vlow2 = vlow.cwiseAbs2();

			objective3 = f_Vlow_j_dense.transpose() * vlow2;
		}
	}

	return (objective1 + objective2 + objective3);
}

// Objective at x_dense: recomputes and stores the violations and rebuilds S_t. With
// flag_calcul_obj returns the scalarised objective, otherwise -1; with flag_calcul_MO also sets
// the per-structure and per-objective values mpObj_s / mpObj_o (otherwise -1).
double BCG::updateViolationsAndObjective(ColVector_double x_dense, bool flag_calcul_obj ,  bool flag_calcul_MO )
{
	double 		t1, t2, tTotal;	// to calculate local times

	double 		objective;

	double tempSpDoubleVec1, tempSpDoubleVec2, tempSpDoubleVec3;
	ColVector_double tempSpDoubleVec4, tempSpDoubleVec5, tempSpDoubleVec6;

	bool  flag_calcul_obj1, flag_calcul_obj2, flag_calcul_obj3;
	flag_calcul_obj1 = flag_calcul_obj;
	flag_calcul_obj2 = flag_calcul_obj;
	flag_calcul_obj3 = flag_calcul_obj;

	bool	flag_calcul_MO1, flag_calcul_MO2, flag_calcul_MO3;
	flag_calcul_MO1 = flag_calcul_MO;
	flag_calcul_MO2 = flag_calcul_MO;
	flag_calcul_MO3 = flag_calcul_MO;

	int nbp1 = mpObj_s.size();
	int nbp2 = nbp1;
	int nbp3 = nbp1;

	int nbp4 = mpObj_o.size();
	int nbp5 = nbp4;
	int nbp6 = nbp4;

	int objidx, objidx2;

	vector < double > objective2_normal_p (nbp1);
	vector < double > objective2_TumorUp_p (nbp2);
	vector < double > objective2_TumorLow_p (nbp3);

	vector < double > objective3_normal_p (nbp4);
	vector < double > objective3_TumorUp_p (nbp5);
	vector < double > objective3_TumorLow_p (nbp6);

	St.clear();

	// active set S_t: columns with positive intensity; reset the column bounds
	for (int k = 0; k < mpPoolApertures.size(); k++)	{

		if (gamma[k].getV1() > 0)
		{
			St.push_back(k);
		}

		gamma[k].setV2 (0); // lower bound
		gamma[k].setV3 (RMAX); // upper bound

	}
	int St_size = St.size();

	mpGamma_select_dense.resize(St_size);

	for (int k2 = 0; k2 < St_size; k2++)	{

		int k = St[k2];

		mpGamma_select_dense[k2] = gamma[k].getV1();

	}

	ColVector_double mpGamma_dense1 = x_dense;
	ColVector_double mpGamma_dense2 = x_dense;
	ColVector_double mpGamma_dense3 = x_dense;

	omp_set_num_threads(3);

	#pragma omp parallel sections
	{
        #pragma omp section
		{

			mpVuPNorm_dense.noalias() = A_Con_VupNorm_j_dense * mpGamma_dense1  - b_Con_VupNorm_j_dense;

			if ( flag_calcul_obj1 == 1)
			{
				ColVector_double vuPNorm_dense( mpVuPNorm_dense.size() );

				vuPNorm_dense = mpVuPNorm_dense.cwiseProduct(mpVuPNorm_dense);
				tempSpDoubleVec1 = f_VupNorm_j_dense.transpose() * vuPNorm_dense;

				if (flag_calcul_MO1 == 1)
				{
					for (int p1 = 0 ; p1 < nbp1 ; p1++)
					{

						objective2_normal_p[p1] = f_VupNorm_j_s_dense[p1].transpose() * vuPNorm_dense;
					}

					for (int p1 = 0 ; p1 < nbp4 ; p1++)
					{

						objective3_normal_p[p1] = f_VupNorm_j_o_dense[p1].transpose() * vuPNorm_dense;
					}

				}
			}

		}

        #pragma omp section
		{

			mpVuPTum_dense.noalias() = A_Con_VupTum_j_dense * mpGamma_dense2  - b_Con_VupTum_j_dense;
			mpVuPTum_dense = mpVuPTum_dense.unaryExpr(&PosExp);

			if ( flag_calcul_obj2 == 1)
			{
				ColVector_double vuPTum_dense (mpVuPTum_dense.size()) ;// (nbTotalVox2);

				vuPTum_dense = mpVuPTum_dense.cwiseProduct(mpVuPTum_dense);
				tempSpDoubleVec2 = f_VupTum_j_dense.transpose() * vuPTum_dense;

				if (flag_calcul_MO2 == 1)
				{
					for (int p2 = 0 ; p2 < nbp2 ; p2++)
					{

						objective2_TumorUp_p[p2] = f_VupTum_j_s_dense[p2].transpose() * vuPTum_dense;
					}
					for (int p2 = 0 ; p2 < nbp5 ; p2++)
					{

						objective3_TumorUp_p[p2] = f_VupTum_j_o_dense[p2].transpose() * vuPTum_dense;
					}
				}
			}

		}

        #pragma omp section
		{

			mpVlow_dense.noalias() = b_Con_Vlow_j_dense + A_Con_Vlow_j_dense * mpGamma_dense3;

			mpVlow_dense = mpVlow_dense.unaryExpr(&PosExp);

			if ( flag_calcul_obj3 == 1)
			{
				ColVector_double	vlow_dense ( mpVlow_dense.size() ) ;
				vlow_dense = mpVlow_dense.cwiseProduct(mpVlow_dense);

				tempSpDoubleVec3 = f_Vlow_j_dense.transpose() * vlow_dense;

				if (flag_calcul_MO3 == 1)
				{
					for (int p3 = 0 ; p3 < nbp3 ; p3++)
					{

						objective2_TumorLow_p[p3] = f_Vlow_j_s_dense[p3].transpose() * vlow_dense;
					}
					for (int p3 = 0 ; p3 < nbp6 ; p3++)
					{

						objective3_TumorLow_p[p3] = f_Vlow_j_o_dense[p3].transpose() * vlow_dense;
					}

				}
			}

		}
	}

	if ( flag_calcul_obj == 1)
	{

		objective = tempSpDoubleVec1 + tempSpDoubleVec2 + tempSpDoubleVec3;

		if (flag_calcul_MO == 1)
		{
			std:fill(mpObj_o.begin(), mpObj_o.end(), 0);

			for (int p = 0; p < mpObj_s.size(); p++)
			{
				mpObj_s[p] = objective2_normal_p[p] + objective2_TumorUp_p[p] + objective2_TumorLow_p[p];

			}

			for (int p = 0; p < mpObj_o.size(); p++)
			{
				mpObj_o[p] = objective3_normal_p[p] + objective3_TumorUp_p[p] + objective3_TumorLow_p[p];

			}

		}
		else
		{
			for (int p = 0; p < mpObj_s.size(); p++)
			{
				mpObj_s[p] = -1;
			}
			for (int p = 0; p < mpObj_o.size(); p++)
			{
				mpObj_o[p] = -1;
			}

		}

	}
	else{
		objective = (-1);
		for (int p = 0; p < mpObj_s.size(); p++)
		{
			mpObj_s[p] = -1;
		}
		for (int p = 0; p < mpObj_o.size(); p++)
		{
			mpObj_o[p] = -1;
		}
	}

	return objective;

}

// Line search on lambda * x1 + (1 - lambda) * x2: recursive bisection on the sign of the
// directional derivative (lineSearchDerivative) between lambda_low and lambda_up, started at
// `lambda`, until |derivative| < tolerance. Returns lambda.
double BCG::lineSearchBisection(ColVector_double x1_dense, ColVector_double x2_dense, double value_x1, double lambda, double tolerance, int & nb_LS_iter, double f_parent, ColVector_double & zx1_Normal_dense, ColVector_double & zx2_Normal_dense, ColVector_double & zx1_Tumor_dense, ColVector_double & zx2_Tumor_dense)
{

	double total = 0;
	double final_lambda;
	double newLambda;

	double t1, t2, tTotal;

	total = lineSearchDerivative (lambda, zx1_Normal_dense, zx2_Normal_dense, zx1_Tumor_dense, zx2_Tumor_dense);

	if (std::abs(total) < tolerance )
	{
		return lambda;
	}
	else if ((value_x1 * total) < 0)
	{
		newLambda = lambda + ((lambda_up - lambda) / 2);
		lambda_low = lambda;
	}
	else if ((value_x1 * total) > 0)
	{
		newLambda = lambda - ((lambda - lambda_low) / 2);
		lambda_up = lambda;
	}

	nb_LS_iter++;
	final_lambda =lineSearchBisection( x1_dense, x2_dense, value_x1, newLambda , tolerance, nb_LS_iter, f_parent,
					zx1_Normal_dense, zx2_Normal_dense, zx1_Tumor_dense, zx2_Tumor_dense);

	return final_lambda;
}

// Directional derivative of the objective along x1 - x2 at lambda * x1 + (1 - lambda) * x2,
// from the doses z(x1), z(x2) and the vectors g_*_10 = g .* (z(x1) - z(x2)).
double BCG::lineSearchDerivative(double lambda, ColVector_double & zx1_Normal_dense, ColVector_double & zx2_Normal_dense, ColVector_double & zx1_Tumor_dense, ColVector_double & zx2_Tumor_dense)
{

	double temp11, temp12, temp13;
	double t1, t2, tTotal;
	double lambda1, lambda2, lambda3;

	ColVector_double zx1_Tumor2_dense = zx1_Tumor_dense;
	ColVector_double zx2_Tumor2_dense = zx2_Tumor_dense;

	lambda1 = lambda;
	lambda2 = lambda;
	lambda3 = lambda;

	omp_set_num_threads(3);

	#pragma omp parallel sections
	{
        #pragma omp section
		{
			ColVector_double vupNormal_dense;
			vupNormal_dense = lambda1 * zx1_Normal_dense + (1 - lambda1) * zx2_Normal_dense - b_Con_VupNorm_j_dense;

			temp11 = g_VupNorm_10_j_dense.transpose() * vupNormal_dense;

		}

        #pragma omp section
		{
			ColVector_double vupTum_dense;
			vupTum_dense = lambda2 * zx1_Tumor_dense + (1 - lambda2) * zx2_Tumor_dense - b_Con_VupTum_j_dense;
			vupTum_dense = vupTum_dense.unaryExpr(&PosExp);

			temp12 = g_VupTum_10_j_dense.transpose() * vupTum_dense;

		}

        #pragma omp section
		{
			ColVector_double vlow_dense;

			vlow_dense = b_Con_Vlow_j_dense - lambda3 * zx1_Tumor2_dense - (1 - lambda3) * zx2_Tumor2_dense;
			vlow_dense = vlow_dense.unaryExpr(&PosExp);

			temp13 = g_Vlow_10_j_dense.transpose() * vlow_dense;

		}
	}

	return (temp11 + temp12 + temp13);

}

// Dose of every evaluation voxel for the current x (A_Con_Z_j_Total * x), written to
// voxelDose_Z.
void BCG::computeDoseAllVoxels (SpDoubleVec & voxelDose_Z)
{
	int voxelIdx, voxelInCons;

	voxelDose_Z.setZero();

	SpDoubleVec temp (A_Con_Z_j_Total.cols());

	for (int i = 0; i < temp.size(); i++)
	{
		temp.coeffRef(i) = mpGamma_dense.coeffRef(i);
	}

	SpDoubleVec Z;
	Z = A_Con_Z_j_Total * temp;

	for (SpIntVec::InnerIterator it(voxelRepresentative_Int_j); it; ++it)	{

		voxelIdx = it.index();
		voxelInCons = it.value();

		if ( itscaseIdx == 6 && (voxelInCons - 1) < 0 )
			continue;

		voxelDose_Z.coeffRef(voxelIdx) = Z.coeffRef(voxelInCons - 1);
	}

}

// Algorithm 3 counterpart of computeDoseAllVoxels (dose expressions evaluated by CPLEX).
#ifdef PCG_WITH_CPLEX
void BCG::computeDoseAllVoxels_CPLEX(SpDoubleVec & voxelDose_Z)
{
	int voxelIdx, voxelInCons;

	voxelDose_Z.setZero();

	for (SpIntVec::InnerIterator it(voxelRepresentative_Int_j); it; ++it)	{

		voxelIdx = it.index();
		voxelInCons = int(it.value());

		if ( voxelInCons == 0)
			continue;

		voxelDose_Z.coeffRef(voxelIdx) = cplex.getValue(cmp_exp_Z_j_Total[voxelInCons - 1]);
	}
}
#endif // PCG_WITH_CPLEX

// Algorithm 3: reads the column intensities into x and the constraint duals into the pricing
// duals of dualValues; optionally writes them to a file.
#ifdef PCG_WITH_CPLEX
void  BCG::print_results_MOCG_CPLEX(DualValues & dualValues1, bool dualGetFlag)
{
	char 	logname[500];
	int		voxelIdx;
	int		denseIdx;
	int 	aggIdx;
	int 	idNormal;
	int  	idTumor;
	int 	tissueIdx;
	double 	tempDouble, tempDouble2;
	std::vector < int >  clusters;
	int nbVox;
	int voxelIdx2;

	ColVector_double temp5(dualValues1.get_voxelDuals_dense_size());
	temp5.setZero();

	dualValues1.setZero_voxelDuals();

	if (itsPrintResultsFalag == 1 )	{

		snprintf(logname, sizeof(logname), "%s/mpResults//Instance_%d_%f_%f_%f_%f_%f_%f_%f_%f_mpResults_%d.txt", pcgResultsDir(),argum_series, argum1, argum2, argum3, algorithmId, argum5, argum6 ,argum7, argum8, itsRun);
		ofstream resultsfile(logname);

		if ( resultsfile.is_open() )
		{
		resultsfile << "Solution status: " << cplex.getStatus() << endl;
		resultsfile << "objective function:" << cplex.getObjValue() << endl;
		resultsfile << "CPLEX time:" << cplex.getTime() << endl;

		// aperture intensities
		resultsfile << endl<< "Gamma :"  <<  endl;
		for (int k = 0; k < cmpGamma.getSize(); k ++)	{

			tempDouble = cplex.getValue(cmpGamma[k]);
			mpPoolApertures[k].set_itsIntensity(tempDouble);
			mpGamma.coeffRef(k) = tempDouble;
			mpGamma_dense.coeffRef(k) = tempDouble;
			gamma[k].setV1(tempDouble);

			if ( itsPrintResultsFalag == 1 )
				resultsfile << "\t" <<"Gamma_"<< k << ")  " << mpPoolApertures[k].get_itsIntensity() << "\n";

			std::cout << "\t" << "Gamma_" << k << ")  " << mpPoolApertures[k].get_itsIntensity() << "\n";

		}
		resultsfile << endl;

		if ( dualGetFlag == 1 )  {
			resultsfile << endl << "Dual results"  <<  endl;

			dualValues1.setZero_voxelDuals();

			resultsfile << endl << "Voxel dual results"  <<  endl;
			resultsfile << endl << "voxelInvolved_vUpNorCon_CPLEX size = " << voxelInvolved_vUpNorCon_CPLEX.size()
						<< "\t  voxelInvolved_vUpNorCon_CPLEX nnz = " << voxelInvolved_vUpNorCon_CPLEX.nonZeros()
						<<  endl;

			// normal voxels duals
			for (SpDoubleVec::InnerIterator it(voxelInvolved_vUpNorCon_CPLEX); it; ++it)	{

				if (it.value() == 0)
					continue;

				voxelIdx = it.index();
				denseIdx = int(it.value()) - 1;

				aggIdx = voxelInvolved_vZCon_CPLEX.coeffRef(voxelIdx) - 1;

				idNormal = myData.get_voxelInTissue(voxelIdx).get_itsNormalTissue();
				tissueIdx = myData.get_tissue(idNormal).get_itsIndex();

				tempDouble = cplex.getDual(cmp_Con_VupNorm_j[denseIdx]);
				tempDouble2 = cplex.getValue(cmpVuPNorm[denseIdx]);

				temp5[aggIdx] += (-tempDouble);

				resultsfile << "voxelIdx = " << voxelIdx << "\t denseIdx = " << denseIdx
							<< "\t tissueIdx = " << tissueIdx
							<< " : "  << "Normal  : \t vup = " << tempDouble2
							<< "\t f_VupNorm_j_dense_CPLEX = " << f_VupNorm_j_dense_CPLEX[denseIdx]
							<< "\t dual = " << tempDouble
							<< "\t entered dual = " << (-tempDouble)
							<< "\t aggIdx =" << aggIdx
							<< "\t temp5[aggIdx] = " << temp5[aggIdx]
							<< "\n";

			}

			resultsfile << endl << "voxelInvolved_vUpTumCon_CPLEX size = " << voxelInvolved_vUpTumCon_CPLEX.size()
						<< "\t  voxelInvolved_vUpTumCon_CPLEX nnz = " << voxelInvolved_vUpTumCon_CPLEX.nonZeros()
						<<  endl;

			// Tumor voxels duals (VupTumor)
			for (SpDoubleVec::InnerIterator it(voxelInvolved_vUpTumCon_CPLEX); it; ++it)	{

				if (it.value() == 0)
					continue;

				voxelIdx = it.index();
				denseIdx = int(it.value()) - 1;

				aggIdx = voxelInvolved_vZCon_CPLEX.coeffRef(voxelIdx) - 1;

				idTumor = myData.get_voxelInTissue(voxelIdx).get_itsTumorTissue();
				tissueIdx = myData.get_tissue(idTumor).get_itsIndex();

				tempDouble = cplex.getDual(cmp_Con_VupTum_j[denseIdx]);
				tempDouble2 = cplex.getValue(cmpVuPTum[denseIdx]);
				temp5[aggIdx] += (- tempDouble);

				resultsfile << "voxelIdx = " << voxelIdx << "\t denseIdx = " << denseIdx
							<< "\t tissueIdx = " << tissueIdx
							<< " : "  << "Tumor   : \t vupTumor = " << tempDouble2
							<< "\t f_VupTum_j_dense_CPLEX = " << f_VupTum_j_dense_CPLEX[denseIdx]
							<< "\t dual = " << tempDouble
							<< "\t entered dual = " << (-tempDouble)
							<< "\t aggIdx =" << aggIdx
							<< "\t temp5[aggIdx] = " << temp5[aggIdx]
							<< "\n";

			}

			resultsfile << endl << "voxelInvolved_vLowCon_CPLEX size = " << voxelInvolved_vLowCon_CPLEX.size()
						<< "\t  voxelInvolved_vLowCon_CPLEX nnz = " << voxelInvolved_vLowCon_CPLEX.nonZeros()
						<<  endl;

			// tumor voxels duals
			for (SpDoubleVec::InnerIterator it(voxelInvolved_vLowCon_CPLEX); it; ++it)	{

				if (it.value() == 0)
					continue;

				voxelIdx = it.index();
				denseIdx = int(it.value()) - 1;
				aggIdx = voxelInvolved_vZCon_CPLEX.coeffRef(voxelIdx) - 1;

				idTumor = myData.get_voxelInTissue(voxelIdx).get_itsTumorTissue();
				tissueIdx = myData.get_tissue(idTumor).get_itsIndex();

				tempDouble = cplex.getDual(cmp_Con_Vlow_j[denseIdx]);
				tempDouble2 = cplex.getValue(cmpVlow[denseIdx]);

				temp5[aggIdx] += (tempDouble);

				resultsfile << "voxelIdx = " << voxelIdx << "\t denseIdx = " << denseIdx
							<< "\t tissueIdx = " << tissueIdx
							<< " : "  << "Tumor   : \t vLowTumor = " << tempDouble2
							<< "\t f_Vlow_j_dense_CPLEX = " << f_Vlow_j_dense_CPLEX[denseIdx]
							<< "\t dual = " << tempDouble
							<< "\t entered dual = " << (-tempDouble)
							<< "\t aggIdx =" << aggIdx
							<< "\t temp5[aggIdx] = " << temp5[aggIdx]
							<< "\n";

			}
		}

		resultsfile << "temp5 size = " << temp5.size() << "\t temp5 nnz = " << temp5.nonZeros()
			<< "\n";
		}
	}
	else 	{

		// aperture intensities
		for (int k = 0; k < cmpGamma.getSize(); k ++)	{

			tempDouble = cplex.getValue(cmpGamma[k]);
			mpPoolApertures[k].set_itsIntensity(tempDouble);
			mpGamma.coeffRef(k) = tempDouble;
			mpGamma_dense.coeffRef(k) = tempDouble;
			gamma[k].setV1(tempDouble);

			std::cout << "\t" << "Gamma_" << k << ")  " << mpPoolApertures[k].get_itsIntensity() << "\n";

		}

		if ( dualGetFlag == 1 )  {

			dualValues1.setZero_voxelDuals();

			// normal voxels duals
			for (SpDoubleVec::InnerIterator it(voxelInvolved_vUpNorCon_CPLEX); it; ++it)	{

				if (it.value() == 0)
					continue;

				voxelIdx = it.index();
				denseIdx = int(it.value()) - 1;

				aggIdx = voxelInvolved_vZCon_CPLEX.coeffRef(voxelIdx) - 1;

				idNormal = myData.get_voxelInTissue(voxelIdx).get_itsNormalTissue();
				tissueIdx = myData.get_tissue(idNormal).get_itsIndex();

				tempDouble = cplex.getDual(cmp_Con_VupNorm_j[denseIdx]);
				tempDouble2 = cplex.getValue(cmpVuPNorm[denseIdx]);

				temp5[aggIdx] += (-tempDouble);

			}

			// Tumor voxels duals (VupTumor)
			for (SpDoubleVec::InnerIterator it(voxelInvolved_vUpTumCon_CPLEX); it; ++it)	{

				if (it.value() == 0)
					continue;

				voxelIdx = it.index();
				denseIdx = int(it.value()) - 1;

				aggIdx = voxelInvolved_vZCon_CPLEX.coeffRef(voxelIdx) - 1;

				idTumor = myData.get_voxelInTissue(voxelIdx).get_itsTumorTissue();
				tissueIdx = myData.get_tissue(idTumor).get_itsIndex();

				tempDouble = cplex.getDual(cmp_Con_VupTum_j[denseIdx]);
				tempDouble2 = cplex.getValue(cmpVuPTum[denseIdx]);
				temp5[aggIdx] += (- tempDouble);

			}

			// tumor voxels duals
			for (SpDoubleVec::InnerIterator it(voxelInvolved_vLowCon_CPLEX); it; ++it)	{

				if (it.value() == 0)
					continue;

				voxelIdx = it.index();
				denseIdx = int(it.value()) - 1;
				aggIdx = voxelInvolved_vZCon_CPLEX.coeffRef(voxelIdx) - 1;

				idTumor = myData.get_voxelInTissue(voxelIdx).get_itsTumorTissue();
				tissueIdx = myData.get_tissue(idTumor).get_itsIndex();

				tempDouble = cplex.getDual(cmp_Con_Vlow_j[denseIdx]);
				tempDouble2 = cplex.getValue(cmpVlow[denseIdx]);

				temp5[aggIdx] += (tempDouble);

			}
		}

	}

	voxelInvolved_vZCon_CPLEX.prune(0.0);

	dualValues1.set_voxelDuals_dense(temp5);

}
#endif // PCG_WITH_CPLEX

// Voxel sampling (Appendix F): for each structure with sampling rate r > 0, draws
// ceil(r * #voxels) voxels (selectKItems), each a cluster of its own. Non-sampled voxels of
// structures with DVH criteria are attached to the last cluster created, so that DVHs can be
// evaluated on all voxels.
void BCG::sampleVoxels()
{
	double tissue_initialAggregRate;
	int voxIdx; 	// voxel index
	int i;    		// tissue index
	int j;	  		// voxel index in tissue
	double r; 		// random in (0, 1)
	int k;

	int sumNbVoxTiss = 0;
	int sumNbVoxRepTiss = 0;
	int sumNbVoxRep = 0;
	int sumNbVox = 0;

	// fixed seed (the sample itself is drawn by selectKItems)
	srand (1);

	vector <Tissue> tissues = myData.get_tissues();
	std::sort(tissues.begin(), tissues.end());
	// structures in sorted order; those with sampling rate <= 0 are skipped
	for (vector<Tissue>::iterator itTissue = tissues.begin(); itTissue != tissues.end(); ++itTissue)	{

		sumNbVoxTiss = 0;
		sumNbVoxRepTiss = 0;
		i = itTissue -> get_itsIndex();
		std::cout << i << "\t" << itTissue -> get_itsName() <<std::endl;

		tissue_initialAggregRate = itTissue -> get_itsPercentage();

		if (tissue_initialAggregRate <= 0)
			continue;

		vector <Voxel> & tissueVoxels = itTissue -> get_itsVoxel();
		std::cout << "tiss nb voxels = " << tissueVoxels.size() << std::endl;
		std::cout << "tissue_initialAggregRate = " << tissue_initialAggregRate << std::endl;

		// k = ceil(rate * #voxels) sampled voxels
		k = std::ceil(tissue_initialAggregRate * tissueVoxels.size());

		ColVector_int selectedVoxels (k);
		selectKItems(tissueVoxels.size(), k , selectedVoxels);

		int temInt;
		int firstVoxel = -1;

		for (int idx = 0; idx < selectedVoxels.size(); idx++)
		{
			voxIdx = tissueVoxels[selectedVoxels[0]].get_VoxelIndex() - 1;

			if (voxelRepresentative_Int_j.coeffRef(voxIdx) <= 0 )
			{
				voxelAgg.push_back( VoxelAggregate(voxelAgg.size() + 1, voxIdx, myData.get_GrandDoseDepos_maxCol(), i ) );

				// the output are from 1,2,...
				voxelOriginRepresentative_Int_j.coeffRef(voxIdx) = voxelAgg.size();
				voxelOriginRepresentative_Bool_j.coeffRef(voxIdx) = 1;

				sumNbVoxTiss++;

				voxelAgg[voxelAgg.size()-1].add_VoxelIndex(voxIdx);
				voxelAgg[voxelAgg.size()-1].add_itsDisAvg(999999999);
				voxelRepresentative_Int_j.coeffRef(voxIdx) = voxelAgg.size();

				myData.get_voxelInTissue(voxIdx).add_itsAggGroups(voxelAgg.size());
				myData.get_voxelInTissue(voxIdx).add_its_Dist_to_Avg(999999999);

				firstVoxel  = voxIdx;

				break;
			}
			else
			{
				temInt = selectedVoxels[0];

				if (idx < (selectedVoxels.size() - 1) )
					selectedVoxels[0] = selectedVoxels[idx+1];
				else
				{
					break;
				}
				selectedVoxels[idx+1] = temInt;
			}
		}

		if ( firstVoxel >= 0)
		{

			ColVector_int selectedVoxels2 (tissueVoxels.size());
			selectedVoxels2.setZero();

			for (int idx = 1; idx < selectedVoxels.size(); idx++)
			{
				selectedVoxels2[selectedVoxels[idx]] = 1;
			}

			for (vector<Voxel>::iterator itVoxel = tissueVoxels.begin(); itVoxel != tissueVoxels.end(); ++itVoxel)	{

				j =  itVoxel - tissueVoxels.begin();
				voxIdx = itVoxel -> get_VoxelIndex() - 1;

				if (voxIdx == firstVoxel)
					continue;

				if (selectedVoxels2[j] == 1)	{

					// Add the current voxel to aggregated voxels
					// It is important that groups are considered from 1 , 2, ....

					if (voxelRepresentative_Int_j.coeffRef(voxIdx) > 0)
					{
						sumNbVoxRepTiss++;
						continue;
					}
					else
					{
						voxelAgg.push_back( VoxelAggregate(voxelAgg.size() + 1, voxIdx, myData.get_GrandDoseDepos_maxCol(), i ) );

						// the output are from 1,2,...
						voxelOriginRepresentative_Int_j.coeffRef(voxIdx) = voxelAgg.size();
						voxelOriginRepresentative_Bool_j.coeffRef(voxIdx) = 1;

						sumNbVoxTiss++;
					}
				} // end if

				if ((itTissue -> get_nbDVH() > 0 || selectedVoxels2[j] == 1 ) &&
						(voxelRepresentative_Int_j.coeffRef(voxIdx) <= 0))
				{
					voxelAgg[voxelAgg.size()-1].add_VoxelIndex(voxIdx);
					voxelAgg[voxelAgg.size()-1].add_itsDisAvg(999999999);
					voxelRepresentative_Int_j.coeffRef(voxIdx) = voxelAgg.size();

					myData.get_voxelInTissue(voxIdx).add_itsAggGroups(voxelAgg.size());
					myData.get_voxelInTissue(voxIdx).add_its_Dist_to_Avg(999999999);

				}

			}  // end for voxels
		}

		sumNbVox += sumNbVoxTiss;
		sumNbVoxRep += sumNbVoxRepTiss ;

		std::cout << "sumNbVoxTiss = " << sumNbVoxTiss << std::endl;
		std::cout << "sumNbVoxRepTiss = " << sumNbVoxRepTiss << std::endl;
		std::cout << "sumNbVox = " << sumNbVox << std::endl;
		std::cout << "sumNbVoxRep = " << sumNbVoxRep << std::endl;

	}  // end for tissues

	std::cout << "final sumNbVox = " << sumNbVox << std::endl;
	std::cout << "final sumNbVoxRep = " << sumNbVoxRep << std::endl;

	std::cout << "voxelAgg size = " << voxelAgg.size() << std::endl;
	std::cout << "voxelOriginRepresentative_Int_j nnz = " << voxelOriginRepresentative_Int_j.nonZeros() << std::endl;
	std::cout << "voxelRepresentative_Int_j nnz = " << voxelRepresentative_Int_j.nonZeros() << std::endl;

}

void BCG::selectKItems(int n, int k, ColVector_int & reservoir)
{
	/* Reservoir sampling: choose k of the indices 0..n-1 uniformly at random.
	   The generator is re-seeded with 1 at every call, exactly as the original
	   srand(1); rand() code, and reproduces glibc's rand() sequence on every
	   platform (see GlibcRand.h). */
	GlibcRand rng(1);
	int i;
	for (i = 0; i < k; i++)
		reservoir[i] = i;
	for (; i < n; i++) {
		int j = rng() % (i + 1);
		if (j < k)
			reservoir[j] = i;
	}
}

// Mean dose-influence row of a cluster and squared distance of each member to it.
void BCG::calcul_Agg_Average(VoxelAggregate * pCluster, DoseMatrixRoWMajor * mat)
{
	vector < int > voxels;
	int voxelIdx;
	double dist ;

	/* voxels in the cluster */
	voxels = pCluster -> get_itsVoxels();

	/* if the cluster has only one member it does not need any calculation and mean is
	exactly equal to the  voxel value */

	if (pCluster -> get_nbitsVoxels() == 1)	{

		voxelIdx = voxels[0];

		pCluster -> itsAverage = (mat -> row(voxelIdx)).transpose();
		pCluster -> set_itsDisAvg(0, 0);

		for (int i=0; i < myData.get_voxelInTissue(voxelIdx).get_nbGroups(); i++)
			if (myData.get_voxelInTissue(voxelIdx).get_itsAggGroups(i) == pCluster -> get_itsIndex() )
			{
				myData.get_voxelInTissue(voxelIdx).set_its_Dist_to_Avg(i, 0);
				break;
			}

		return;
	}

	/* calculating the mean of the cluster */
	pCluster -> itsAverage.setZero();
	for ( vector <int>::iterator it2 = voxels.begin(); it2 != voxels.end(); ++it2 )	{
		voxelIdx = *it2;
		pCluster -> itsAverage += (mat -> row(voxelIdx)).transpose();
	}
	pCluster -> itsAverage /= pCluster -> get_nbitsVoxels();

	/* calculating the distance of each voxel from the mean */
	for ( vector <int>::iterator it2 = voxels.begin(); it2 != voxels.end(); ++it2 )	{
		voxelIdx = *it2;
		dist = (pCluster -> itsAverage - (mat -> row(voxelIdx)).transpose()).squaredNorm() ; // squarednorm function is used as measure
		pCluster -> set_itsDisAvg(it2 - voxels.begin(), dist);

		for (int i=0; i < myData.get_voxelInTissue(voxelIdx).get_nbGroups(); i++)
			if (myData.get_voxelInTissue(voxelIdx).get_itsAggGroups(i) == pCluster -> get_itsIndex() )
			{
				myData.get_voxelInTissue(voxelIdx).set_its_Dist_to_Avg(i, dist);
				break;
			}
	}
}

// After sampling: computes the cluster means and distances, makes the member closest to the
// mean the representative of each cluster (calcul_cluster_leader) and writes the sample to
// the AggVoxels output file. Voxels are not moved between clusters.
void BCG::setClusterRepresentatives(DoseMatrixRoWMajor * mat, int itsNbDimVoxels[])
{
	int 	nbtransfer = 0;        	// counting # transferes totally
	int 	nbTransferIter = 0;		// counting # transferes at each iteration
	int 	index; 					// the index of the current agg cluster
	short int iterMax = 6;			// maximum iterations for the k-means algorithm
	double kmeans_tresh = 0.001;	// thetreshold to stop kmeans alg. becasue total dist is less than this value
	short int neighDeep = 1;		// the deep of our search among neighbors of voxels
	double 	lastDist; 				// for a neighbor voxel, distance from its own cluster average
	int lastGroup;					// for a neighbor voxel, its own cluster

	bool flagNormal_voxelIdxNeigh , flagTumor_voxelIdxNeigh;
	bool flagNormal_voxelIdx , flagTumor_voxelIdx;

	vector < int > voxels, voxels2;
	int 	voxelIdx, voxelIdxNeigh;
	double 	dist ;
	vector <int> coord(3);

	double	secondary_totalDist;
	double	initial_totalDist = 0;

	double t1, t2, tTotal;	// to calculate local times

	/* calculate the average of the all elements of the voxelAgg */
	for (vector <VoxelAggregate>::iterator it = voxelAgg.begin(); it != voxelAgg.end(); ++it)	{
		calcul_Agg_Average(&(*it), mat);
	}

	/* calculates the total distance of all voxels from the mean of each cluster */
	initial_totalDist = calcul_voxelAgg_Dist();

	/* determining the leader of each cluster based on the closest voxel to the mean of cluster */
	calcul_cluster_leader();

	std::cout << " before print" << std::endl;

	/* printing the final aggregation clusters */
	writeVoxelSample(9022);

	std::cout << " after print" << std::endl;

	secondary_totalDist = calcul_voxelAgg_Dist();
	std::cout << " Finally  ->  " << "\t Total dist = " << secondary_totalDist << std::endl;

}

// Sum over all clusters of the distances of the members to the cluster mean.
double BCG::calcul_voxelAgg_Dist()
{

	double dist = 0;
	vector < int > voxels;

	//iterate on all clusters
	for (vector <VoxelAggregate>::iterator it = voxelAgg.begin(); it != voxelAgg.end(); ++it)	{
		voxels = it -> get_itsVoxels();

		//iterate on all voxel members
		for ( vector <int>::iterator it2 = voxels.begin(); it2 != voxels.end(); ++it2 )	{
			dist +=  it -> get_itsDisAvg( it2 - voxels.begin() );

		}
	}

	return dist;
}

// Makes the member closest to the cluster mean the representative of each cluster.
void BCG::calcul_cluster_leader()
{
	int voxelIdx_leader;
	voxelOriginRepresentative_Int_j.setZero();
	voxelOriginRepresentative_Bool_j.setZero();

	// iterate on all clusters
	for (vector <VoxelAggregate>::iterator it = voxelAgg.begin(); it != voxelAgg.end(); ++it)	{

		// This function in VoxelAggregate determines the leader
		voxelIdx_leader = it -> determine_leader(myData);

		//register the leader
		voxelOriginRepresentative_Int_j.coeffRef(voxelIdx_leader) = it -> get_itsIndex();
		voxelOriginRepresentative_Bool_j.coeffRef(voxelIdx_leader) = 1;
	}

}

// Writes the voxel sample (clusters, representatives, members and distances) to
// Instance_..._AggVoxels_<iter>.txt; read_voxelAgg reads this format.
void BCG::writeVoxelSample(int iter)
{

	int voxelIdx;
	char logname[500];
	double temp;
	vector < int > voxels;

	std::cout << "myData.get_itscaseIdx() = "  << myData.get_itscaseIdx() << std::endl;

	snprintf(logname, sizeof(logname), "%s/Instance_%d_%f_%f_%f_%f_%f_%f_%f_%f_AggVoxels_%d.txt", pcgResultsDir(),
					argum_series, argum1, argum2, argum3, algorithmId, argum5, argum6,argum7, argum8, iter);

	std::cout << logname << std::endl;
	ofstream AggResults(logname);

    if (!AggResults.is_open()){

		std::cout << "Error: File AggResults in BCG::print_voxelAgg is not opened!";
		exit(1);
	}

	AggResults << voxelAgg.size() << std::endl;

	// iterate on all clusteres
	for (vector <VoxelAggregate>::iterator it = voxelAgg.begin(); it != voxelAgg.end(); ++it)
	{

		// cluster line: index, size, representative voxel, structure
		AggResults << it -> get_itsIndex() << "\t  " << it -> get_nbitsVoxels() << " \t "
					<< it -> get_itsOriginIndex() << "\t" << it -> get_itsOrgan()
					<< std::endl;

		voxels = it -> get_itsVoxels();
		for ( vector <int>::iterator it2 = voxels.begin(); it2 != voxels.end(); ++it2 )
		{
			AggResults << (*it2) << "\t" << it -> get_itsDisAvg( it2 - voxels.begin() ) << std::endl;
		}
	}

}

bool BCG::read_voxelAgg(const std::string & folder_name)
{
	/* Read a stored voxel sample (one representative voxel per cluster).
	   The paper runs used the files below, created by sampleVoxels()
	   on Compute Canada; they are not part of the CORT dataset. If the file
	   is absent the caller generates the sample instead (same algorithm). */
	int 	index, nbVox, originIndex, organ;
	int 	vox;
	int 	nbAgg;
	double 	dist;
	std::string file_name_agg(folder_name);
	if (myData.get_itscaseIdx() == 5)
		file_name_agg.append("/Instance_prostate_AggregatedVoxels_100100_6_30000.txt");
	else
		file_name_agg.append("/Instance_HN_AggregatedVoxels_100100_015Ext2.txt");

	std::ifstream 	fin;
	fin.open(file_name_agg);
	if (fin.fail())    	{
		std::cout << "\t [read_voxelAgg] no stored voxel sample (" << file_name_agg << "); it will be generated." << std::endl;
		return false;
	}
	std::cout << "\t [read_voxelAgg] reading stored voxel sample " << file_name_agg << std::endl;

	fin >> nbAgg;

	int tempcounPTV70 = 0;
	int tempcounSpinal = 0;
	int tempcoutn = 0;

	for (int i = 0; i < nbAgg; i++)	{

		fin >> index >> nbVox >> originIndex >> organ;
		voxelAgg.push_back(VoxelAggregate(index, originIndex, organ));

		voxelOriginRepresentative_Int_j.coeffRef(originIndex) = i + 1;
		voxelOriginRepresentative_Bool_j.coeffRef(originIndex) = 1;

		if (organ == 3)
			tempcoutn+=nbVox;
		if (organ == 18)
			tempcounPTV70+=nbVox;
		if (organ == 19)
			tempcounSpinal+=nbVox;

		for (int p = 0; p < nbVox; p++)		{

			fin >> vox >> dist;
			voxelAgg[ voxelAgg.size() - 1 ].add_VoxelIndex(vox);
			voxelAgg[ voxelAgg.size() - 1 ].add_itsDisAvg(dist);

			voxelRepresentative_Int_j.coeffRef(vox) = i + 1;

			myData.get_voxelInTissue(vox).add_itsAggGroups(i + 1);
			myData.get_voxelInTissue(vox).add_its_Dist_to_Avg(dist);

		}

	}

	return true;
}

#ifdef PCG_WITH_CPLEX
void BCG::defineVarVupNorm()
{
	// constructing variable Vup[j]
	cmpVuPNorm = IloNumVarArray (env);
}
#endif // PCG_WITH_CPLEX

#ifdef PCG_WITH_CPLEX
void BCG::defineVarVupTum()
{
	// constructing variable VupTum[j]
	cmpVuPTum = IloNumVarArray (env);
}
#endif // PCG_WITH_CPLEX

#ifdef PCG_WITH_CPLEX
void BCG::defineVarVlow()
{
	// constructing variable Vlow[j]
	cmpVlow = IloNumVarArray (env);
}
#endif // PCG_WITH_CPLEX

#ifdef PCG_WITH_CPLEX
void BCG::defineVarZ()
{
	// no Z variables: doses are expressions (cmp_exp_Z_j)
}
#endif // PCG_WITH_CPLEX

#ifdef PCG_WITH_CPLEX
void BCG::defineVarGamma()
{
	// constructing variable gamma[k]
	cmpGamma = IloNumVarArray (env);
}
#endif // PCG_WITH_CPLEX

#ifdef PCG_WITH_CPLEX
void BCG::define_cmp_Con_vUpNorm_j()
{
	// defining constraint _vUp_j
	cmp_Con_VupNorm_j = IloRangeArray (env);
}
#endif // PCG_WITH_CPLEX

#ifdef PCG_WITH_CPLEX
void BCG::define_cmp_Con_vUpTum_j()
{
	// defining constraint _vUp_j
	cmp_Con_VupTum_j = IloRangeArray (env);
}
#endif // PCG_WITH_CPLEX

#ifdef PCG_WITH_CPLEX
void BCG::define_cmp_Con_vLow_j()
{
	// defining constraint _vLow_j
	cmp_Con_Vlow_j = IloRangeArray (env);
}
#endif // PCG_WITH_CPLEX

#ifdef PCG_WITH_CPLEX
void BCG::define_cmp_Con_vZ_j()
{
	// nothing to define (doses are expressions)
}
#endif // PCG_WITH_CPLEX

#ifdef PCG_WITH_CPLEX
void BCG::define_cmp_Con_obj_s()
{
	// nothing to define (per-structure objectives are expressions, cmp_exp_obj_s)
}
#endif // PCG_WITH_CPLEX

// Algorithm 3: the simplex constraint of the RMP.
#ifdef PCG_WITH_CPLEX
void BCG::define_Con_sumGamma()
{
	// sum of the column intensities = doseRate_MAX (the unit simplex scaled by doseRate_MAX)

	char varName[30];
	double gammaMax =  myData.get_parameter().get_doseRate_MAX();

	cmp_Con_sumGamma = IloRange (env, gammaMax, gammaMax);

	/* set name */
	if (itsSetNameFlag == 1)
	{
		snprintf(varName, sizeof(varName), "cmp_Con_sumGamma");
		cmp_Con_sumGamma.setName(varName);
	}
}
#endif // PCG_WITH_CPLEX

// Algorithm 3: empty minimisation objective (set in setPlanObjective_CPLEX).
#ifdef PCG_WITH_CPLEX
void BCG::define_cplex_objective()
{
	char objName[30];

	cmpObj = IloMinimize(env);

	/* set name */
	if (itsSetNameFlag == 1)
	{
		snprintf(objName, sizeof(objName), "cmp_objective");
		cmpObj.setName(objName);
	}

	ModelMast.add(cmpObj);
}
#endif // PCG_WITH_CPLEX

#ifndef PCG_WITH_CPLEX
// Built without CPLEX: the CPLEX restricted master problem (algorithm 3) is not
// available; these definitions only satisfy the linker for the shared code paths.
static void noCplex() {
	std::cerr << "Algorithm 3 (CG with CPLEX) requires building with PCG_WITH_CPLEX." << std::endl;
	exit(1);
}
void BCG::buildRMP_CPLEX() { noCplex(); }
void BCG::setPlanObjective_CPLEX(int) { noCplex(); }
void BCG::addApertureColumn_CPLEX(vector <Aperture> &, short int) { noCplex(); }
void BCG::addApertureColumn_allVoxels_CPLEX(vector <Aperture> &, short int) { noCplex(); }
double BCG::cplexStep(DualValues &, bool, bool, SpDoubleVec &, SpDoubleVec &,
		SpDoubleVec &, int, Aperture &, bool &, int, double &, double &, double &, double &,
		ofstream &, bool &, bool, int) { noCplex(); return 0; }
void BCG::computeDoseAllVoxels_CPLEX(SpDoubleVec &) { noCplex(); }
#endif
