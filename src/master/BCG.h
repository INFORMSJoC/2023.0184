// Restricted master problem (RMP) of the column-generation method and its solvers.
// The RMP is the DAO objective (weighted sum of squared voxel dose violations over the sampled
// voxels) over the column intensities x on the simplex sum(x) = doseRate_MAX (the unit simplex
// of the paper, scaled); one column per generated aperture. Solvers: CG-FW
// (fwStep_beforePricing / 333), CG-BCG (bcgStep_beforePricing / 134 with lineSearchBisection) and
// CG with a CPLEX RMP (cplexStep, only with PCG_WITH_CPLEX). The class also computes
// the objective, the gradient, the pricing duals and the Lemma-1 lower bound (value_LB; per
// structure and per objective for PCG), and draws the voxel sample (sampleVoxels).
// Members with suffix _s are per structure, _o per objective, _dense over the sampled voxels.

#ifndef BCG_H
#define BCG_H

#include "ModelBasic.h"
#include "VoxelAggregate.h"
#include "EigenTypes.h"
#include <limits>

class BCG :
	public ModelBasic
{
public:

	// Construction of the RMP and addition of a new aperture column
	// (D3: prepare the column; MOCG4: add it for CG-FW / CG-BCG; MOCG5: add it to the CPLEX
	// model; _Total: matrix of all evaluation voxels)
	BCG(MyData & itsData);
	~BCG(void);
	void addApertureColumn(vector <Aperture> & apertures, short int iter);
	void addApertureColumn_allVoxels(vector <Aperture> & apertures, short int iter);
	void addApertureColumn_CPLEX(vector <Aperture> & apertures, short int iter);
	void addApertureColumn_allVoxels_CPLEX(vector <Aperture> & apertures, short int iter);
	void prepareApertureColumn(Aperture & newAperture);
	void prepareApertureColumn_allVoxels(Aperture & newAperture);
	void buildRMP();
	void buildRMP_CPLEX();

	// CPLEX model: variables, constraints and objective (algorithm 3)
	void defineVarVupNorm();
	void defineVarVupTum();
	void defineVarZ();
	void defineVarVlow();

	void defineVarGamma();

	void define_cmp_Con_vUpNorm_j();
	void define_cmp_Con_vUpTum_j();
	void define_cmp_Con_vZ_j();
	void define_cmp_Con_obj_s();

	void define_cmp_Con_vLow_j();
	void registerSampledVoxels();
	void registerSampledVoxels_CPLEX();

	void define_Con_sumGamma();

	void define_cplex_objective();

	// Setters of the objective values and lower bounds
	void set_mpObj(double v) {mpObj = v;}
	void set_mpObj_s(vector < double > v){ mpObj_s = v;}
	void set_mpObj_o(vector < double > v){ mpObj_o = v;}

	void set_value_LB(double v) {value_LB = v;}
	void set_value_LB_s(vector < double > v){ value_LB_s = v;}
	void set_value_LB_o(vector < double > v){ value_LB_o = v;}

	// RMP solvers, one call per column-generation iteration (see BCG.cpp):
	// CG-BCG = bcgStep_beforePricing (before pricing) + bcgStep_afterPricing (after pricing),
	// CG-FW = fwStep_beforePricing + fwStep_afterPricing, CPLEX = cplexStep
	double bcgStep_beforePricing(DualValues & dualValues1, bool dualGetFlag,
							bool flag_alarm, SpDoubleVec & voxelDose_Vup_Normal,
							SpDoubleVec & voxelDose_vLow_Tumor, SpDoubleVec & voxelDose_Z,
							int nbIteration , ofstream & BCG_DetailsFile, bool & flag_pricing_run,
							double & timeInFunc , ofstream & BCG_testFile);

	double fwStep_beforePricing(DualValues & dualValues, bool dualGetFlag,
							bool falg_alarm, SpDoubleVec & voxelDose_Vup_Normal,
							SpDoubleVec & voxelDose_vLow_Tumor, SpDoubleVec & voxelDose_Z,
							int nbIteration , ofstream & BCG_DetailsFile, double & timeInFunc);

	double fwStep_afterPricing(DualValues & dualValues, bool dualGetFlag,
							bool falg_alarm, SpDoubleVec & voxelDose_Vup_Normal, SpDoubleVec & voxelDose_vLow_Tumor,
							SpDoubleVec & voxelDose_Z, int nbIteration , Aperture & newAperture, bool & flag_columnAdd, int nbApertureSize,
							double & deltaF_at_out, double & deltaF_st_out, double & deltaF_xt_out, double & deltaF_wt_out,
							ofstream & BCG_DetailsFile, bool & flag_optimality, int planCounter, double & timeInFunc);

	double bcgStep_afterPricing(DualValues & dualValues1, bool dualGetFlag,
									bool flag_alarm, SpDoubleVec & voxelDose_vUp_Normal, SpDoubleVec & voxelDose_vLow_Tumor,
									SpDoubleVec & voxelDose_Z, int nbIteration, Aperture & newAperture, bool & flag_apertureAdd , int nbApertureSize,
									double & deltaF_at_out, double & deltaF_st_out, double & deltaF_xt_out, double & deltaF_wt_out,
									ofstream & BCG_DetailsFile, bool & flag_optimality, bool flag_pricing_run,
									int planCounter, double & timeInFunc);

	double cplexStep(DualValues & dualValues1, bool dualGetFlag,
									bool flag_alarm, SpDoubleVec & voxelDose_vUp_Normal, SpDoubleVec & voxelDose_vLow_Tumor,
									SpDoubleVec & voxelDose_Z, int nbIteration, Aperture & newAperture, bool & flag_apertureAdd , int nbApertureSize,
									double & deltaF_at_out, double & deltaF_st_out, double & deltaF_xt_out, double & deltaF_wt_out,
									ofstream & BCG_DetailsFile, bool & flag_optimality, bool flag_pricing_run, int planCounter);

	// Column pool, sample voxels, dose, DVH, objective redefinition and voxel sampling

	int get_size_mpPoolApertures(){return int (mpPoolApertures.size());}	// used in PCGSolver
	vector <Aperture> & get_mpPoolApertures(){ return mpPoolApertures;}			// used in PCGSolver
	Aperture & get_mpPoolApertures(int k){ return mpPoolApertures[k];}			// used in PCGSolver
	vector <Aperture> get_mpPoolApertures_copy(){ return mpPoolApertures;}			// used in PCGSolver

	int cleanAndCountNonZeroIntensities();

	SpIntVec & get_voxelOriginRepresentative_Int_j() {return voxelOriginRepresentative_Int_j;}

	ColVector_double & get_voxelInvolved_vTum_Z_dense(){return voxelInvolved_vTum_Z_dense;}
	ColVector_double & get_voxelInvolved_vNor_Z_dense(){return voxelInvolved_vNor_Z_dense;}

	int get_voxelRepresentative_Int_j_NNZ() { return voxelRepresentative_Int_j.nonZeros();}



	void computeDoseAllVoxels_CPLEX(SpDoubleVec & voxelDose_Z);
	void computeDoseAllVoxels(SpDoubleVec & voxelDose_Z);
	void print_results_MOCG_CPLEX(DualValues & dualValues1, bool dualGetFlag);
	void sampleVoxels();
	void setClusterRepresentatives(DoseMatrixRoWMajor * mat, int itsNbDimVoxels[]);
	bool reportDVH_plan(SpDoubleVec & voxelDose_Z, int plan);
	bool writeDVHValues(SpDoubleVec & voxelDose_Z, int plan, ofstream & BCG_DetailsFile, vector < DVHobj >  & itsDVHObj);
	void setPlanObjective(int planID);
	void setPlanObjective_CPLEX(int planID);
	void setPlanObjective_denseOnly(int planID);

	bool read_voxelAgg(const std::string & folder_name);
	int  get_voxelAgg_size(){return voxelAgg.size();}



	// Gradient, pricing duals and objective
	double 	computeGradient(ColVector_double & x_dense, ColVector_double & delta_f_dense, vector < ColVector_double > & delta_f_dense_s);
	double 	computeGradient_perObjective(ColVector_double & x_dense, ColVector_double & delta_f_dense, vector < ColVector_double > & delta_f_dense_s, vector < ColVector_double > & delta_f_dense_o);
	void 	computePricingDuals (DualValues & dualValues) ;
	double evaluateObjective(ColVector_double x);
	double updateViolationsAndObjective( ColVector_double x_dense, bool flag_calcul_obj, bool flag_calcul_MO );


	// Column intensities x and objective / lower-bound accessors
	void 	set_mpGamma(int i, double v){mpGamma.coeffRef(i) = v;}
	double	get_mpGamma(int i){return mpGamma.coeffRef(i);}
	int		get_mpGamma_size(){return mpGamma.size();}
	SpDoubleVec	get_mpGamma(){return mpGamma;}

	void 	set_mpGamma_dense(int i, double v){mpGamma_dense[i] = v;}
	double	get_mpGamma_dense(int i){return mpGamma_dense[i];}
	ColVector_double	get_mpGamma_dense(){return mpGamma_dense;}
	void resize_mpGamma_dense (int i) {mpGamma_dense.conservativeResize(i);}

	double transfer_obj_s(int s){ return mpObj_s[s];}
	double transfer_obj_o(int s){ return mpObj_o[s];}

	vector < double > get_mpObj_s(){ return mpObj_s;}
	vector < double > get_mpObj_o(){ return mpObj_o;}
	double get_mpObj(){ return mpObj;}

	vector < double > get_value_LB_s(){ return value_LB_s;}
	vector < double > get_value_LB_s2(){ return value_LB_s2;}
	vector < double > get_value_LB_o(){ return value_LB_o;}
	double get_value_LB(){ return value_LB;}
	double  get_value_LB_s(int i){return value_LB_s[i];}
	double  get_value_LB_s2(int i){return value_LB_s2[i];}
	double  get_value_LB_o(int i){return value_LB_o[i];}

	vector <TwoDouble> 	get_gamma(){return gamma;}
	TwoDouble & get_gamma(int k){ return gamma[k];}
	int 		get_gamma_size(){return gamma.size();}
	// Line search, RMP reset between plans, reservoir sampling
	double lineSearchBisection(ColVector_double x1, ColVector_double x2, double value_x1, double lambda, double tolerance, int & nb_LS_iter, double f_parent, ColVector_double & zx1_Normal_dense, ColVector_double & zx2_Normal_dense, ColVector_double & zx1_Tumor_dense, ColVector_double & zx2_Tumor_dense);
	double lineSearchDerivative(double lambda, ColVector_double & zx1_Normal_dense, ColVector_double & zx2_Normal_dense, ColVector_double & zx1_Tumor_dense, ColVector_double & zx2_Tumor_dense);
	void resetRMP(MyData & myData, int plan, bool & flag_closedAperture);
	void resetRMP_CPLEX(MyData & myData, int plan, bool & flag_closedAperture);
	void resetBoundsForLoadedPlan(MyData & myData, int plan);


	void selectKItems(int n, int k, ColVector_int & reservoir) ;

	// Getters of the RMP state, used to store it in a Plan (PCGSolver::transfer_BCG_To_Plan)

	vector < int > get_St() { return  St;}

	ColVector_double get_f_dense() { return f_dense;}
	ColVector_double get_grad_mpGamma_dense() { return grad_mpGamma_dense;}
	vector < ColVector_double > get_grad_mpGamma_dense_s() { return grad_mpGamma_dense_s;}
	vector < ColVector_double > get_grad_mpGamma_dense_o() { return grad_mpGamma_dense_o;}

	ColVector_double get_mpVuPNorm_dense() { return  mpVuPNorm_dense;}
	ColVector_double get_mpVuPTum_dense() {  return mpVuPTum_dense;}
	ColVector_double get_mpVlow_dense() { return  mpVlow_dense;}
	ColVector_double get_mpZ_dense() {  return mpZ_dense;}

	densMatrix_double get_A_Con_Z_j_dense() {  return A_Con_Z_j_dense;}
	densMatrix_double get_A_Con_VupNorm_j_dense() {  return A_Con_VupNorm_j_dense;}
	densMatrix_double get_A_Con_VupTum_j_dense() { return  A_Con_VupTum_j_dense;}
	densMatrix_double get_A_Con_Vlow_j_dense() {  return A_Con_Vlow_j_dense;}


	ColVector_double get_mpGamma_select_dense() { return  mpGamma_select_dense;}

	ColVector_double get_delta_f_select_dense() {  return delta_f_select_dense;}
	vector < ColVector_double > get_delta_f_select_dense_s() {  return delta_f_select_dense_s;}
	vector < ColVector_double > get_delta_f_select_dense_o() {  return delta_f_select_dense_o;}

	densMatrix_double get_A_Con_VupNorm_j_select_dense() {  return A_Con_VupNorm_j_select_dense;}
	densMatrix_double get_A_Con_VupTum_j_select_dense() {  return A_Con_VupTum_j_select_dense;}
	densMatrix_double get_A_Con_Vlow_j_select_dense() {  return A_Con_Vlow_j_select_dense;}

	ColVector_double get_f_VupNorm_j_dense() {  return f_VupNorm_j_dense;}
	ColVector_double get_f_VupTum_j_dense() {  return f_VupTum_j_dense;}
	ColVector_double get_f_Vlow_j_dense() {  return f_Vlow_j_dense;}

	ColVector_double get_g_VupNorm_j_dense() {  return g_VupNorm_j_dense;}
	ColVector_double get_g_VupTum_j_dense() {  return g_VupTum_j_dense;}
	ColVector_double get_g_Vlow_j_dense() { return  g_Vlow_j_dense;}

	vector < ColVector_double >  get_f_VupNorm_j_s_dense() { return f_VupNorm_j_s_dense;}
	vector < ColVector_double >  get_f_VupTum_j_s_dense() { return  f_VupTum_j_s_dense;}
	vector < ColVector_double >  get_f_Vlow_j_s_dense() { return  f_Vlow_j_s_dense;}

	vector < ColVector_double >  get_f_VupNorm_j_o_dense() { return f_VupNorm_j_o_dense;}
	vector < ColVector_double >  get_f_VupTum_j_o_dense() { return  f_VupTum_j_o_dense;}
	vector < ColVector_double >  get_f_Vlow_j_o_dense() { return  f_Vlow_j_o_dense;}

	DoseMatrix	get_A_Con_Z_j_Total() { return  A_Con_Z_j_Total;}

	vector < ColVector_double >  get_g_VupNorm_j_s_dense() { return g_VupNorm_j_s_dense;}
	vector < ColVector_double >  get_g_VupTum_j_s_dense() { return  g_VupTum_j_s_dense;}


	int get_itsRun(){return itsRun;}

	double get_FW_dualGapEst_phi(){return FW_dualGapEst_phi;}
	bool get_flag_update_LB(){return flag_update_LB;}
	int get_flag_skipPricing(){return flag_skipPricing;}

	// Setters of the RMP state, used to load a stored Plan (PCGSolver::transfer_Plan_TO_BCG)

	void set_mpGamma(SpDoubleVec  v){mpGamma = v;}
	void set_mpGamma_dense(ColVector_double  v){mpGamma_dense = v;}

	void set_gamma(vector <TwoDouble>   v){gamma = v;}

	void set_St(vector < int > v ) { St = v;}

	void set_f_dense(ColVector_double v ) { f_dense = v;}
	void set_grad_mpGamma_dense(ColVector_double v ) { grad_mpGamma_dense = v;}
	void set_grad_mpGamma_dense_s(vector < ColVector_double> v ) { grad_mpGamma_dense_s = v;}
	void set_grad_mpGamma_dense_o(vector < ColVector_double> v ) { grad_mpGamma_dense_o = v;}

	void set_mpVuPNorm_dense(ColVector_double v ) { mpVuPNorm_dense = v;}
	void set_mpVuPTum_dense(ColVector_double v ) { mpVuPTum_dense = v;}
	void set_mpVlow_dense(ColVector_double v ) { mpVlow_dense = v;}
	void set_mpZ_dense(ColVector_double v ) { mpZ_dense = v;}

	void set_A_Con_Z_j_dense(densMatrix_double v ) { A_Con_Z_j_dense = v;}
	void set_A_Con_VupNorm_j_dense(densMatrix_double v ) { A_Con_VupNorm_j_dense = v;}
	void set_A_Con_VupTum_j_dense(densMatrix_double v ) { A_Con_VupTum_j_dense = v;}
	void set_A_Con_Vlow_j_dense(densMatrix_double v ) { A_Con_Vlow_j_dense = v;}

	void set_mpGamma_select_dense(ColVector_double v ) { mpGamma_select_dense = v;}

	void set_delta_f_select_dense(ColVector_double v ) { delta_f_select_dense = v;}
	void set_delta_f_select_dense_s(vector < ColVector_double > v ) { delta_f_select_dense_s = v;}
	void set_delta_f_select_dense_o(vector < ColVector_double > v ) { delta_f_select_dense_o = v;}

	void set_A_Con_VupNorm_j_select_dense(densMatrix_double v ) { A_Con_VupNorm_j_select_dense = v;}
	void set_A_Con_VupTum_j_select_dense(densMatrix_double v ) { A_Con_VupTum_j_select_dense = v;}
	void set_A_Con_Vlow_j_select_dense(densMatrix_double v ) { A_Con_Vlow_j_select_dense = v;}

	void set_f_VupNorm_j_dense(ColVector_double v ) { f_VupNorm_j_dense = v;}
	void set_f_VupTum_j_dense(ColVector_double v ) { f_VupTum_j_dense = v;}
	void set_f_Vlow_j_dense(ColVector_double v ) { f_Vlow_j_dense = v;}

	void set_g_VupNorm_j_dense(ColVector_double v ) { g_VupNorm_j_dense = v;}
	void set_g_VupTum_j_dense(ColVector_double v ) { g_VupTum_j_dense = v;}
	void set_g_Vlow_j_dense(ColVector_double v ) { g_Vlow_j_dense = v;}

	void set_f_VupNorm_j_s_dense(vector < ColVector_double > v ) { f_VupNorm_j_s_dense = v;}
	void set_f_VupTum_j_s_dense(vector < ColVector_double > v ) { f_VupTum_j_s_dense = v;}
	void set_f_Vlow_j_s_dense(vector < ColVector_double > v ) { f_Vlow_j_s_dense = v;}

	void set_f_VupNorm_j_o_dense(vector < ColVector_double > v ) { f_VupNorm_j_o_dense = v;}
	void set_f_VupTum_j_o_dense(vector < ColVector_double > v ) { f_VupTum_j_o_dense = v;}
	void set_f_Vlow_j_o_dense(vector < ColVector_double > v ) { f_Vlow_j_o_dense = v;}

	void set_A_Con_Z_j_Total(DoseMatrix v) { A_Con_Z_j_Total = v;}

	void set_mpPoolApertures(vector <Aperture> v){ mpPoolApertures = v;}

	void set_itsRun(int v){itsRun = v;}

	void set_FW_dualGapEst_phi(double v){FW_dualGapEst_phi = v;}

	void set_flag_update_LB(bool v){flag_update_LB = v;}
	void set_flag_skipPricing(int v){flag_skipPricing = v;}

private:
	int 		itsRun;					// number of RMP solver calls

#ifdef PCG_WITH_CPLEX  // CPLEX restricted master problem (algorithm 3)
	IloModel 	ModelMast;
	IloCplex	cplex;

	//Master Model Variables
	IloNumVarArray cmpGamma;				// intensity of column (aperture) k
	IloNumVarArray cmpVuPNorm;				// mpVuP(j): linear variable for (zj-Tr)+ for normal voxels
	IloNumVarArray cmpVuPTum;				// mpVuP(j): linear variable for (zj-Tr)+ for tumor voxels
	IloNumVarArray cmpVlow;					// mpVlow(j): linear variable for (Tr-zj)+

	// Master model constraints
	IloRangeArray	cmp_Con_VupNorm_j;       // const. for upper threshold violation : vUpj >= zj - T^j
	IloRangeArray	cmp_Con_VupTum_j;       // const. for upper threshold violation : vUpj >= zj - T^j
	IloRangeArray	cmp_Con_Vlow_j;			// const. for lower threshold violation : vLowj >= T_j - zj

	IloRange		cmp_Con_sumGamma;		// const. for sum gamma

	IloExprArray 	cmp_exp_Z_j;
	IloExprArray 	cmp_exp_Z_j_Total;

	IloExprArray	cmp_exp_obj_s;

	IloObjective	cmpObj;
#endif // PCG_WITH_CPLEX

	vector <TwoDouble> gamma;				// per column k: intensity (V1), lower and upper bound

	SpDoubleVec mpGamma;
	ColVector_double mpGamma_dense;			// x: intensity of every column

	ColVector_double mpd_dense;				// simplex-descent direction (CG-BCG)

	// dose violations at x: healthy overdose, target overdose, target underdose (each >= 0)
	ColVector_double mpVuPNorm_dense;

	ColVector_double mpVuPTum_dense;

	ColVector_double mpVlow_dense;

	ColVector_double mpZ_dense;

	// dose-influence matrices (rows: voxels, columns: apertures); b: dose thresholds

	DoseMatrix	A_Con_Z_j_Total;				// all evaluation voxels

	densMatrix_double 	A_Con_Z_j_dense;		// sampled voxels
	densMatrix_double	A_Con_VupNorm_j_dense;       // const. for upper threshold violation : vUpj >= zj - T^j
	densMatrix_double	A_Con_VupTum_j_dense;       	// const. for upper threshold violation : vUpj >= zj - T^j
	densMatrix_double	A_Con_Vlow_j_dense;			// const. for lower threshold violation : vLowj >= T_j - zj

	// x and gradient restricted to the active set S_t
	ColVector_double 	mpGamma_select_dense;

	ColVector_double 		delta_f_select_dense;
	vector < ColVector_double > delta_f_select_dense_s;
	vector < ColVector_double > delta_f_select_dense_o;

	double avg_delta_f;


	densMatrix_double 	A_Con_VupNorm_j_select_dense;
	densMatrix_double 	A_Con_VupTum_j_select_dense;
	densMatrix_double 	A_Con_Vlow_j_select_dense;

	SpDoubleVec b_Con_VupNorm_j;
	SpDoubleVec b_Con_VupTum_j;
	SpDoubleVec b_Con_Vlow_j;

	ColVector_double b_Con_VupNorm_j_dense;
	ColVector_double b_Con_VupTum_j_dense;
	ColVector_double b_Con_Vlow_j_dense;

	// penalty weights f of the squared violations and gradient weights g = 2f, per voxel
	// (scalarised with the plan weights; _s / _o without plan weights)
	SpDoubleVec f_VupNorm_j;
	SpDoubleVec f_VupTum_j;
	SpDoubleVec f_Vlow_j;

	ColVector_double f_VupNorm_j_dense;
	ColVector_double f_VupTum_j_dense;
	ColVector_double f_Vlow_j_dense;

	ColVector_double f_VupNorm_j_dense_CPLEX;
	ColVector_double f_VupTum_j_dense_CPLEX;
	ColVector_double f_Vlow_j_dense_CPLEX;

	SpDoubleVec g_VupNorm_j;
	SpDoubleVec g_VupTum_j;
	SpDoubleVec g_Vlow_j;

	vector < SpDoubleVec > g_VupNorm_j_s;
	vector < SpDoubleVec > g_VupTum_j_s;
	vector < SpDoubleVec > g_Vlow_j_s;

	vector < SpDoubleVec > g_VupNorm_j_o;
	vector < SpDoubleVec > g_VupTum_j_o;
	vector < SpDoubleVec > g_Vlow_j_o;

	ColVector_double g_VupNorm_j_dense;
	ColVector_double g_VupTum_j_dense;
	ColVector_double g_Vlow_j_dense;

	vector < ColVector_double > g_VupNorm_j_s_dense;
	vector < ColVector_double > g_VupTum_j_s_dense;
	vector < ColVector_double > g_Vlow_j_s_dense;

	vector < ColVector_double > g_VupNorm_j_o_dense;
	vector < ColVector_double > g_VupTum_j_o_dense;
	vector < ColVector_double > g_Vlow_j_o_dense;


	// line search: g .* (z(x1) - z(x2))
	ColVector_double g_VupNorm_10_j_dense;
	ColVector_double g_VupTum_10_j_dense;
	ColVector_double g_Vlow_10_j_dense;


	ColVector_double	z_x1_dense;

	double  lambda_up;					// bisection interval of the line search
	double  lambda_low;

	// Lemma-1 lower bounds (best so far): scalarised, per structure, per objective;
	// value_LB2 / value_LB_s2 start at -inf instead of a positive value
	double 	value_LB;
	double 	value_LB2;

	vector < double >  	value_LB_s;
	vector < double >  	value_LB_s2;
	vector < double >  	value_LB_o;

	vector < SpDoubleVec > f_VupNorm_j_s;
	vector < SpDoubleVec > f_VupTum_j_s;
	vector < SpDoubleVec > f_Vlow_j_s;

	vector < SpDoubleVec > f_VupNorm_j_o;
	vector < SpDoubleVec > f_VupTum_j_o;
	vector < SpDoubleVec > f_Vlow_j_o;

	vector < ColVector_double > f_VupNorm_j_s_dense;
	vector < ColVector_double > f_VupTum_j_s_dense;
	vector < ColVector_double > f_Vlow_j_s_dense;

	vector < ColVector_double > f_VupNorm_j_o_dense;
	vector < ColVector_double > f_VupTum_j_o_dense;
	vector < ColVector_double > f_Vlow_j_o_dense;

	// objective (scalarised, per structure, per objective)
	double	mpObj;
	vector < double > mpObj_s;
	vector < double > mpObj_o;
	vector < double > itsWeightsStruct_s;
	vector < double > itsWeightsStruct_o;

	SpDoubleVec f;
	ColVector_double f_dense;

	// gradient w.r.t. x
	ColVector_double grad_mpGamma_dense;
	vector < ColVector_double > grad_mpGamma_dense_s;
	vector < ColVector_double > grad_mpGamma_dense_o;

	// all generated apertures (column pool)
	vector <Aperture>    mpPoolApertures;

	// voxel membership in the violation terms: flags, voxel -> dense row (_Int, 1-based),
	// dense row -> voxel (_dense) and dense row -> sample index (_Z_dense)

	SpDoubleVec		voxelInvolved_vLowCon;
	SpDoubleVec		voxelInvolved_vUpNorCon;
	SpDoubleVec		voxelInvolved_vUpTumCon;

	SpDoubleVec		voxelInvolved_vLowCon_CPLEX;
	SpDoubleVec		voxelInvolved_vUpNorCon_CPLEX;
	SpDoubleVec		voxelInvolved_vUpTumCon_CPLEX;
	SpDoubleVec		voxelInvolved_vZCon_CPLEX;

	SpIntVec		voxelInvolved_vLowCon_Int;
	SpIntVec		voxelInvolved_vUpNorCon_Int;
	SpIntVec		voxelInvolved_vUpTumCon_Int;

	ColVector_double	voxelInvolved_vLowCon_dense;
	ColVector_double	voxelInvolved_vUpNorCon_dense;
	ColVector_double	voxelInvolved_vUpTumCon_dense;

	ColVector_double	voxelInvolved_vTum_Z_dense;
	ColVector_double	voxelInvolved_vNor_Z_dense;

	// column of the new aperture (prepareApertureColumn / _D3_Total)


	ColVector_double 	newAperture_A_Con_Vlow_j_2_dense;
	ColVector_double 	newAperture_A_Con_VupNorm_j_2_dense;
	ColVector_double 	newAperture_A_Con_VupTum_j_2_dense;
	ColVector_double 	newAperture_A_Con_Z_j_2_dense;

	SpDoubleVec			newAperture_A_Con_Z_j_2_Total;

	// voxel sample (clusters with one representative each)
	SpIntVec			voxelOriginRepresentative_Int_j;		// to register the index of representative voxels ; the output are from 1,2,...
	SpDoubleVec			voxelOriginRepresentative_Bool_j;		// to register a voxel is representative or not
	SpIntVec			voxelRepresentative_Int_j;				// to register the representative of a voxel; the output are from 1,2,...
	vector < VoxelAggregate > voxelAgg;						// the clusters; cluster indices start at 1


	// CPLEX output flags (names, model export, result files)
	bool itsSetNameFlag;
	bool itsprintModelFlag;
	bool itsPrintResultsFalag;

	vector <Tissue> itsTissue;

	// CG-FW / CG-BCG iteration data: active set S_t; a_t / s_t (active columns with largest /
	// smallest partial derivative), w_t (new aperture); deltaF_*: the corresponding partial
	// derivatives (deltaF_wt = reduced cost of the new aperture, deltaF_xt = <grad, x>)
	vector < int > St;
	int  at;
	int st;
	int wt;

	double deltaF_at;
	double deltaF_st;
	double deltaF_wt;
	double deltaF_xt;

	vector < double > deltaF_at_s;
	vector < double > deltaF_st_s;
	vector < double > deltaF_wt_s;
	vector < double > deltaF_xt_s;

	vector < double > deltaF_at_o;
	vector < double > deltaF_st_o;
	vector < double > deltaF_wt_o;
	vector < double > deltaF_xt_o;

	double FW_dualGapEst_phi;				// BCG dual-gap estimate phi
	double FW_dualGap_acuracy_Q;			// BCG accuracy parameter Q (3)

	vector <double> d;
	bool flag_columnAdd;
	bool flag_apertureAdd;
	bool flag_finalObjsolved;

	// voxel sample and DVH helpers
	void calcul_Agg_Average(VoxelAggregate * it, DoseMatrixRoWMajor * mat);
	void writeVoxelSample(int iter);
	double calcul_voxelAgg_Dist();
	void calcul_cluster_leader();
	void calcul_DVHobj_tissue(int tissIdx, SpDoubleVec & voxelDose_Z, vector < DVHobj > & itsDVHObj);

	vector < vector < double > > 	DVH_obj_diff; 			// DVH violation per structure; row 0: underdose criteria, row 1: overdose criteria

	// numbers of sampled voxels and of rows of the violation terms
	int nbAggNNZ;

	int nbVupNNZ;
	int nbVupTNNZ;
	int nbVlowNNZ;

	vector <double> bcg_time;				// timings of the steps of an iteration
	vector <double> fw_time;

	ColVector_int 		itsStructObj;
	vector < int > 		itsActStructObj;
	vector < Object >  itsObjects;

	int flag_skipPricing;					// consecutive iterations without pricing (CG-BCG)
	bool flag_update_LB;					// 1: run the pricing to refresh the lower bound

	// PCG parameters (strategy, epsilon, phi0)
	int 	its_PS_surf_strategy;
	double	itsEpsilon_PS;
	double 	itsPhi_initial_PS;
};

#endif
