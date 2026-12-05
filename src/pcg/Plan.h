// A treatment plan of the bi-objective problem: one weight vector over the
// objectives (and the derived structure weights), the resulting objective
// values, lower bounds and gaps, its apertures, the facets of the upper Pareto
// front it belongs to, and the complete CG/BCG state so that column generation
// for the plan can be continued later (PCGSolver::transfer_BCG_To_Plan /
// transfer_Plan_TO_BCG). Suffix _o: per objective; _s: per structure.

#ifndef PLAN_H
#define PLAN_H

#include <vector>			/* Need for vector */
using std::vector;
#include <iostream>			/* Need for printf */

#include "DVHobj.h"				/* DVH objectives */
#include "EigenTypes.h"
#include <limits>
#include "Position.h"
#include "Aperture.h"
#include "TwoDouble.h"
#include "DualValues.h"
#include <algorithm>   			/* For remove function */
#include "Object.h"

class Plan
{
	int planID;
	int nbItems;
	vector < int > 		itemID;
	vector < double > 	itemWeight;				// weight of each structure (from itemWeight_o)
	vector < double > 	itemWeight_o;			// weight vector over the objectives
	vector < double > 	itemWeight_struct_s;	// itemWeight restricted to the active structures
	vector < int > 		itsApertures;

	double 				itsNorOverWeight;		// voxel penalty weights read from the configuration
	double 				itsTumorOverWeight;
	double 				itsTumorUnderWeight;

	vector < vector < int > > itsSectorApertures;	// apertures per beam angle

	double 					its_obj;			// weighted objective value

	vector < double > 		its_obj_o;			// objective values (f1, f2)

	vector < double > 		its_obj_s;			// objective value per structure
	vector < double > 		its_Actobj_s;
	vector < double > 		its_Actobj_s_select;

	double its_LB;								// lower bound on the weighted objective (Lemma 1)
	vector < double > 		its_LB_s;
	vector < double > 		its_LB_o;			// objective vector of the lower-bound point
	vector < double > 		its_LB_s2;

	vector < double > 		its_ActLB_s;
	vector < double > 		its_ActLB_s_select;

	SpDoubleVec 			its_dose_value;
	vector < DVHobj > 		itsDVHObj;			// DVH statistics of the plan

	vector <Aperture>    	mpPoolApertures;	// column pool of the restricted master problem

	SpDoubleVec 			mpGamma;			// aperture intensities (RMP solution)
	ColVector_double 		mpGamma_dense;

	// Saved BCG state (see BCG for the meaning of each member)
	vector <TwoDouble> 		gamma;
	vector < int > St;

	ColVector_double f_dense;
	ColVector_double grad_mpGamma_dense;

	ColVector_double mpVuPNorm_dense;
	ColVector_double mpVuPTum_dense;
	ColVector_double mpVlow_dense;
	ColVector_double mpZ_dense;

	densMatrix_double 	A_Con_Z_j_dense;
	densMatrix_double	A_Con_VupNorm_j_dense;       // const. for upper threshold violation : vUpj >= zj - T^j
	densMatrix_double	A_Con_VupTum_j_dense;       	// const. for upper threshold violation : vUpj >= zj - T^j
	densMatrix_double	A_Con_Vlow_j_dense;			// const. for lower threshold violation : vLowj >= T_j - zj

	ColVector_double mpGamma_select_dense;
	ColVector_double delta_f_select_dense;
	vector < ColVector_double > delta_f_select_dense_s;
	vector < ColVector_double > delta_f_select_dense_o;

	densMatrix_double 	A_Con_VupNorm_j_select_dense;
	densMatrix_double 	A_Con_VupTum_j_select_dense;
	densMatrix_double 	A_Con_Vlow_j_select_dense;

	ColVector_double f_VupNorm_j_dense;
	ColVector_double f_VupTum_j_dense;
	ColVector_double f_Vlow_j_dense;

	ColVector_double g_VupNorm_j_dense;
	ColVector_double g_VupTum_j_dense;
	ColVector_double g_Vlow_j_dense;

	vector < ColVector_double > f_VupNorm_j_s_dense;
	vector < ColVector_double > f_VupTum_j_s_dense;
	vector < ColVector_double > f_Vlow_j_s_dense;

	vector < ColVector_double > f_VupNorm_j_o_dense;
	vector < ColVector_double > f_VupTum_j_o_dense;
	vector < ColVector_double > f_Vlow_j_o_dense;

	DoseMatrix	A_Con_Z_j_Total;

	DualValues  itsDualValues;

	int 		itsRun;
	double 		FW_dualGapEst_phi;
	int 		nbIteration;

	double 		itsGap;					// CG optimality gap: its_obj - its_LB

	double 		itsGap_LPF;				// point gap w.r.t. the lower Pareto front
	double 		itsGapPercent_LPF;

	double 		itsTargetPhi;			// target distance phi: CG stops when itsGap <= phi

	bool 		flag_update_LB;
	int 		flag_skipPricing;

	vector < int >	itsFacets_active;		// active facets with this plan as an end point
	vector < int >	itsFacets_all;			// all facets with this plan as an end point

	bool 		isOptimal;
	bool 		isActive;				// 0 once the plan is no longer an ESN point

public:

	Plan(int pD, int nbSectors, int nbObj_s);
	Plan(int pD, int nbSectors, int nbObj_s, int nbObj_o);
	Plan(void);
	~Plan(void);

	// Accessors
	int get_itsRun(){return itsRun;}
	int get_nbIteration(){return nbIteration;}
	int get_planID(){return planID;}
	double get_itsGap(){return itsGap;}
	double get_itsGapPercent(){return (itsGap/its_LB*100) ;}

	double get_itsGap_LPF(){return itsGap_LPF;}
	double get_itsGapPercent_LPF(){return (itsGapPercent_LPF) ;}

	double get_itsTargetPhi(){return itsTargetPhi;}

	int get_ItemID(int i){return itemID[i];}
	vector < int >	 get_ItemID(){return itemID;}
	vector < double > get_ItemWeight(){return itemWeight;}
	vector < double > get_itemWeight_struct_s(){return itemWeight_struct_s;}
	vector < double > get_itemWeight_o(){return itemWeight_o;}
	double get_ItemWeight(int i){return itemWeight[i];}
	double get_itemWeight_struct_s(int i){return itemWeight_struct_s[i];}
	double get_itemWeight_o(int i){return itemWeight_o[i];}
	int get_nb_ItemWeight(){return itemWeight.size();}
	int get_nb_itemWeight_o(){return itemWeight_o.size();}
	int get_nb_itsApertures(){return itsApertures.size();}
	int get_itsApertures(int i){return itsApertures[i];}
	vector < int >  get_itsApertures(){return itsApertures;}
	vector < int >  get_itsFacets_active(){return itsFacets_active;}
	int  			get_itsFacets_active(int i){return itsFacets_active[i];}
	vector < int >  get_itsFacets_all(){return itsFacets_all;}
	int  			get_itsFacets_all(int i){return itsFacets_all[i];}

	double  		get_itsNorOverWeight(){return itsNorOverWeight;}
	double  		get_itsTumorUnderWeight(){return itsTumorUnderWeight;}
	double  		get_itsTumorOverWeight(){return itsTumorOverWeight;}

	double		get_its_Actobj_s_select(int i){return its_Actobj_s_select[i];}
	vector < double >	get_its_Actobj_s_select(){return its_Actobj_s_select;}
	double		get_its_Actobj_s(int i){return its_Actobj_s[i];}
	vector < double >		get_its_Actobj_s(){return its_Actobj_s;}

	double		get_its_ActLB_s_select(int i){return its_ActLB_s_select[i];}
	vector < double >		get_its_ActLB_s_select(){return its_ActLB_s_select;}
	double		get_its_ActLB_s(int i){return its_ActLB_s[i];}
	vector < double >	get_its_ActLB_s(){return its_ActLB_s;}


	int get_nb_apertures_per_sector_itsSectorApertures(int sector){return itsSectorApertures[sector].size();}
	int get_itsSectorApertures(int sector, int i){ return itsSectorApertures[sector][i];}
	vector < int > get_itsSectorApertures(int sector){return itsSectorApertures[sector];}

	double get_its_obj_s(int s) {return its_obj_s[s];}
	vector < double > get_its_obj_s() {return its_obj_s;}

	double get_its_obj() {return its_obj;}

	double get_its_obj_o(int s) {return its_obj_o[s];}
	vector < double > get_its_obj_o() {return its_obj_o;}

	double get_its_LB_s(int s) {return its_LB_s[s];}
	vector < double > get_its_LB_s() {return its_LB_s;}

	double get_its_LB_o(int s) {return its_LB_o[s];}
	vector < double > get_its_LB_o() {return its_LB_o;}

	double get_its_LB() {return its_LB;}

	double get_its_LB_s2(int s) {return its_LB_s2[s];}
	vector < double > get_its_LB_s2() {return its_LB_s2;}

 	bool  get_flag_update_LB() {return flag_update_LB;}
 	int  get_flag_skipPricing() {return flag_skipPricing;}

 	vector < DVHobj > & 			get_itsDVHObj(){return itsDVHObj;}
	vector < DVHobj > 	 			get_itsDVHObj_copy(){return itsDVHObj;}
	DVHobj &			 			get_itsDVHObj(int p){return itsDVHObj[p];}

	bool 				 			get_isOptimal(){return isOptimal;}
	bool 				 			get_isActive(){return isActive;}

	SpDoubleVec 		get_mpGamma(){return mpGamma;}
 	ColVector_double 	get_mpGamma_dense(){return mpGamma_dense;}
	vector <TwoDouble> 	get_gamma(){return gamma;}

	vector <Aperture> get_mpPoolApertures(){ return mpPoolApertures;}
	int				 get_size_mpPoolApertures(){ return mpPoolApertures.size();}

	// Appends an objective with its weight.
	void addItem(int itemID1, double itemWei);
	void set_ItemID(vector < int > v ){ itemID = v; }

	void add_itsApertures(int i){ itsApertures.push_back(i);}

	void add_itsSectorApertures(int sector, int aperture){itsSectorApertures[sector].push_back(aperture);}

	void set_its_obj(double v){its_obj = v;}
	void set_its_obj_s(int s, double v){its_obj_s[s] = v;}
	void set_its_obj_s(vector < double > v){its_obj_s = v;}

	void resize_its_obj_o(int _v) {its_obj_o.resize(_v, 0);}
	void set_its_obj_o(int s, double v){its_obj_o[s] = v;}
	void set_its_obj_o(vector < double > v){its_obj_o = v;}

	void set_its_LB(double v){its_LB = v;}

	void set_its_LB_s(int s, double v){its_LB_s[s] = v;}
	void set_its_LB_s(vector < double > v){its_LB_s = v;}

	void resize_its_LB_o(int _v) {its_LB_o.resize(_v, 0);}
	void set_its_LB_o(int s, double v){its_LB_o[s] = v;}
	void set_its_LB_o(vector < double > v){its_LB_o = v;}

	void set_its_LB_s2(int s, double v){its_LB_s2[s] = v;}
	void set_its_LB_s2(vector < double > v){its_LB_s2 = v;}

	void set_itemWeight(int i, double v){itemWeight[i] = v;}
	void set_itemWeight(vector < double > v){itemWeight = v;}
	void set_itemWeight_struct_s(int i, double v){itemWeight_struct_s[i] = v;}
	void set_itemWeight_struct_s(vector < double > v){itemWeight_struct_s = v;}
	void set_itemWeight_o(int i, double v){itemWeight_o[i] = v;}
	void set_itemWeight_o(vector < double > v){itemWeight_o = v;}

	void set_planID(int id){planID = id;}
	void set_its_dose_value( SpDoubleVec dose_value) {its_dose_value = dose_value;}

	void 	set_itsDVHObj(vector < DVHobj >  v){itsDVHObj = v;}

	void 	set_mpGamma(SpDoubleVec  v){mpGamma = v;}
	void 	set_mpGamma_dense(ColVector_double  v){mpGamma_dense = v;}

	void 	set_gamma(vector <TwoDouble>   v){gamma = v;}
	void 	set_isActive(bool v){isActive = v;}

	void	set_itsRun(int v){itsRun = v;}
	void	set_nbIterationn(int v){nbIteration = v;}

	void 	set_itsGap(double v){itsGap = v;}
	void 	set_itsGap_LPF(double v){itsGap_LPF = v;}
	void 	set_itsGapPercent_LPF(double v){itsGapPercent_LPF = v;}
	void 	set_itsTargetPhi(double v){itsTargetPhi = v;}

	void  		set_itsNorOverWeight(double v){ itsNorOverWeight= v;}
	void  		set_itsTumorOverWeight(double v){ itsTumorOverWeight= v;}
	void  		set_itsTumorUnderWeight(double v){ itsTumorUnderWeight= v;}

	void	set_itsFacets_active(vector < int > v){ itsFacets_active= v;}
	void  	set_itsFacets_active(int i, int v){ itsFacets_active[i];}
	void  	add_itsFacets_active(int v){ itsFacets_active.push_back(v);}
	void  	remove_itsFacets_active(int v){ itsFacets_active.erase(std::remove(itsFacets_active.begin(), itsFacets_active.end(), v), itsFacets_active.end());}
	void  	clear_itsFacets_active(){ itsFacets_active.clear();}

	void  	set_itsFacets_all(vector < int > v){ itsFacets_all = v;}
	void  	set_itsFacets_all(int i, int v){ itsFacets_all[i] = v;}
	void  	add_itsFacets_all(int v){ itsFacets_all.push_back(v);}
	void  	clear_itsFacets_all(){ itsFacets_all.clear();}
	// Derives the structure weights itemWeight / itemWeight_struct_s from itemWeight_o.
	void 	update_itsWeightsStruct_s_II(vector < int > itsActStructObj, vector <Object> & itsObjects);
	// Resets the aperture lists, target distance and facet lists.
	void 	clear(int nbSectors);
	// Removes facet v from the plan's facet lists.
	void 	remove_Facet(int v);

	void print();
	void print_weights();

	void set_mpPoolApertures(vector <Aperture> v){ mpPoolApertures = v;}

	void resize_its_Actobj_s(int _v) {its_Actobj_s.resize(_v, 0);}
	void set_its_Actobj_s(int i, double v) {its_Actobj_s[i] = v;}
	void set_its_Actobj_s(vector < double > v) {its_Actobj_s = v;}

	void set_flag_update_LB(bool v) {flag_update_LB = v;}
	void set_flag_skipPricing(int v) {flag_skipPricing = v;}

	void resize_its_Actobj_s_select(int _v) {its_Actobj_s_select.resize(_v, 0);}
	void set_its_Actobj_s_select(int i, double v) {its_Actobj_s_select[i] = v;}
	void set_its_Actobj_s_select(vector < double > v) {its_Actobj_s_select = v;}

	void resize_its_ActLB_s(int _v) {its_ActLB_s.resize(_v, 0);}
	void set_its_ActLB_s(int i, double v) {its_ActLB_s[i] = v;}
	void set_its_ActLB_s(vector < double > v) {its_ActLB_s = v;}

	void resize_its_ActLB_s_select(int _v) {its_ActLB_s_select.resize(_v, 0);}
	void set_its_ActLB_s_select(int i, double v) {its_ActLB_s_select[i] = v;}
	void set_its_ActLB_s_select(vector < double > v) {its_ActLB_s_select = v;}

	// Transfer of the BCG state between Plan and BCG
	// set
	void set_St(vector < int > v ) { St = v;}

	void set_f_dense(ColVector_double v ) { f_dense = v;}
	void set_grad_mpGamma_dense(ColVector_double v ) { grad_mpGamma_dense = v;}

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

	void set_itsDualValues (DualValues v) {itsDualValues = v;}

	void set_FW_dualGapEst_phi(double v){FW_dualGapEst_phi = v;}

	void set_isOptimal(bool v){isOptimal = v;}

	// get
	vector < int > get_St() { return  St;}

	ColVector_double get_f_dense() { return f_dense;}
	ColVector_double get_grad_mpGamma_dense() { return grad_mpGamma_dense;}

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

	DualValues  get_itsDualValues() {return itsDualValues; }
	double 		get_FW_dualGapEst_phi(){return FW_dualGapEst_phi;}

};

#endif
