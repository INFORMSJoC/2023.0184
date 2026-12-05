// All problem data of one run: the case configuration (structures, objectives,
// weight vectors of the initial plans), the CORT voxel grid and structure
// voxels, the beam angles with their dose-influence matrices, the parameters,
// and the list of plans (points of the Pareto front) built by PCG.
// Filled by readMyData_MOCG; .mat reading is in MatFileReader.cpp.

#ifndef MYDATA_H
#define MYDATA_H

#include <math.h>				/* Needed for ceil() prototype */
#include <omp.h>				/* to use openMP to read Data and also modelPricingGraph */

#include "wallTime.h"			/* Needed for time containing */
#include "outMat.h"				/* Needed for reading mat files */
#include "Tissue.h"				/* Tisses */
#include "Sector.h"				/* Sectors */
#include "Parameters.h"			/* problem and algorihm parameters */
#include "VoxelInTissue.h"		/* voxels in tissues */
#include "Plan.h"				/* Plan weights */
#include "Object.h"				/* Multi organ objectives */

#include "CplexCompat.h"
#include "ResultsDir.h"

class MyData
{
public:
	MyData(int argc, char ** argv);
	~MyData();

	// free the dose matrices (grand D and per-sector D)
	void delete_pointers();

	// accessors

	const 	unsigned int     	get_itscaseIdx(void) const { return itscaseIdx; }
			int            		get_itsNbSectors(void) const { return itsNbSectors; }

			int            		get_itsNbTissues(void) const { return itsNbTissues; }
	const 	int      			get_itsDiffDegree() const{ return itsDiffDegree;}

	const 	unsigned int		get_itsNbVoxels() const{ return itsNbVoxels;}
	const 	int	  				get_itsNbMaxTomorVoxels(){return itsNbMaxTomorVoxels;}
	const 	int	  				get_itsNbMaxNormalVoxels(){return itsNbMaxNormalVoxels;}
	const 	unsigned short int  get_itsNbFractions() const{ return itsNbFractions;}
	const   std::string			get_itsFolderName() const { return itsFolderName;}

			int *				get_itsNbDimVoxels() {return itsNbDimVoxels;}

	const 	int     			get_its_PS_surf_strategy(void) const { return its_PS_surf_strategy; }
	const 	double     			get_itsEpsilon_PS(void) const { return itsEpsilon_PS; }
	const 	double     			get_itsPhi_initial_PS(void) const { return itsPhi_initial_PS; }

	// GET pointer methods:
			Sector   & 		  				get_sector(int i) { return itsSector[i]; }
			VoxelInTissue &   				get_voxelInTissue(int i) { return itsVoxelInTissue[i]; }
	const 	Tissue   & 		  				get_tissue(int i) const { return itsTissue[i]; }
		 	Tissue   & 		  				get_tissue_mutable(int i)  { return itsTissue[i]; }
			vector <Tissue> & 				get_tissue()  { return itsTissue; }
			vector <Tissue> 				get_tissues()  { return itsTissue; }
	const 	Beam     & 		  				get_beam() const { return itsBeam; }
			Parameters & 	  				get_parameter () {return parameter;}
			vector <unsigned short int>  & 	get_tumorTissues(){return itsTumors;};
			vector <unsigned short int>  & 	get_normalTissues(){return itsNormalTissues;};

			DoseMatrixRoWMajor *			get_pGrandDoseDepos_Row() { return(pGrandDoseDepos_Row); }

			int 							get_GrandDoseDepos_maxCol(){return GrandDoseDepos_maxCol;}
			vector < DVHobj > & 			get_itsDVHObj(){return itsDVHObj;}
			vector < DVHobj > 	 			get_itsDVHObj_copy(){return itsDVHObj;}
			DVHobj &			 			get_itsDVHObj(int p){return itsDVHObj[p];}

	// accessors

	void 	set_itsDVHObj(vector < DVHobj >  v){itsDVHObj = v;}

	// read the configuration file and the CORT files of folder_name
	void 	readMyData_MOCG(const std::string & folder_name);

	void 	clear_AlgParam();	// clear the voxel-sampling bookkeeping of all voxels
	void	clearDVH();			// reset the achieved fraction of all DVH criteria

	int	   get_nbObjects(){return nbObjects;}

	int 	get_nbPlan(){return nbPlan;}
	int 	get_itsPlan_size(){return itsPlans.size();}
	Plan & 	get_itsPlans(int i) {return itsPlans[i];}
	Plan  	get_itsPlans_copy(int i) {return itsPlans[i];}
	vector < Plan > & 	get_itsPlans() {return itsPlans;}
	vector < Plan >  	get_itsPlans_copy() {return itsPlans;}

	vector < int > 	get_itsActStructObj(){return itsActStructObj;}
	int  	get_itsActStructObj(int v){return itsActStructObj[v];}

	int get_itsStructObj(int v){return itsStructObj[v];}
	ColVector_int get_itsStructObj(){return itsStructObj;}

	vector < Object > get_itsObjects(){return itsObjects;}
	Object get_itsObjects(int i){return itsObjects[i];}

	// build the dense D of every sector restricted to the sampled voxels
	void update_sector_pDoseDepos_dense(int nbVoxelAgg, SpIntVec & voxelOriginRepresentative_Int_j);
	// append a new PCG plan with weight vector new_Weight, copied from plan plan_close (shared columns, strategies 1x)
	void addPlan_sharedColumns(int plan_close, ColVector_double new_Weight);
	// append a new PCG plan with weight vector new_Weight, copied from blockedPlan (the plan with only the initial aperture; independent columns, strategies 2x)
	void addPlan_independentColumns(ColVector_double new_Weight, Plan & blockedPlan);

protected:

	// initial parameters
	unsigned short int  				itscaseIdx;				 // case (argument 2): 5 = prostate, 6 = head-and-neck

	int									its_PS_surf_strategy; 	// PCG strategy (argument 7): 10/20 depth, 11/21 breadth, 12/22 Fixed-Weight; 1x shared, 2x independent columns
	double 								itsEpsilon_PS;			// target approximation error epsilon
	double 								itsPhi_initial_PS;		// initial target distance phi0

	unsigned short int       			itsNbSectors;     		// number of beam angles

	unsigned short int       			itsNbTissues;     		// number of tissues
	unsigned short int       			itsNbFractions;    		// number of fractions (days) patient should attend; it depends on max 2 Gy radiation required
	unsigned int			 			itsNbVoxels;			// total number of voxels in the CORT grid = rows of D
	unsigned int			 			itsNbMaxTomorVoxels;	// sum of the voxel counts of the targets (body excluded; overlaps counted twice)
	unsigned int			 			itsNbMaxNormalVoxels;	// sum of the voxel counts of the healthy structures (body excluded; overlaps counted twice)
	int						 			itsNbDimVoxels[3];		// number of Voxels in x , y , and z dimensions respeectively
	unsigned short int       			itsDiffDegree;    		// degrees between two adjacent beam angles


	vector <unsigned short int>       	itsTumors;     			// indices of the target structures
	vector <unsigned short int>       	itsNormalTissues;     	// indices of the healthy structures

	// big structures
	Beam								 itsBeam;				// common beamlet grid of all beam angles
	vector <Sector>						 itsSector;				// beam angles: beamlets, D matrix, ...
	vector <Tissue>						 itsTissue;				// charact. of tissues; included voxels, tumor or normal, ...
	vector <VoxelInTissue>				 itsVoxelInTissue;		// charact. of voxels; involved tissues, ...
	Parameters 							 parameter;				// problem and algorithm parameters
	vector < vector < vector < int > > > itsVoxelInPosXYZ;  	// 1-based index of the structure voxel at grid position (X, Y, Z); -2 if none

	SpDoubleVec 						 itsVoxelNormalTissueWeight;  // weight of the healthy structure assigned to each voxel

	DoseMatrixRoWMajor					 *pGrandDoseDepos_Row;  // sum over the beam angles of their D matrices (voxels x max nb beamlets), row major; used for voxel clustering

	int 								 GrandDoseDepos_maxCol;	// max number of beamlets of a beam angle
	int 								 GrandDoseDepos_reserve;	// non-zeros reserved for the grand D matrix

	vector < DVHobj > 					itsDVHObj;			// DVH evaluation criteria of all structures
	vector < Object >					itsObjects;			// objectives (groups of structures)
	int 								nbObjects;			// number of objectives (2 for PCG)

	ColVector_int 						itsStructObj;		// objective group of each structure (0: none)
	vector < int > 						itsActStructObj;	// structures that belong to an objective

	std::string							itsFolderName;
	std::string							itsConfigFile;		// optional path of the case configuration file (argv[11])

	short int 	nbPlan;				// number of plans (weight vectors) in the configuration file
	vector < Plan > itsPlans;		// plans: initial ones from the configuration file, then those added by PCG

private:
	// auxiliary
	void calcul_XYMinMax(int curr_sector, vector <outMat> & myOutmat);		// register the beamlets of a beam angle and enlarge the beamlet-grid bounding box
	void calcul_nbTumNorVox();					// voxel counts of targets and healthy structures
	void calcul_borderOfVoxelInTissue();		// border / interior flag of every structure voxel
	void fill_VoxelInTissue();					// per-voxel structure membership (itsVoxelInTissue)
	void read_GeneralInfo_MOCG (const std::string & file_name);					// reading the case configuration file

	void read_CTVOXEL_Info(const std::string & file_name);					// reading CTVOXEL_INFO.txt (grid dimensions)
	int readMat(const std::string & file_name, vector <outMat>& myOutmat);	// dense variables of a .mat file (MatFileReader.cpp)
	int readSparseMat(const std::string & file_name, std::size_t nzmax, DoseMatrix **pDoseDepos, DoseMatrix **pDoseDeposTotal);	// sparse D of one beam angle (MatFileReader.cpp)

};

#endif
