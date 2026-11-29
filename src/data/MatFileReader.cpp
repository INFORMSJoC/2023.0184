#include <stdexcept>
// Reading the CORT MATLAB (.mat) files.
// The CORT dataset (Craft et al. 2014) stores, per beam angle,
//   Gantry<g>_Couch<c>_D.mat        sparse dose-influence matrix D (voxels x beamlets, Gy/MU)
//   Gantry<g>_Couch<c>_BEAMINFO.mat beamlet count, non-zeros and beamlet (x, y) positions
// and, per structure, <name>_VOILIST.mat with the 1-based voxel indices.
// The original code (2019-2023) read these with the proprietary MATLAB
// MAT-file API (mat.h / libmat / libmx: matOpen, matGetNextVariable,
// mxGetPr, mxGetIr, mxGetJc, ...). This file provides the same two
// functions on top of the open-source matio library
// (https://github.com/tbeu/matio, BSD-2-Clause), which reads MAT v4/v5/v7
// and, when built with HDF5, v7.3 files. The values, the variable order and
// the construction of the sparse dose matrices are unchanged.

#include "MyData.h"
#include <matio.h>

namespace {

// Copy the numeric payload of a dense matio variable into doubles.
template <typename T>
void toDouble(const void *data, std::size_t n, std::vector<double> & out)
{
	const T *p = static_cast<const T *>(data);
	out.resize(n);
	for (std::size_t i = 0; i < n; i++) out[i] = double(p[i]);
}

bool denseToDouble(const matvar_t *v, std::vector<double> & out)
{
	const std::size_t n = v->dims[0] * (v->rank > 1 ? v->dims[1] : 1);
	switch (v->class_type) {
		case MAT_C_DOUBLE: toDouble<double>(v->data, n, out);        return true;
		case MAT_C_SINGLE: toDouble<float>(v->data, n, out);         return true;
		case MAT_C_INT8:   toDouble<mat_int8_t>(v->data, n, out);    return true;
		case MAT_C_UINT8:  toDouble<mat_uint8_t>(v->data, n, out);   return true;
		case MAT_C_INT16:  toDouble<mat_int16_t>(v->data, n, out);   return true;
		case MAT_C_UINT16: toDouble<mat_uint16_t>(v->data, n, out);  return true;
		case MAT_C_INT32:  toDouble<mat_int32_t>(v->data, n, out);   return true;
		case MAT_C_UINT32: toDouble<mat_uint32_t>(v->data, n, out);  return true;
		case MAT_C_INT64:  toDouble<mat_int64_t>(v->data, n, out);   return true;
		case MAT_C_UINT64: toDouble<mat_uint64_t>(v->data, n, out);  return true;
		default: return false;
	}
}

} // namespace

/* Read every dense variable of a .mat file, in file order, into myOutmat.
   Callers index the variables by position (e.g. BEAMINFO entry 0 = number of
   beamlets, 3/4 = beamlet x/y), exactly as with matGetNextVariable. */
int MyData::readMat(const std::string & file_name, vector <outMat>& myOutmat)
{
	mat_t *mat = Mat_Open(file_name.c_str(), MAT_ACC_RDONLY);
	if (mat == NULL)
		throw std::runtime_error("cannot open " + file_name + " (check the CORT data folder)");
	int ndir = 0;
	matvar_t *v;
	std::vector<double> values;
	while ((v = Mat_VarReadNext(mat)) != NULL) {
		if (v->isComplex || !denseToDouble(v, values)) {
			const std::string name = v->name ? v->name : "?";
			Mat_VarFree(v);
			Mat_Close(mat);
			throw std::runtime_error("unsupported variable '" + name + "' in " + file_name);
		}
		const std::size_t mrows = v->dims[0];
		const std::size_t ncols = v->rank > 1 ? v->dims[1] : 1;
		myOutmat.push_back(outMat(values.data(), ncols, mrows, v->name ? v->name : ""));
		Mat_VarFree(v);
		ndir++;
	}
	Mat_Close(mat);
	return ndir;
}

/* Read the sparse dose-influence matrix D of one beam angle.
   pDoseDeposTotal receives all entries; pDoseDepos only the entries of voxels
   whose structures have a non-zero total weight (zero-weight structures,
   e.g. unused body voxels, are excluded from the optimization model). */
int MyData::readSparseMat(const std::string & file_name, std::size_t nzmax, DoseMatrix ** pDoseDepos, DoseMatrix ** pDoseDeposTotal)
{
	mat_t *mat = Mat_Open(file_name.c_str(), MAT_ACC_RDONLY);
	if (mat == NULL)
		throw std::runtime_error("cannot open " + file_name + " (check the CORT data folder)");
	int ndir = 0;
	matvar_t *v;
	while ((v = Mat_VarReadNext(mat)) != NULL) {
		if (v->class_type != MAT_C_SPARSE || v->isComplex) {
			const std::string name = v->name ? v->name : "?";
			Mat_VarFree(v);
			Mat_Close(mat);
			throw std::runtime_error("expected a real sparse matrix in " + file_name + " (variable '" + name + "')");
		}
		const mat_sparse_t *sp = static_cast<const mat_sparse_t *>(v->data);
		const double *thelist = static_cast<const double *>(sp->data);
		const std::size_t mrows = v->dims[0];
		const std::size_t ncols = v->dims[1];

		std::vector<TripletDose> tripletList, tripletListTotal;
		tripletList.reserve(nzmax);
		tripletListTotal.reserve(nzmax);

		int counter = 0;
		for (std::size_t j = 0; j < ncols; j++)
			for (int k = int(sp->jc[j]); k < int(sp->jc[j + 1]); k++) {
				const int voxelIdx = int(sp->ir[k]);
				double voxelWeight = 0;
				for (int tissIdx = 0; tissIdx < itsVoxelInTissue[voxelIdx].get_nbTisuue(); tissIdx++) {
					const int tissueOrder = itsVoxelInTissue[voxelIdx].get_tissue(tissIdx);
					voxelWeight += itsTissue[tissueOrder].get_itsWeight();
				}
				if (voxelWeight != 0)
					tripletList.push_back(TripletDose(voxelIdx, int(j), thelist[counter]));
				tripletListTotal.push_back(TripletDose(voxelIdx, int(j), thelist[counter]));
				counter++;
			}

		*pDoseDepos = new DoseMatrix(int(mrows), int(ncols));
		(*pDoseDepos)->setFromTriplets(tripletList.begin(), tripletList.end());
		*pDoseDeposTotal = new DoseMatrix(int(mrows), int(ncols));
		(*pDoseDeposTotal)->setFromTriplets(tripletListTotal.begin(), tripletListTotal.end());

		Mat_VarFree(v);
		ndir++;
	}
	Mat_Close(mat);
	return ndir;
}
