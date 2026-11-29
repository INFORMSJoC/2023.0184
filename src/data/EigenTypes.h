// Eigen type aliases used throughout the code: sparse dose-influence
// matrices (D, column- and row-major), sparse/dense vectors and matrices,
// and 2-D geometry types (lines and points in objective space).

#ifndef EIGENTYPES_H
#define EIGENTYPES_H

#include <Eigen/Sparse>
#include <Eigen/Dense>
#include <Eigen/Geometry>

//Sparse
typedef Eigen::SparseMatrix<double> DoseMatrix;   							// A column-major sparse matrix type of double
typedef Eigen::SparseMatrix<double,Eigen::RowMajor> DoseMatrixRoWMajor;     // A row-major sparse matrix type of double

typedef Eigen::Triplet<double> TripletDose;									// to fill the matrix by double

typedef Eigen::SparseVector <bool> SpBoolVec;								// A column sparse vector of type bool
typedef Eigen::SparseVector <int, Eigen::RowMajor> SpIntVec;				// A row sparse vector of type int
typedef Eigen::SparseVector <double> SpDoubleVec;							// A column sparse vector of type double

//Dense
typedef Eigen::RowVectorXd RowVector_double;			// A dense row vector of double
typedef Eigen::VectorXd ColVector_double;			// A dense column vector of double
typedef Eigen::VectorXi ColVector_int;			// A dense array of int
typedef Eigen::MatrixXd densMatrix_double;
typedef Eigen::Matrix <double,Eigen::Dynamic,Eigen::Dynamic, Eigen::RowMajor> densMatrix_double_RowMajor;

typedef Eigen::Matrix <bool,Eigen::Dynamic,Eigen::Dynamic> densMatrix_bool;

// Geometry
typedef Eigen::Hyperplane<double,2> Line2;
typedef Eigen::Vector2d Vec2;

#endif
