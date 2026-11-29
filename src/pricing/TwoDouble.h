// Small value holder (v1, v2, v3, index). Used for
//   DVH criteria of a Tissue: (dose, volume %, index in MyData::itsDVHObj);
//   column intensities in BCG::gamma: v1 = intensity, (v2, v3) = lower/upper bound.

#ifndef TWODOUBLE_H
#define TWODOUBLE_H

class TwoDouble
{
	int 	indexInDVH;
	double 	v1;
	double 	v2;
	double 	v3;

public:

	TwoDouble(double _v1, double _v2, int i);
	TwoDouble(double _v1, double _v2);
	TwoDouble(double _v1);
	TwoDouble(void);
	~TwoDouble(void);

	double getV1(){return v1;}
	double getV2(){return v2;}

	int get_indexInDVH(){return indexInDVH;}

	void setV1(double i) { v1 = i;}
	void setV2(double i) { v2 = i;}
	void setV3(double i) { v3 = i;}
	void setLBUB(double i, double j) { v2 = i; v3 = j;}

};

#endif
