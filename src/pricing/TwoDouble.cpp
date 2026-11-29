#include "TwoDouble.h"

TwoDouble::TwoDouble(double _v1, double _v2, int i)
{
	indexInDVH = i;
	v1 = _v1;
	v2 = _v2;
}

TwoDouble::TwoDouble(double _v1, double _v2)
{
	v1 = _v1;
	v2 = _v2;
}

TwoDouble::TwoDouble(double _v1)
{
	v1 = _v1;
}

TwoDouble::TwoDouble(void)
{

}

TwoDouble::~TwoDouble(void)
{
}
