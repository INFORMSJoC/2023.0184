#include "TwoInt.h"

TwoInt::TwoInt(int _v1, int _v2)
{
	v1 = _v1;
	v2 = _v2;
}

TwoInt::TwoInt(void)
{

}
TwoInt::~TwoInt(void)
{
}

void TwoInt::print()
{
	std::cout << "V1 = " << v1 << "\t V2 = " << v2 << std::endl;
}
