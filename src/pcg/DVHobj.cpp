#include "DVHobj.h"

DVHobj::DVHobj(int tissue, bool OL, double dose, double desireFrac, double desireFracFinal)
{
	itsTissue = tissue;
	itsOverLower = OL;
	itsDose = dose;
	itsDesireFrac = desireFrac;
	itsDesireFracFinal = desireFracFinal;
}

DVHobj::DVHobj(void)
{
}

DVHobj::~DVHobj(void)
{
}

// Prints the criterion and the achieved fraction to stdout.
void DVHobj::print()
{
	std::cout << "tissue = " << itsTissue << "  0/1  over/lower = " << itsOverLower
				<< "  dose = " << itsDose << "  desired Fraction = " << itsDesireFrac
				<< "  Actual Fraction = " << itsActFrac <<std::endl;
}

// Writes the criterion and the achieved fraction to a log file.
void DVHobj::print(std::ofstream & BCG_DetailsFile)
{
	BCG_DetailsFile << "\t tissue = " << itsTissue << "\t 0/1  over/lower = " << itsOverLower
				<< "\t dose = " << itsDose << "\t desired Fraction = " << itsDesireFrac
				<< "\t Actual Fraction = " << itsActFrac << "\n";
}

// Returns 1 if the achieved fraction satisfies the final desired fraction, 0 otherwise.
bool DVHobj::evaluateFinal()
{
	bool flag_staisfied = 1;

	if (  (itsOverLower == 0 && itsActFrac  >= itsDesireFracFinal) ||
		  (itsOverLower == 1 && itsActFrac  <= itsDesireFracFinal)  )
	{
		flag_staisfied = 0;
	}
	return flag_staisfied;
}

// Violation of the desired fraction (0 if the criterion is met).
double DVHobj::calcul_diff()
{
	int i = (itsOverLower == false ? 0 : 1);

	return ((i == 0) ? std::max(itsActFrac - itsDesireFrac, 0.0) : std::max(itsDesireFrac - itsActFrac, 0.0));

}
