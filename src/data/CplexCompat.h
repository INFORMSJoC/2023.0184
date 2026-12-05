#ifndef CPLEXCOMPAT_H
#define CPLEXCOMPAT_H

// Optional IBM ILOG CPLEX include; provides `using namespace std` either way.
//
// IBM ILOG CPLEX is only needed for the "CG with CPLEX" baseline
// (algorithm 3, Tables 2-3 / Appendix H of the paper). CG-BCG, CG-FW and the
// whole PCG algorithm are implemented in plain C++ and do not need it.
//
// Build with -DPCG_WITH_CPLEX (CMake option PCG_WITH_CPLEX=ON) to enable the
// CPLEX restricted master problem. Without it, selecting algorithm 3 stops
// with an error message.

#ifdef PCG_WITH_CPLEX
	#include <ilcplex/ilocplex.h>
	ILOSTLBEGIN          // == using namespace std; (as in the original code)
#else
	#include <iostream>
	#include <fstream>
	#include <vector>
	#include <string>
	using namespace std;
#endif

#endif
