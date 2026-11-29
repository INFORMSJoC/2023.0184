// Pareto Column Generation (PCG) for bi-objective IMRT direct aperture optimization.
//
// Accompanies: M. Mahnam, H. E. Romeijn, M. Gendreau,
// "A bi-objective column-generation approach for Pareto front approximation
// in direct aperture optimization", INFORMS Journal on Computing (2023.0184).
//
// Usage (see README.md and docs/parameters.md):
//
//   pcg --data <dir> --case <prostate|hn> --config <file> [options]
//
//   --data DIR         folder with the CORT .mat files of the case (and CTVOXEL_INFO.txt)
//   --case C           prostate or hn (head-and-neck)
//   --config FILE      case configuration (data/configs/*.txt). Several weight vectors:
//                      PCG / Fixed-Weight; one weight vector: the weighted problem is
//                      solved for that weight vector only (Section 7.2)
//   --algorithm A      bcg (CG-BCG, default) | fw (CG-FW) | cplex (CG with a CPLEX RMP).
//                      PCG and Fixed-Weight always use CG-BCG; fw and cplex are the
//                      comparison methods of Section 7.2 and need a single weight vector
//   --strategy S       breadth (default) | depth (approximate sandwich) | fixed-weight
//   --columns K        shared (default) | independent
//   --epsilon E        target approximation error (default 10)
//   --phi0 P           initial target distance of the breadth strategy (default 200)
//   --rho R            reduction rate of the target distance, breadth strategy (default 0.5)
//   --time-limit T     wall-clock limit in seconds (default 3600)
//   --threads N        OpenMP threads (default 5)
//   --series N         numeric run label used in output file names (default 8075)
//   --max-iterations N limit on the column-generation iterations over the whole run (default 0:
//                      no limit). Unlike the time limit, it gives the same result on any computer

#include <iostream>
#include <fstream>
#include <cstdlib>
#include <cstdio>
#include <cerrno>
#include <map>
#include <string>
#include <vector>

#include "PCGSolver.h"
#include "ResultsDir.h"
#include <sys/stat.h>

// Parse a whole decimal integer in [lo, hi]; false on any other text.
static bool parseIntInRange(const std::string & text, long lo, long hi, long & value)
{
	char * end = nullptr;
	errno = 0;
	value = std::strtol(text.c_str(), &end, 10);
	return !text.empty() && *end == '\0' && errno == 0 && value >= lo && value <= hi;
}

// Number of treatment plans (weight vectors) of a configuration file: the integer that
// follows the "%_nb_Treatment_Plans" token. Returns -1 if it cannot be found.
static int countPlansInConfig(const std::string & file_name)
{
	std::ifstream fin(file_name);
	std::string word;
	while (fin >> word)
		if (word == "%_nb_Treatment_Plans") {
			int n = -1;
			return (fin >> n) ? n : -1;
		}
	return -1;
}

static void printUsage(const char * prog)
{
	std::cerr << "usage: " << prog << " --data <dir> --case <prostate|hn> --config <file>\n"
	             "       [--algorithm bcg|fw|cplex] [--strategy breadth|depth|fixed-weight]\n"
	             "       [--columns shared|independent] [--epsilon 10] [--phi0 200] [--rho 0.5]\n"
	             "       [--time-limit 3600] [--threads 5] [--series 8075] [--max-iterations 0]\n";
}

// Translate the named options into the internal argument list read by MyData / Parameters:
// [1] data dir, [2] case 5|6, [3] 0, [4] 1 (fixed), [5] algorithm 1 fw | 2 bcg | 3 cplex,
// [6] series, [7] strategy code (1x shared / 2x independent columns; x = 0 depth, 1 breadth,
// 2 Fixed-Weight), [8] epsilon, [9] phi0, [10] rho, [11] config, [12] time limit, [13] threads,
// [14] maximum number of CG iterations (0: no limit).
// Returns false (after printing a message) on an invalid option.
static bool buildPositionalArgs(int argc, char ** argv, std::vector<std::string> & out)
{
	std::map<std::string, std::string> opt = {
		{"algorithm", "bcg"}, {"strategy", "breadth"}, {"columns", "shared"},
		{"epsilon", "10"}, {"phi0", "200"}, {"rho", "0.5"},
		{"time-limit", "3600"}, {"threads", "5"}, {"series", "8075"}, {"max-iterations", "0"}};
	const char * known[] = {"data", "case", "config", "algorithm", "strategy", "columns", "epsilon",
	                        "phi0", "rho", "time-limit", "threads", "series", "max-iterations"};
	for (int i = 1; i < argc; i++) {
		std::string key = argv[i];
		if (key == "-h" || key == "--help") return false;
		if (key.rfind("--", 0) != 0 || i + 1 >= argc) {
			std::cerr << "unexpected argument: " << key << "\n";
			return false;
		}
		key = key.substr(2);
		bool ok = false;
		for (const char * k : known) ok = ok || key == k;
		if (!ok) { std::cerr << "unknown option --" << key << "\n"; return false; }
		opt[key] = argv[++i];
	}
	for (const char * req : {"data", "case", "config"})
		if (!opt.count(req)) { std::cerr << "missing --" << req << "\n"; return false; }

	const std::string c = opt["case"], a = opt["algorithm"], s = opt["strategy"], k = opt["columns"];
	const char * caseId = (c == "prostate" || c == "5") ? "5" : (c == "hn" || c == "6") ? "6" : nullptr;
	const char * algId  = a == "fw" ? "1" : a == "bcg" ? "2" : a == "cplex" ? "3" : nullptr;
	const int    sBase  = s == "depth" ? 0 : s == "breadth" ? 1 : s == "fixed-weight" ? 2 : -1;
	const int    kBase  = k == "shared" ? 10 : k == "independent" ? 20 : -1;
	if (!caseId) { std::cerr << "--case must be prostate or hn\n"; return false; }
	if (!algId)  { std::cerr << "--algorithm must be bcg, fw or cplex\n"; return false; }
	if (sBase < 0) { std::cerr << "--strategy must be breadth, depth or fixed-weight\n"; return false; }
	if (kBase < 0) { std::cerr << "--columns must be shared or independent\n"; return false; }
	long n;
	if (!parseIntInRange(opt["threads"], 1, 1024, n))  { std::cerr << "--threads must be an integer from 1 to 1024\n"; return false; }
	if (!parseIntInRange(opt["series"], 0, 65535, n))  { std::cerr << "--series must be an integer from 0 to 65535\n"; return false; }

	out = {argv[0], opt["data"], caseId, "0", "1", algId, opt["series"],
	       std::to_string(kBase + sBase), opt["epsilon"], opt["phi0"], opt["rho"],
	       opt["config"], opt["time-limit"], opt["threads"], opt["max-iterations"]};
	return true;
}

int main(int argcIn, char ** argvIn)
{
	// Named options -> internal argument list (see buildPositionalArgs).
	std::vector<std::string> args;
	if (!buildPositionalArgs(argcIn, argvIn, args)) { printUsage(argvIn[0]); return 1; }
	std::vector<char *> argvVec;
	for (std::string & a : args) argvVec.push_back(&a[0]);
	argvVec.push_back(nullptr);
	const int argc = int(args.size());
	char ** argv = argvVec.data();

#ifndef PCG_WITH_CPLEX
	if (atoi(argv[5]) == 3) {   // check before the (long) data reading
		std::cerr << "--algorithm cplex needs a build with CPLEX (make CPLEX=<CPLEX Studio folder>)\n";
		return 1;
	}
#endif

	const int caseIdx = atoi(argv[2]);
	if (caseIdx != 5 && caseIdx != 6) {
		std::cerr << "case must be 5 (prostate) or 6 (head-and-neck)\n";
		return 1;
	}

	// PCG / Fixed-Weight (several weight vectors) need CG-BCG: check before the (long) data reading
	if (atoi(argv[5]) != 2 && countPlansInConfig(argv[11]) > 1) {
		std::cerr << "PCG and Fixed-Weight use CG-BCG (--algorithm bcg). CG-FW and CPLEX solve "
		             "one weight vector: use a configuration with a single weight vector." << std::endl;
		return 1;
	}

	mkdir(pcgResultsDir(), 0755);   // output folder (PCG_RESULTS_DIR, default ../Results)

	bool   solved = false;
	double tStart = getWallTime(), tTotal = 0;

	try
	{
		MyData myData(argc, argv);
		myData.readMyData_MOCG(argv[1]);
		// A configuration with a single weight vector solves the weighted problem for that
		// vector (Tables 2-3 / Appendix H); with several weight vectors PCG or Fixed-Weight runs.
		myData.get_parameter().set_flag_ParetoSurface(myData.get_nbPlan() > 1);
		if (myData.get_nbPlan() > 1 && atoi(argv[5]) != 2) {
			// PCG and Fixed-Weight need the per-objective lower bounds of CG-BCG; CG-FW and
			// CPLEX are the single-weight-vector comparison methods.
			std::cerr << "PCG and Fixed-Weight use CG-BCG (--algorithm bcg). CG-FW and CPLEX solve "
			             "one weight vector: use a configuration with a single weight vector." << std::endl;
			return 1;
		}
		printf("Total Reading Data Time = %.2f \n", getWallTime() - tStart);

		double  compTime = 0;
		bool    quality = 1;
		int     nbIterations = -1;
		int     nbExtremePareto = -1, nbExtremeCols = -1;
		double  facetMaxGap = -1, facetMaxGapPercent = -1;
		vector < DVHobj > & points = myData.get_itsDVHObj();

		// Initial plans, then the PCG loop (Algorithm 1) or a single CG run.
		PCGSolver myProblem(myData);
		myProblem.setInitialArguments(myData);

		solved = myProblem.solve(myData, quality, points, compTime,
		                         nbIterations, nbExtremePareto, nbExtremeCols,
		                         facetMaxGap, facetMaxGapPercent);

		// One summary row per run, appended to <results dir>/MainResults.log
		std::ofstream mainResults(std::string(pcgResultsDir()) + "/MainResults.log", std::ofstream::out | std::ofstream::app);
		if (mainResults.is_open()) {
			for (int a = 2; a <= 9; a++)
				mainResults << (a == 2 ? "\n" : "") << argv[a] << "\t";
			const int pcgStrategy = atoi(argv[7]);
			mainResults << (pcgStrategy < 20 ? "\t Shared" : "\t Unshared");
			if (myData.get_nbPlan() == 1)
				mainResults << "\t Single weight vector \t ";
			else if (pcgStrategy == 10 || pcgStrategy == 20)
				mainResults << "\t Depth (Sandwich) \t ";
			else if (pcgStrategy == 12 || pcgStrategy == 22)
				mainResults << "\t Fixed-Weight" << "\t" << argv[10];
			else
				mainResults << "\t Breadth (PCG)" << "\t" << argv[10];
			mainResults << "\t" << compTime
			            << "\t" << compTime / 3600
			            << "\t" << nbIterations
			            << "\t" << nbExtremePareto
			            << "\t" << nbExtremeCols
			            << "\t" << facetMaxGap
			            << "\t" << facetMaxGapPercent;
		}

		tTotal = getWallTime() - tStart;
		myData.delete_pointers();
	}
	catch (const std::exception & e)
	{
		std::cerr << "\nError: " << e.what() << "\n";
		return 1;
	}
	catch (...)
	{
		std::cerr << "\n Unhandled exception during the run.\n";
		return 1;
	}

	if (solved) {
		std::cout << "*********************************** \n";
		std::cout << "The problem is solved successfully! \n";
		printf("Total Time = %.2f \n", tTotal);
		std::cout << "*********************************** \n";
		return 0;
	}
	std::cerr << "\nThe run did not finish successfully (see the logs in " << pcgResultsDir() << ").\n";
	return 1;
}
