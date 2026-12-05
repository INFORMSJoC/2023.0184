#ifndef RESULTSDIR_H
#define RESULTSDIR_H

// Output folder for all log/result files.
// Set with the environment variable PCG_RESULTS_DIR; the default "../Results"
// is the location used by the original runs (relative to the working dir).

#include <cstdlib>
#include <string>

// result folder name, read once
inline const char * pcgResultsDir()
{
	static const std::string dir = std::getenv("PCG_RESULTS_DIR") ? std::getenv("PCG_RESULTS_DIR") : "../Results";
	return dir.c_str();
}

#endif
