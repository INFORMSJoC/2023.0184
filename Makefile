# Convenience wrapper around CMake and the experiment scripts.
#
#   make                         build ./build/pcg (no CPLEX)
#   make CPLEX=/opt/ibm/ILOG/CPLEX_Studio1262   build with the CPLEX baseline
#   make sample                                 quick run on the prostate sample in data/sample (~7 min)
#   make check  [PROSTATE=<dir>] HN=<dir>       verify the CORT data folders
#   make pcg-prostate                           Table 4 / Figures 7-9 (data/prostate)
#   make pcg-hn       HN=<dir>                  Table 5 / Figures 10-12
#   make single-prostate                        Table 2 (SC2); SC=SC1 or SC3 for Appendix H
#   make single-hn       HN=<dir>               Table 3 (SC2); SC=SC1 or SC3 for Appendix H
#   make clean

# Settings; "?=" gives a default that can be overridden on the command line,
# e.g.  make single-hn HN=<dir> THREADS=8 ALGS=bcg SC=SC3
# build folder
BUILD   ?= build
# Prostate case folder: the full case is included in data/prostate
PROSTATE ?= data/prostate
# OpenMP threads per run (paper: 5)
THREADS ?= 5
# CPLEX installation folder; empty = build without CPLEX (optional, licensed)
CPLEX   ?=
# Algorithms run by single-prostate / single-hn (Tables 2-3: CG-BCG vs CG-FW vs CPLEX);
# cplex is included only when CPLEX is set. PCG runs always use CG-BCG.
ALGS    ?= $(if $(CPLEX),bcg fw cplex,bcg fw)
# Weight scenario of single-prostate / single-hn: SC2 = Tables 2-3 (data/configs/<case>_weighted.txt),
# SC1 or SC3 = Appendix H (configuration written from the Appendix G weights)
SC      ?= SC2
CMAKE_FLAGS = -DCMAKE_BUILD_TYPE=Release $(if $(CPLEX),-DPCG_WITH_CPLEX=ON -DCPLEX_STUDIO_DIR=$(CPLEX))

.PHONY: all build sample check pcg-prostate pcg-hn single-prostate single-hn clean

all: build

build:
	cmake -S . -B $(BUILD) $(CMAKE_FLAGS)
	cmake --build $(BUILD) -j

sample: build
	scripts/run_sample.sh results/raw/sample $(THREADS)

check:
	@if [ -n "$(PROSTATE)" ]; then python3 scripts/tools/check_config.py data/configs/prostate_pcg.txt $(PROSTATE); fi
	@if [ -n "$(HN)" ]; then python3 scripts/tools/check_config.py data/configs/hn_pcg.txt $(HN); fi

pcg-prostate: build
	scripts/run_pcg.sh prostate $(PROSTATE) results/raw/prostate_pcg $(THREADS)

pcg-hn: build
	scripts/run_pcg.sh hn $(HN) results/raw/hn_pcg $(THREADS)

single-prostate: build
	scripts/run_single_objective.sh prostate $(PROSTATE) results/raw/prostate_single $(THREADS) "$(ALGS)" $(SC)

single-hn: build
	scripts/run_single_objective.sh hn $(HN) results/raw/hn_single $(THREADS) "$(ALGS)" $(SC)

clean:
	rm -rf $(BUILD)
