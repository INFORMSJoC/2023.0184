# Renamed functions

Functions of the original code (tag `paper-original-2023`) whose names carried version
numbers or described an older model, and their names in this archive.

| Original | Now |
|---|---|
| class `DLTOProblem` (`src/pcg/DLTOProblem.*`, name from the VMAT code) | class `PCGSolver` (`src/pcg/PCGSolver.*`) |
| `Aperture::itsArcIntensity`, `set_/get_itsArcIntensity` | `itsIntensity`, `set_/get_itsIntensity` |
| `nbNewArcs`, `flag_arcAdd` (BCG) | `nbNewColumns`, `flag_columnAdd` |
| `Sector::fill_itsMatBeam_itsBeamletInSector` | `fill_itsMatBeam` |
| `deltaF_*_DLTO` (arguments of the BCG steps) | `deltaF_*_out` |
| `add_aperture_D3_Total` | `prepareApertureColumn_allVoxels` |
| `add_aperture_D3` | `prepareApertureColumn` |
| `add_aperture_MOCG4_Total` | `addApertureColumn_allVoxels` |
| `add_aperture_MOCG4` | `addApertureColumn` |
| `add_aperture_MOCG5_Total` | `addApertureColumn_allVoxels_CPLEX` |
| `add_aperture_MOCG5` | `addApertureColumn_CPLEX` |
| `build_MOCG2` | `buildRMP` |
| `build_MOCG3` | `buildRMP_CPLEX` |
| `fill_Tumor_mp_Con_vLow_j4` | `registerSampledVoxels` |
| `fill_Tumor_mp_Con_vLow_j5` | `registerSampledVoxels_CPLEX` |
| `get_nbNonZeroGamma2` | `cleanAndCountNonZeroIntensities` |
| `transfer_voxelDoseZ5` | `computeDoseAllVoxels` |
| `transfer_voxelDoseZ4` | `computeDoseAllVoxels_CPLEX` |
| `initialAggregation2` | `sampleVoxels` |
| `initial_KMEANS_Aggregation2` | `setClusterRepresentatives` |
| `reportDVH_plan3` | `writeDVHValues` |
| `reDefineObj_MOCG2_PS` | `setPlanObjective_denseOnly` |
| `reDefineObj_MOCG2` | `setPlanObjective` |
| `reDefineObj_MOCG3` | `setPlanObjective_CPLEX` |
| `geradian_function6` | `computeGradient` |
| `geradian_function7` | `computeGradient_perObjective` |
| `dual_function4` | `computePricingDuals` |
| `objectivefunction3` | `evaluateObjective` |
| `FinalObjectivefunction5` | `updateViolationsAndObjective` |
| `lineSearch14_bisection` | `lineSearchBisection` |
| `lineSearch14_function` | `lineSearchDerivative` |
| `updateArcs2_PS` | `resetBoundsForLoadedPlan` |
| `updateArcs2` | `resetRMP` |
| `updateArcs3` | `resetRMP_CPLEX` |
| `print_voxelAgg2` | `writeVoxelSample` |
| `solveBCG_MOCG112` | `bcgStep_beforePricing` |
| `solveBCG_MOCG134` | `bcgStep_afterPricing` |
| `solveBCG_FrankWolf112` | `fwStep_beforePricing` |
| `solveBCG_FrankWolf333` | `fwStep_afterPricing` |
| `solveBCG_MOCG_CPLEX` | `cplexStep` |
| `solve_BCG3` | `solve` |
| `CG_continue_50` | `continueColumnGeneration` |
| `CG_continue_newGenCol` | `continueCG_nbNewColumns` |
| `IntersectWeightLowerbound_II_50_o` | `computeFacetLowerBoundPoints` |
| `determineInterval_II_53_o` | `computeFacetWeights` |
| `determineInterval_51_o` | `facetWeightVector` |
| `insert3` | `insertNonDominated` |
| `insert_extreme3_II` | `insertExtremeSupported` |
| `print5_o` | `printParetoPoints` |
| `print6_o` | `writeParetoTable` |
| `find_maxGap50` | `findPlanWithLargestCGGap` |
| `find_max_gap_LPF_50_o` | `findLargestFacetGap` |
| `find_max_Plan_gap_LPF_50_o` | `findLargestPointGap` |
| `findClosest_50_o` | `findLargestFacetGapToLBPoint` |
| `insert_LB_50_o` | `addFacetLowerBoundLines` |
| `dominate3` | `dominatesPoint` |
| `dominate4_o` | `dominatesVector` |
| `pushPlan_50_semicommon` | `addPlan_sharedColumns` |
| `pushPlan_50_unshared` | `addPlan_independentColumns` |
| `get_tissue2` | `get_tissue_mutable` |
| `get_itsPlans2` | `get_itsPlans_copy` |
| `get_itsDVHObj2` | `get_itsDVHObj_copy` |
| `get_mpPoolApertures2` | `get_mpPoolApertures_copy` |
| `ModelPricingGraph` | `AperturePricing` |
| `solveModelPricing_Aperture` | `priceAperture` |
| `apertureGenerator_MO` | `generateAperture_perObjective` |
| `apertureGenerator` | `generateAperture` |
| `argum4` | `algorithmId` |
