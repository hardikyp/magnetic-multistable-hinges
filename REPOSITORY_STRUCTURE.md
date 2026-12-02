# Repository structure

This repository contains MATLAB code for nonlinear analysis of bar-linked
structures with three-node torsional springs, including enhanced, bistable,
and magnetic multistable hinge laws.

```text
01-Code/
├── core/                 Element formulations and global finite-element assembly
├── figures/              Constitutive-law plotting and interactive exploration
├── post/                 Structural-response plotting, drawing, and video output
├── solver/               Incremental-iterative nonlinear solution schemes
├── structures/           Example structural models and analysis parameters
├── tests/                Constitutive and solver verification
├── theory/               Reference calculations and supporting research artifacts
└── videos/               Example rendered response videos
```

## Root files

| File | Description |
| --- | --- |
| `AGENTS.md` | Repository guidance, including the read-only mathematical reference for nonlinear-solver work. |
| `README.md` | Project overview and citation for the three-node torsional spring formulation. |
| `NOTES.md` | Parameter sets for magnetic hubs with 24 and 40 magnets. |
| `runStackedSquares.m` | Plots the stacked-square response for direct ALCM, staged ALCM, preloaded folding, or angle handoff. |
| `runSquareGrid4x4.m` | Runs the four-stage square-grid analysis and plots roof force and energy. |
| `runGuidedFiveBar.m` | Runs the guided knee-and-rocker linkage and plots actuator force and hinge rotations. |
| `runThreeLegApex.m` | Runs three magnetic legs under one apex load and plots their response. |
| `runRockingBeamCells.m` | Runs two side-by-side four-bar cells and plots actuator force and magnetic hinge rotations. |
| `runFreeApexFiveBar.m` | Runs the two-knee linkage through compressive and tensile portions of the apex response. |
| `validateVertCol.m` | Validation script for a torsional-spring vertical-column buckling problem and its analytical comparison. |
| `REPOSITORY_STRUCTURE.md` | This repository-structure guide. |

## `core/` — element and assembly routines

| File | Description |
| --- | --- |
| `barForceRec.m` | Computes each truss bar's internal force and assembles the global internal-force vector. |
| `barInfo.m` | Computes bar lengths and orientations from nodal positions. |
| `barStiffness.m` | Forms the stiffness matrix for a two-dimensional axial bar element. |
| `controlDisplacement.m` | Identifies the control degree of freedom for displacement-control analysis. |
| `enrichedSpringEnergy.m` | Evaluates potential energy for the enhanced piecewise-linear/tangent-barrier spring law. |
| `enrichedSpringLaw.m` | Evaluates the enhanced nonlinear torsional-spring moment and tangent stiffness. |
| `generateMapping.m` | Maps element degrees of freedom into the global degree-of-freedom system. |
| `geomStiffness.m` | Forms a bar's local geometric stiffness from its internal axial force. |
| `globalStiffness.m` | Assembles global tangent stiffness and internal forces using each spring's selected constitutive law and loaded spring-law parameters. |
| `gradientAlpha.m` | Calculates the gradient of a three-node spring's relative angle. |
| `hessianAlpha.m` | Calculates the Hessian of a three-node spring's relative angle. |
| `loadVector.m` | Converts applied nodal-force data into the partitioned global load vector. |
| `magneticMultistableHinge.m` | Evaluates magnetic hinge moment and tangent stiffness using an explicit period and optional prescribed rest angle. |
| `magneticMultistableHingeEnergy.m` | Evaluates magnetic hinge strain energy using the selected period and rest angle. |
| `numberDOF.m` | Numbers degrees of freedom and identifies free and constrained partitions. |
| `partitionStiffness.m` | Partitions global stiffness into free and constrained degree-of-freedom blocks. |
| `springInfo.m` | Calculates relative angles at torsional spring elements. |
| `springEnergy.m` | Evaluates per-spring energy using the selected law and each spring's prescribed rest angle. |
| `springStiffness.m` | Forms spring stiffness and internal nodal forces using loaded spring-law parameters and each spring's prescribed rest angle. |
| `transformationMatrix.m` | Builds the coordinate transformation matrix for a two-dimensional bar. |

## `solver/` — nonlinear solvers

| File | Description |
| --- | --- |
| `solverALCM.m` | Arc-length control method for nonlinear structural response. |
| `solverStackedSquaresStaged.m` | Runs two braced ALCM stages and combines their force, deformation and energy histories. |
| `solverStackedSquaresPreloaded.m` | Folds rigid-bar rows in the stacked squares or square grid with force-matched brace transfers. |
| `solverStackedSquaresAngleHandoff.m` | Transfers braces at 30° or 330° and preloads the next row to match the calculated roof force. |
| `solverALCMUnload.m` | Arc-length unloading solver intended to continue from a prior loading solution. |
| `solverAL_GDCM.m` | Arc-length/generalized displacement-control iterative solver. |
| `solverDCM.m` | Displacement-control iterative solver. |
| `solverDCMNew.m` | Prescribes signed travel at one free DOF, checks equilibrium at the updated geometry, and retries failed increments from the last accepted state. |
| `solverLCM.m` | Load-control (Newton–Raphson) iterative solver. |
| `solverMGDCM.m` | Modified generalized displacement-control / linearized cylindrical arc-length solver. |
| `solverMGDCMNew.m` | Modified-GDCM solver with arc-length, monotonic-control, and the stacked-squares hard branch-selection mode. |
| `solverStackedSquaresRelaxed.m` | Prescribes mean roof travel and relaxes both squares to fixed-height stable equilibria through hinge snaps. |

## `structures/` — example model definitions

| File | Description |
| --- | --- |
| `loadStackedSquares.m` | Creates geometry, connectivity, `sprType` values (`linear`, `enhanced`, or `magnetic`), loads, spring-law parameters, and solver settings for two stacked squares. |
| `loadSquareGrid4x4.m` | Builds a connected four-by-four grid of stacked-square cells with shared bars and magnetic hinges. |
| `loadVertColumn24.m`, `loadVertColumn40.m` | Create vertical-column models with their spring-law parameters and analysis settings. |
| `loadGuidedFiveBar.m` | Defines the five moving bars, guided actuator, two magnetic hinges and linear knee spring. |
| `loadThreeLegApex.m` | Defines three two-bar legs with magnetic knees and a common free apex. |
| `loadRockingBeamCells.m` | Defines two four-bar cells, pushrods, guided rocking beam and passive corner stiffness. |
| `loadFreeApexFiveBar.m` | Defines the asymmetric five-bar loop with two grounded pivots and a free apex. |
| `private/prepareLinkageParams.m` | Computes reference bar geometry, DOF and element maps, and the control DOF for the four linkage loaders. |

## `post/` — visualization and post-processing

| File | Description |
| --- | --- |
| `drawArrow.m` | Draws an applied-force arrow at a node. |
| `drawBar.m` | Draws a bar element. |
| `drawFixedSupport.m` | Draws a fixed support symbol. |
| `drawNode.m` | Draws a circular node. |
| `drawRollerSupport.m` | Draws a horizontal or vertical roller support symbol. |
| `drawSpring.m` | Draws the torsional-spring symbol. |
| `plotEnergy.m` | Plots external work against bar and spring strain energies. |
| `plotEnergyDisp.m` | Plots energy versus a selected or mean displacement, with optional initial-energy referencing. |
| `responseEnergyHistories.m` | Computes the work and strain-energy histories used by the energy plots and combined video. |
| `plotForceDisp.m` | Plots force versus displacement for individual degrees of freedom or their mean. |
| `plotResponseVideo.m` | Combines deformation, force–displacement, and energy versus increments or mean displacement in a video. |
| `plotStructure.m` | Animates structural deformation and exports a response video. |
| `plotStructureAtInstance.m` | Draws the deformed structure at one selected solution step. |
| `plotUndeformedStructure.m` | Draws the initial structure and applied nodal loads. |

## `figures/` — constitutive-law figures

| File | Description |
| --- | --- |
| `interactiveMagneticMultistableHinge.m` | Interactive explorer for the smooth magnetic multistable hinge constitutive law. |
| `magneticMultistableHinge.svg` | Vector illustration/output for the magnetic multistable hinge. |
| `plotEnrichedSpringLaw.m` | Generates a plot of the enhanced torsional-spring law. |
| `plotLinearSpringLaw.m` | Generates a plot of a linear torsional-spring law. |
| `plotMagneticMultistableHinge.m` | Generates a plot of the magnetic multistable hinge response. |

## `tests/` — verification

| File | Description |
| --- | --- |
| `diagnoseStackedSquareMobility.m` | Measures bar-constraint rank, independent hinge modes, and tangent stability along a saved path. |
| `diagnoseStackedSquareContinuation.m` | Reconstructs the ALCM and MGDCM predictors and refines the second-stage force and roof-displacement limits. |
| `diagnoseStackedSquareMagnet.m` | Probes magnetic phase seams and compares the roof reversal with a continuous periodic moment in a rigid-bar model. |
| `diagnoseStackedSquareAlternatives.m` | Finds and checks competing elastic equilibria at fixed mean roof heights near the reversal. |
| `diagnoseStackedSquareEnergy.m` | Checks force residuals and work–energy balance in prescribed-displacement runs. |
| `diagnoseStackedSquareSequence.m` | Tests two folding stages with ideal locks and unloaded or preloaded force-matched transfers. |
| `runStackedSquareSequence.m` | Runs the preloaded or ALCM staged example and plots force and energy versus mean roof displacement. |
| `testMagneticHinge.m` | Checks magnetic periods and rest-angle selection for all spring laws, energy and element derivatives, and short solver runs. |
| `testSolverDCMNew.m` | Checks the signed displacement constraint, independently assembled forces, load reversal, and rollback of failed DCM increments. |
| `testStackedSquareBranches.m` | Checks both folding modes, the load and roof-displacement limits in ALCM and MGDCM, and the effect of the magnetic phase wrap. |
| `testStackedSquaresAngleHandoff.m` | Verifies angle limits, geometric continuity, and force matching for both folding directions and both models. |
| `testStackedSquareSequenceALCM.m` | Verifies strictly increasing shortening and two oscillation sequences using the unchanged ALCM with an exchanged diagonal brace. |
| `testStackedSquareForceCurve.m` | Compares the roof force on either side of the first second-stage snap at two displacement step sizes. |

## `theory/` — research and reference material

| File | Description |
| --- | --- |
| `A Unified Library of Nonlinear Solution Schemes.pdf` | Immutable, read-only mathematical reference for the nonlinear solution schemes. |
| `Hardik10MM_FULL_RESULTS.xlsx` | Supporting results workbook for a 10-magnet model/study. |
| `Hardik6MM_FULL_RESULTS.xlsx` | Supporting results workbook for a 6-magnet model/study. |
| `plotInstronResults.m` | Exports Bessel force and energy against displacement for the 4 mm gap, with evenly spaced markers. |
| `InstronForce10MM.svg`, `InstronForce6MM.svg` | Force–displacement plots. |
| `InstronEnergy10MM.svg`, `InstronEnergy6MM.svg` | Energy–displacement plots. |
| `Magnetic_Hub_FULL_no_contour.m` | Full-chain magnetic-hub calculation and validation model without contour plots. |
| `Numerical-model-comparison.pdf` | Supporting numerical-model comparison document. |
| `SEP25_ARCMeeting.pptx` | September 2025 ARC meeting presentation. |

## `videos/` — example output

| File | Description |
| --- | --- |
| `ResponseVideoStackedSquare.mp4` | Example combined response video for the stacked-square model. |
| `StructuralDeformationStackedSquare.mp4` | Example deformation-only video for the stacked-square model. |
