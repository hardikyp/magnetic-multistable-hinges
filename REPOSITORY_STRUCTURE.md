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
| `runStackedSquares.m` | Main example script: loads and analyzes two stacked square units, then plots response quantities. |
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
| `solverALCMUnload.m` | Arc-length unloading solver intended to continue from a prior loading solution. |
| `solverAL_GDCM.m` | Arc-length/generalized displacement-control iterative solver. |
| `solverDCM.m` | Displacement-control iterative solver. |
| `solverDCMNew.m` | Adaptive displacement-control solver that refines failed increments without imposing artificial hinge-angle stops. |
| `solverLCM.m` | Load-control (Newton–Raphson) iterative solver. |
| `solverMGDCM.m` | Modified generalized displacement-control / linearized cylindrical arc-length solver. |
| `solverMGDCMNew.m` | Modified-GDCM solver with arc-length, monotonic-control, and the stacked-squares hard branch-selection mode. |

## `structures/` — example model definitions

| File | Description |
| --- | --- |
| `loadStackedSquares.m` | Creates geometry, connectivity, `sprType` values (`linear`, `enhanced`, or `magnetic`), loads, spring-law parameters, and solver settings for two stacked squares. |
| `loadVertColumn24.m`, `loadVertColumn40.m` | Create vertical-column models with their spring-law parameters and analysis settings. |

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
| `plotEnergyDisp.m` | Plots energy histories against displacement at a selected free degree of freedom. |
| `plotForceDisp.m` | Plots force–displacement curves and exports a vector figure. |
| `plotResponseVideo.m` | Produces a combined video of deformation, force–displacement, and energy histories. |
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
| `testMagneticHinge.m` | Checks magnetic periods and rest-angle selection for all spring laws, energy and element derivatives, and short solver runs. |

## `theory/` — research and reference material

| File | Description |
| --- | --- |
| `A Unified Library of Nonlinear Solution Schemes.pdf` | Immutable, read-only mathematical reference for the nonlinear solution schemes. |
| `Hardik10MM_FULL_RESULTS.xlsx` | Supporting results workbook for a 10-magnet model/study. |
| `Hardik6MM_FULL_RESULTS.xlsx` | Supporting results workbook for a 6-magnet model/study. |
| `Magnetic_Hub_FULL_no_contour.m` | Full-chain magnetic-hub calculation and validation model without contour plots. |
| `Numerical-model-comparison.pdf` | Supporting numerical-model comparison document. |
| `SEP25_ARCMeeting.pptx` | September 2025 ARC meeting presentation. |

## `videos/` — example output

| File | Description |
| --- | --- |
| `ResponseVideoStackedSquare.mp4` | Example combined response video for the stacked-square model. |
| `StructuralDeformationStackedSquare.mp4` | Example deformation-only video for the stacked-square model. |
