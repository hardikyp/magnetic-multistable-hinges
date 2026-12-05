# Magnetic Multistable Torsional Hinges

MATLAB code for nonlinear analysis of planar bar-linked metamaterials with magnetic multistable hinges. The implementation extends the three-node torsional spring (3NTS) element of [Patil and Filipov (2026)](https://doi.org/10.1115/1.4070821) with a periodic moment–rotation law and computes force–displacement response, hinge rotations, and strain energy.

> [!IMPORTANT] DISCLAIMER
>This repository accompanies a manuscript in preparation. The code, examples, and documentation are under active development.

**Authors**  

Hardik Y. Patil (<hardikyp@umich.edu>), Nikoloz Gvalia
(<ngvalia@exchange.uci.edu>), Lorenzo Valdevit (<valdevit@uci.edu>), and
Evgueni T. Filipov (<filipov@umich.edu>).

## Run an example

Open MATLAB in the repository root and run the following commands.

```matlab
addpath('core', 'solver', 'structures', 'post')
model = loadStackedSquares();
results = solverStackedSquaresAngleHandoff(model);
```

 This computes the response of two stacked square units without creating figures or videos. The run scripts below set up the MATLAB path, plot force–displacement and energy, and write MP4s to [`videos/`](videos/). Rerunning a script can replace its example videos.

| Script | Example |
| --- | --- |
| [`runVertCol24.m`](runVertCol24.m) | Displacement-controlled vertical column with a 24-magnet hinge. |
| [`runVertCol40.m`](runVertCol40.m) | Displacement-controlled vertical column with a 40-magnet hinge. |
| [`runStackedSquares.m`](runStackedSquares.m) | Sequential folding of two stacked square units. |
| [`runSquareGrid4x4.m`](runSquareGrid4x4.m) | Row-by-row folding of a 4 × 4 grid of square units. |

Both square examples default to rigid-bar folding with angle-triggered brace transfers. At each transfer, the next row starts at the same roof force. The stacked-square script also includes direct and staged arc-length analyses, and both square scripts include a preset-force transfer option.

## Model and comparison data

The [model loaders](structures/) define the geometry, loads, and hinge parameters. The per-hinge `sprType` selects a linear (`linear`), enhanced nonlinear (`enhanced`), or magnetic multistable (`magnetic`) law. The `springParams` structure holds the transition and guard angles and the magnetic period in radians, plus the smoothing width `epsSmooth` in degrees. Set `useAlphaRest` to use prescribed rest angles in `alphaRest` (radians, in spring order). Otherwise, the loaded geometry supplies the rest angles.

[`plotBesselTheory.m`](theory/plotBesselTheory.m) uses the workbooks in [`theory/`](theory/) to generate force–displacement and energy–displacement SVGs for the 10 mm and 6 mm magnet sizes at a 4 mm gap.

## Citation

If you use this code in published work, cite the accompanying manuscript and
include the repository URL and commit hash used for your simulations.

> Patil, H. Y., Gvalia, N., Valdevit, L., and Filipov, E. T. *Magnetic Multi-stable Metamaterials* (working title). Manuscript in preparation.

Cite the original paper for the underlying 3NTS formulation:

> Patil, H. Y., and Filipov, E. T. (2026). Three-node torsional spring element formulation for the analysis of reconfigurable bar-linked structures. *Journal of Applied Mechanics*, 93(3), 034502. [doi:10.1115/1.4070821](https://doi.org/10.1115/1.4070821)
