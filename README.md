# Nonlinear torsional springs

This codebase implements nonlinear behavior into the three-node torsional spring (3NTS) developed in Patil and Filipov (2026).
> Patil, H. Y., and Filipov, E. T. (2026). "Three-Node Torsional Spring Element Formulation for the Analysis of Reconfigurable Bar-Linked Structures." ASME. J. Appl. Mech. March 2026; 93(3): 034502. [https://doi.org/10.1115/1.4070821](https://doi.org/10.1115/1.4070821)

There are three types of nonlinear torsional springs developed in this codebase:

1. Enhanced Linear Torsional Spring
2. Bistable Torsional Spring
3. Magnetic Multistable Hinge

## Spring-law parameters

Each structure loader defines a `springParams` structure that is preserved by
all solvers and their output. Update this structure in
`structures/loadVertColumn24.m`, `structures/loadVertColumn40.m`, or
`structures/loadStackedSquares.m` to change a model's constitutive response.
Its fields are:

- `alpha1`, `alpha2`, and `delta`: transition and guard angles in radians.
- `period`: magnetic angular period in radians, used on both sides of rest.
- `epsSmooth`: magnetic-law smoothing width in degrees.
- `useAlphaRest`: when false, use each spring's angle in the loaded geometry;
  when true, use each spring's prescribed `alphaRest`.
- `alphaRest`: prescribed angles in radians, one per spring, in the same
  order as `springs` and `sprType`. These values apply to every spring
  type when `useAlphaRest` is true.

For example, a two-spring structure can set
`alphaRest = deg2rad([210; 240])` in its loader and set `useAlphaRest`
to `true` in `springParams`. If a prescribed angle differs from the loaded
geometry, that spring can have an initial moment and energy. Assembly
and post-processing use the same parameters and per-spring rest angles.

## Single-DOF displacement control

`r = solverDCMNew(p, n)` prescribes the signed total travel `p.deltaU` at
`p.idxCtrlU` in `n` nominal increments. The reference load pattern can act
at another DOF if it produces motion at the control DOF. The first history
column records the supplied geometry and any initial internal forces. Each
subsequent column records an accepted equilibrium. A failed increment is
retried in 200 substeps, recorded in `r.refinementEvents`.

## Monotonic shortening of the stacked squares

Run from the repository root to prescribe 1 mm increments in the mean vertical
displacement of roof nodes 3 and 8. The returned force at either node is its
individual vertical load in newtons.

```matlab
addpath('core', 'solver', 'structures', 'post')
p = loadStackedSquares();
p.deltaU = -1.5;
r = solverStackedSquaresRelaxed(p, 1500);
plot(r.roofU, r.P(p.identity(3, 2), :))
xlabel('Mean roof displacement (m)')
ylabel('Vertical force per roof node (N)')
```

At each prescribed height the solver allows both hinges to move and relaxes
the structure toward a nearby strain-energy minimum. Each output column is a
settled equilibrium, including the first column at zero mean travel. A hinge
snap appears as an angle jump and can produce a force drop. `r.alpha` records
the lower and upper hinge angles in radians. `r.residual` and `r.fixedRoofEig`
give the free-force residual norm and the smallest tangent eigenvalue at
fixed mean roof height. The relaxation describes a quasistatic response.

With the two reversible magnetic hinges, the folded square can reopen as the
other square folds. The raw force curve can therefore jump between two stable
states at nearly the same roof displacement. Run
`testStackedSquareForceCurve` from the repository root after `addpath('tests')`
to compare the forces on either side of the first jump at two step sizes.

## Stacked-square analysis

Run `runStackedSquares` from the repository root. Leave one model and solver
pair uncommented in the script. Direct arc-length control (ALCM) is selected
by default.

Direct ALCM traces the unbraced elastic-bar model from its loaded geometry.
Set the increment count and arc length in the `solverALCM` call in the script.
Staged ALCM exchanges a diagonal brace near zero force. The preloaded
solver uses rigid bars and transfers at 86.3 N per roof node. The angle
handoff solver transfers at the active hinge's angle limit. All four
return the histories used by the force, energy and video functions.
Uncomment `plotStructure` or `plotResponseVideo` to generate the corresponding
MP4 in `videos/`.
Pass `"displacement"` as the fourth argument to `plotResponseVideo` to plot
energy against the mean displacement of the selected DOFs. The default
`"increment"` plots energy against load increments.

## 4×4 square grid

Run `runSquareGrid4x4` from the repository root. The model tiles the lower
stacked-square unit into four rows and four columns, with shared edges and one
magnetic hinge per cell. The five bottom nodes are fixed, and equal vertical
forces act at the five roof nodes.

The rigid-bar analysis folds one row at a time from top to bottom. The top row
starts at zero roof load, and the other rows start locked at their preloaded
angles. At each of the three transfers, the solver braces the finished row and
releases the next at 86.3 N downward per roof node (431.5 N total). Both the
geometry and roof load match at the transfer.

The run script plots force per roof node and energy against mean roof
displacement. Uncomment `plotStructure` in the script to export the
deformation video.

## Angle-triggered brace transfers

Select `solverStackedSquaresAngleHandoff` in either run script. The solver
folds rows from top to bottom and transfers the brace when the active hinges
reach 330° on the increasing-angle branch or 30° on the decreasing-angle
branch. Both supplied models use the increasing-angle branch. The last row
stops at its angle limit.

The solver calculates the roof force at the outgoing hinge angle and uses
that force to set the starting angle of the next row. The geometry and roof
force match across each transfer. The solver takes only the structure as input.

## Two-mobility linkage examples

From the repository root, run `runGuidedFiveBar` for a single guided
actuator and two successive force drops. Each script below loads its matching
model from `structures/`, runs ALCM, and plots the vertical force and hinge
rotations against signed actuator displacement. To use MGDCM, comment out the
ALCM call and uncomment the MGDCM call in the same script. Both runs leave
`inputStructure` and `results` in the workspace.

| Run script | Structure and response at the supplied settings |
| --- | --- |
| `runGuidedFiveBar` | Left magnetic knee and grounded magnetic rocker. Compression peaks near 171 N at 13.2 mm and 183 N at 39.5 mm of shortening. |
| `runThreeLegApex` | Three magnetic knees meet a laterally free apex through their links. The stronger third leg maintains compression between the 251 N and 373 N peaks. Small travel reversals occur at the default 4.8° smoothing. |
| `runRockingBeamCells` | Two four-bar cells drive unequal arms of a rocking beam. Passive corner springs of 50 N·m/rad keep the response compressive through peaks near 295 N and 387 N. Set `passiveKT` to zero in the loader to examine the magnetic-only lattice. |
| `runFreeApexFiveBar` | Two magnetic knees share a laterally free apex. Its 138 N and 161 N compression peaks are separated by a tensile interval. |

The plots follow the global vertical sign convention. To obtain positive
shortening in mm and positive compression in N from any of these runs, use
`-1000 * results.U(idxCtrlU, :)` and `-results.P(idxCtrlU, :)`, respectively.
The rows of `results.alpha` follow the order of `inputStructure.springs`.

## Instron force and energy plots

From the repository root, run `run('theory/plotInstronResults.m')` to export
force–displacement and energy–displacement SVGs for the 10 mm and 6 mm
results to `theory/`. Each plot shows the 4 mm gap series.
