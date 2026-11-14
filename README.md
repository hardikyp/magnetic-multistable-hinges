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
`structures/loadVertColumn.m` or `structures/loadStackedSquares.m` to change a
model's constitutive response. Its fields are:

- `alpha1`, `alpha2`, and `delta`: transition and guard angles in radians.
- `nPeaks`: number of magnetic peaks between the transition angles.
- `epsSmooth`: magnetic-law smoothing width in degrees.

The element assembly and post-processing energy calculations use this same
structure, so a loader-level change is applied consistently throughout an
analysis.
