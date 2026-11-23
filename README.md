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
