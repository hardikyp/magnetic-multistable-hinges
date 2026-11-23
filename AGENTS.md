# AGENTS.md

## Overall coding guidelines

Following the guidelines below while working on this code base:

- Any line of code must not exceed 80 characters (exception can be made for strings that cannot be broken).
- Follow a functional style of programming. Do not use Object Oriented Programming.
- No excessive input checking for variables, unless absolutely necessary (like to check for divergence).

### Think Before Coding

- Don't assume. If something is unclear, stop and ask.
- Don't hide confusion. Name what's confusing.
- Surface tradeoffs before you make the call.
- Restate the assumption back so we know we agree.

### Simplicity First

- Write minimum code that solves the problem.
- No speculative features. No flexibility nobody asked for.
- No abstractions for single-use code.
- No error handling for impossible scenarios.
- Test: would a senior engineer call this overcomplicated? If yes, simplify.

### Surgical Changes

- Touch only what you must to satisfy the request.
- Don't reformat, refactor, or "improve" adjacent code.
- Match the existing style even if you would do it differently.
- If you notice unrelated dead code, mention it. Do not delete it.
- Test: every changed line should trace directly to the user's request.

### Goal-Driven Execution

- Transform tasks into verifiable goals before you write any code.
- "Add validation" becomes "write tests for invalid inputs, then make them pass."
- "Fix the bug" becomes "write a test that reproduces it, then make it pass."
- For multi-step tasks, write the plan first. Attach a check to each step.
- Loop until the goal is verified. Do not declare done until it is.

## Documentation tips

- Every new `*.m` file must start with a header

```matlab
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: Month DD, YYYY                                                         %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Description of the function/script.
%
% Inputs:
% -------
% var (type): Description.
%
% Outputs:
% --------
% var (type): Descripton.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
```

- Add comments in the code where necessary for a general reader to understand what the code is doing. Ensure the commenting style is consistent with the rest of the code files

## Constitutive-law conventions

- Keep spring constitutive-law selection localized to the spring element and spring-energy helpers. Do not duplicate law-selection logic in solvers.
- `springStiffness` must use the selected law consistently for both spring moment/internal force and tangent stiffness.
- Spring energy in `post/` must use the same selected law as assembly.
- Do not silently change existing law constants or default structure spring types when adding unrelated functionality.

## Solver-change rules

- Use `theory/A Unified Library of Nonlinear Solution Schemes.pdf` as the source truth for the mathematical formulations of various incremental-iterative nonlinear solution schemes for matrix structural analysis.
- Preserve the existing `params`/`outParams` field contract when modifying a solver.
- Update every caller in the code base when changing a core function signature.
- Do not alter continuation, arc-length, displacement-control, or convergence logic unless the request explicitly concerns solver behavior.

## General repository hygiene

- Do not modify generated outputs in `figures/` or `videos/` during unrelated code changes.
- Treat contents of `theory/` as read-only.
- Preserve unrelated uncommitted changes in the worktree.
- Update `README.md` when supported spring laws, user-facing entry points, or required model inputs change
- Update `REPOSITORY_STRUCTURE.md` for file-level additions or behavior changes.

## Verification and testing

- Use headless MATLAB with `-batch`.
- MATLAB is available at `/Applications/MATLAB_R2025b.app` if the session is run on MacOS and `C:\Program Files\MATLAB\R2026a` if the session is run on Windows.
- Add `core`, `solver`, `structures`, and `post` to the MATLAB path before testing.
- For constitutive changes, test all supported spring types for finite moment, tangent stiffness, internal force, and energy.
- For data-flow changes, load every structure and run a short solver smoke test with a reduced increment count. Do not use the long production runs in `runStackedSquares.m` or `validateVertCol.m` as default tests.
- Do not generate or overwrite figures, SVGs, or videos during smoke tests unless visualization output is the requested change.

## Important Files to Read

- `README.md`: General information about the repository.
- `REPOSITORY_STRUCTURE.md`: Layout of the repository and a short description for every file in the repository.