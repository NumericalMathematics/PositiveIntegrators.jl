# Changelog

PositiveIntegrators.jl.jl follows the interpretation of
[semantic versioning (semver)](https://julialang.github.io/Pkg.jl/dev/compatibility/#Version-specifier-format-1)
used in the Julia ecosystem. Notable changes will be documented in this file
for human readability.


## Changes in the v0.2 lifecycle

### Changed

- The minimum required Julia version was updated to v1.10
- A failed linear solve now rejects the time step. With `adaptive = true`, the
  step is repeated with a smaller time step; with `adaptive = false`, the
  integration stops with `ReturnCode.ConvergenceFailure`. Previously, the
  output of the failed linear solve was used as the solution.
- The parameters of `MPRK22`, `MPRKO22`, `MPRK43I`, `MPRK43II`, and `SSPMPRK22`
  are converted to the floating point type of the problem before the
  coefficients of the method are computed. Previously, parameters of a type
  different from the problem's (e.g., `MPRK22(1.0)` for a `Float32` or
  `BigFloat` problem) caused a `MethodError`.
- `MPRK43I` and `SSPMPRK22` promote their two parameters to a common type, so
  that, e.g., `SSPMPRK22(0, 0.75)` no longer throws an `InexactError`.
- The in-place `SSPMPRK43` no longer adds the diagonal of the production
  matrix of a `ConservativePDSProblem` to the right-hand side of its third
  stage, so that it agrees with the out-of-place version. The diagonal of the
  production matrix of a `ConservativePDSProblem` is not used.
- `MPDeC` no longer uses the diagonal of the production matrix of a
  `ConservativePDSProblem`, which violated conservation.
- The in-place `SSPMPRK43` supports number types other than `Float64` (e.g.,
  `Float32`).
- `MPDeC` no longer uses `@fastmath` when building its linear systems, so that
  non-finite values are propagated correctly.
- A step attempt is also rejected if a linear solve returns non-finite values.
  If a component of the scaled error estimate is not finite, the error estimate
  is set to `Inf`, so that the step size controller rejects the attempt.
- With `linsolve = nothing`, the schemes use `LUFactorization()` for
  `Tridiagonal` matrices, so that a singular system rejects the step instead of
  throwing an exception.
- All schemes can be used with dual numbers of ForwardDiff.jl. Previously, most
  schemes threw a `MethodError`, and in-place schemes returned wrong solutions
  for dual numbers.
- `remake` with a new element type of `u0` also converts the `jac_prototype` of an
  `ODEFunction` passed as `std_rhs`, so that such problems can be differentiated
  with ForwardDiff.jl using implicit standard solvers.
- All schemes solve their linear systems for the Patankar weights `u ./ σ` with
  column scaling. This avoids overflow for tiny Patankar weight denominators `σ`
  and makes sparse LU factorizations accurate. For dense, `Tridiagonal`, and
  static matrices without tiny or overflowing Patankar weight denominators, the
  results agree with the previous version up to rounding errors. If a system
  matrix has non-finite entries, the step is rejected without calling the linear
  solver; `sol.stats.nsolve` counts only the calls of the linear solver.
- Work-precision diagrams plotted with `plot(wp, labels)` choose the axis limits
  and ticks at powers of ten enclosing all data, place the legend outside the
  plot area on the right, and have the size 800×450. Previously, Plots.jl chose
  the limits and ticks, and the legend was placed inside the plot area.

### Added

- MPDeC methods of Öffner and Torlo
- MPRKO22 methods of Ávila et al.
- HIRES test problem `prob_pds_hires`
- MPLM methods `MPLM22`, `MPLM33`, `MPLM43`, `MPLM54`, `MPLM75`, and `MPLM106` of
  Izzo et al.
- COVID-19 test problem `prob_pds_saceirqd` and test problem `prob_pds_diffusion` for
  a diffusion equation with spatially varying diffusion coefficient
- Fourth-order MPRK method `MPRK104` of Izgin, Ketcheson, and Meister
- Second-order SSP-based MPLM method `SSPMPLM32` of Zhu, Huang, and Yang
- BBKS methods `BBKS1` and `BBKS2` of Bruggeman et al. and modified BBKS methods
  `mBBKS1` and `mBBKS2` of Broekhuizen et al., including the generalization of the
  second-order methods by Ávila, Kopecz, and Meister. They preserve all linear
  invariants and can be applied to every `ODEProblem` with positive solution

## Changes when updating to v0.2 from v0.1.x

#### Removed

- The optional keyword argument `d_prototype` has been removed from `PDSProblem`


## Changes in the v0.1 lifecycle

### Added

- MPRK methods `MPRK43I` and `MPRK43II` of Kopecz and Meister
- SSP MPRK methods `SSPMPRK22` and `SSPMPRK43` of Huang and Shu


## Initial release v0.1.0

- Production-destruction problems `PDSProblem` and `ConservativePDSProblem`,
  including conversions to standard `ODEProblem`s from OrdinaryDiffEq.jl
- Some default problems such as `prob_pds_bertolazzi`, `prob_pds_brusselator`,
  `prob_pds_linmod`, `prob_pds_nonlinmod`, `prob_pds_npzd`, `prob_pds_robertson`,
  `prob_pds_sir`, `prob_pds_stratreac`
- Modified Patankar methods `MPE` and `MPRK22`
