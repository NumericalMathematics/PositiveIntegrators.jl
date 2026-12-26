module PositiveIntegrators

# 1. Load dependencies
using LinearAlgebra: LinearAlgebra, Tridiagonal, I, diag, mul!
using Statistics: median

using SparseArrays: SparseArrays, AbstractSparseMatrix, AbstractSparseMatrixCSC,
                    SparseMatrixCSC,
                    issparse, nonzeros, nzrange, rowvals, spdiagm
using StaticArrays: SVector, SMatrix, StaticArray, StaticMatrix, @SVector, @SMatrix,
                    MMatrix

using FastBroadcast: @.., Serial
using MuladdMacro: @muladd

using Reexport: @reexport

@reexport using SciMLBase: ODEProblem, init, solve

using SciMLBase: ODEFunction, ODESolution, AbstractODEFunction, NullParameters,
                 FullSpecialize, isinplace

# TODO: Check imports and using statements below, reduce if possible
using OrdinaryDiffEqCore: OrdinaryDiffEqCore, OrdinaryDiffEqAlgorithm

using SymbolicIndexingInterface: SymbolicIndexingInterface

using LinearSolve: LinearSolve, LinearProblem, LUFactorization, solve!

import SciMLBase: SciMLBase, interp_summary

using OrdinaryDiffEqCore: OrdinaryDiffEqAdaptiveAlgorithm,
                          OrdinaryDiffEqConstantCache, OrdinaryDiffEqMutableCache,
                          _vec, @cache
import OrdinaryDiffEqCore: alg_order, isfsal, isdtchangeable, ismultistep,
                           calculate_residuals, calculate_residuals!,
                           alg_cache, get_tmp_cache,
                           initialize!, perform_step!,
                           _ode_interpolant, _ode_interpolant!,
                           get_fsalfirstlast, set_EEst!

using PreallocationTools: DiffCache, get_tmp

using RecipesBase: @recipe
using DataInterpolations: CubicSpline

# `isnegative` is exported by Base since Julia 1.13
# (https://github.com/JuliaLang/julia/pull/53677); extend it there to avoid
# exporting a second, ambiguous binding.
if isdefined(Base, :isnegative)
    import Base: isnegative
end

# 2. Export functionality defining the public API
export PDSFunction, PDSProblem
export ConservativePDSFunction, ConservativePDSProblem
export StoichiometricFunction, StoichiometricProblem

export MPE, MPRK22, MPRK43I, MPRK43II, MPRK104
export MPRKO22
export SSPMPRK22, SSPMPRK43
export MPDeC
export MPLM22, MPLM33, MPLM43, MPLM54, MPLM75, MPLM106
export SSPMPLM32

export prob_pds_linmod, prob_pds_linmod_inplace, prob_pds_nonlinmod,
       prob_pds_robertson, prob_pds_brusselator, prob_pds_sir,
       prob_pds_bertolazzi, prob_pds_npzd, prob_pds_stratreac, prob_pds_minmapk,
       prob_pds_jakstat, prob_pds_hires
export prob_ode_stratreac_scaled, linear_invariants_stratreac_scaled
export prob_pds_saceirqd, prob_pds_diffusion

export isnegative, isnonnegative
export work_precision_adaptive, work_precision_adaptive!, work_precision_fixed,
       work_precision_fixed!
export rel_max_error_overall, rel_max_error_tend, rel_l1_error_tend, rel_l2_error_tend

# implemented in SanduProjectionExt
export SanduProjection, get_numsteps_SanduProjection
abstract type SanduProjection end
function get_numsteps_SanduProjection end

# 3. Load source code

# production-destruction systems
include("proddest.jl")

# systems of the form u' = S r(u) with stoichiometric matrix S
include("stoichiometric.jl")

# building blocks shared by all schemes
include("mprk_common.jl")

# assembly and solution of the linear systems of Patankar steps
include("patankar_solve.jl")
include("patankar_matrix.jl")

# modified Patankar-Runge-Kutta (MPRK) methods
include("mprk.jl")

# modified Patankar-Runge-Kutta-Oliver (MPRKO) methods
include("mprko.jl")

# modified Patankar-Runge-Kutta based on the SSP formulation of RK methods (SSPMPRK)
include("sspmprk.jl")

# MPDeC methods
include("mpdec.jl")

# MPLM methods
include("mplm.jl")

# MPLM methods based on SSP linear multistep methods (SSPMPLM)
include("sspmplm.jl")

# interpolation for dense output
include("interpolation.jl")

# predefined PDS problems
include("PDSProblemLibrary.jl")

# additional auxiliary functions
include("utilities.jl")

end # module
