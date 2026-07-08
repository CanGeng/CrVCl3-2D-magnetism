module SpinMC

using Random
using StaticArrays
using LinearAlgebra
using Statistics

# ---- 接口与模型 ----
include("model/interface.jl")
include("model/ising.jl")
include("model/heisenberg.jl")
include("model/cr3te6.jl")
include("model/chapter3_honeycomb.jl")

# ---- 采样器 ----
include("sampler/metropolis.jl")
include("sampler/wolff.jl")
include("sampler/overrelax.jl")

# ---- 测量与统计 ----
include("measure/observable.jl")
include("measure/recorder.jl")
include("measure/statistics.jl")
include("measure/derived.jl")

# ---- 驱动 ----
include("driver.jl")
include("io.jl")

# ---- 公共 API ----
export AbstractModel, IsingModel, HeisenbergModel, build_cr3te6, local_field
export Chapter3Material, chapter3_material, build_honeycomb, build_chapter3_honeycomb
export CHAPTER3_MATERIALS, MU_B_MEV_PER_T
export set_field!, site_moment
export MetropolisSampler, WolffSampler, OverrelaxSampler, MixedSampler, sweep!, acceptance
export AbstractObservable, FnObservable, EnergyObs, MagObs, MagAbsObs, measure, name
export MagCompObs, MagXObs, MagYObs, MagZObs
export Recorder, record!, getseries, nsamples
export autocorr_time, binning_error, jackknife, analyze, ObsStats
export susceptibility, specific_heat, binder_cumulant, Derived, sq, quartic
export SimulationSpec, run_point, run_sweep
export FieldSweepSpec, FieldSweepResult, run_field_point!, run_field_branch!,
       run_field_sweep, run_field_cases
export analyze_sweep, save_results, spec_meta, DerivedSpec, chi_spec, cv_spec, binder_spec
export analyze_field_sweep, save_mh, field_spec_meta
export nsites, total_energy, delta_energy, init_state

end # module
