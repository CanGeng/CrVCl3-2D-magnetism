#!/usr/bin/env julia
# run_chapter3_mc.jl -- Reproduce Chapter 3 Monte Carlo temperature sweeps
#
# Usage:
#   julia --project=../SpinMC run_chapter3_mc.jl CrCl3
#   julia --project=../SpinMC run_chapter3_mc.jl VCl3
#   julia --project=../SpinMC run_chapter3_mc.jl CrI3
#
# Prerequisites:
#   1. Julia 1.10+ with the SpinMC package (see ../SpinMC/)
#   2. Run `import Pkg; Pkg.instantiate()` in the SpinMC project first.

using SpinMC

material = length(ARGS) >= 1 ? ARGS[1] : "CrCl3"

# Build the honeycomb model with sign-corrected parameters
model = SpinMC.build_chapter3_honeycomb(material)

# Simulation parameters matching the thesis
T_range = range(2.0, 80.0; length=40)  # 2 to 80 K, step 2 K
seed = 0x00000000c3075301

warmup = material == "VCl3" ? 90000 : 30000
measure = material == "VCl3" ? 360000 : 120000
interval = 10

println("Running $material, L=48, warmup=$warmup, measure=$measure")
println("Temperature range: $(T_range[1]) to $(T_range[end]) K")

results = SpinMC.temperature_sweep(
    model;
    temps = collect(T_range),
    warmup_sweeps = warmup,
    measure_sweeps = measure,
    measure_interval = interval,
    seed = seed
)

# Write output
outdir = "$(material)_L48"
mkpath(outdir)
SpinMC.write_results(results, outdir)
println("Results written to $outdir/")
