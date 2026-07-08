#=
Driver：把 Model + Sampler + Observables + 温度网格 组织成一次扫温模拟。

- SimulationSpec 打包全部参数（可复现、可写入 header）。
- run_point：单个温度点，返回该点的原始时间序列 (Recorder)。
- run_sweep：温度并行，每个 (温度,重复) 任务独立 Xoshiro(seed) —— 可复现。
  Model 若是共享只读的（如带大邻居表的 Heisenberg），由 make_model 只构造一次并共享。

sampler_factory(model, beta) 由调用方提供，用于选择 Wolff / Metropolis。
=#

using Random
using Base.Threads: @threads

struct SimulationSpec{MF,SF,OB}
    make_model::MF          # () -> model  （构造一次，可共享）
    sampler_factory::SF     # (model, beta) -> sampler
    observables::OB         # Tuple of AbstractObservable
    temps::Vector{Float64}  # 温度网格
    kB::Float64
    warmup_sweeps::Int      # 预热 sweep 数
    measure_sweeps::Int     # 测量阶段总 sweep 数
    measure_interval::Int   # 每多少 sweep 采一次样
    seed::UInt64            # 主随机种子（各任务派生）
end

function SimulationSpec(; make_model, sampler_factory, observables,
                        temps, kB=1.0, warmup_sweeps, measure_sweeps,
                        measure_interval=1, seed=0x00000000_00000001)
    obs = observables isa Tuple ? observables : Tuple(observables)
    SimulationSpec(make_model, sampler_factory, obs, collect(float.(temps)),
                   Float64(kB), Int(warmup_sweeps), Int(measure_sweeps),
                   Int(measure_interval), UInt64(seed))
end

# 单个温度点。model 传入（可共享只读），rng 由调用方给定（可复现）。
# 预热阶段周期性自适应步长（仅对可调 sampler 生效）。
maybe_adapt!(sampler) = nothing
maybe_adapt!(s::MetropolisSampler) = adapt_width!(s)
maybe_adapt!(s::MixedSampler) = adapt_width!(s.metro)

function run_point(spec::SimulationSpec, model, T::Float64, rng; adapt_interval::Int=1000)
    beta = 1.0 / (spec.kB * T)
    sampler = spec.sampler_factory(model, beta)
    state = init_state(model, rng)

    # 预热（含步长自适应）
    @inbounds for w in 1:spec.warmup_sweeps
        sweep!(sampler, state, rng)
        if w % adapt_interval == 0
            maybe_adapt!(sampler)
        end
    end
    reset_stats!(sampler)

    rec = Recorder(spec.observables)
    interval = spec.measure_interval
    @inbounds for s in 1:spec.measure_sweeps
        sweep!(sampler, state, rng)
        if s % interval == 0
            record!(rec, spec.observables, model, state)
        end
    end
    return rec, sampler
end

# 每个温度点派生一个确定性种子，保证并行下可复现。
@inline _derive_seed(base::UInt64, idx::Int) =
    base ⊻ (UInt64(idx) * 0x9E3779B97F4A7C15)

"""
    run_sweep(spec) -> Vector{Recorder}

对 spec.temps 的每个温度点并行运行，返回每点的原始时间序列。
Model 只构造一次并在只读意义上共享。
"""
function run_sweep(spec::SimulationSpec)
    model = spec.make_model()
    nT = length(spec.temps)
    recs = Vector{Recorder}(undef, nT)
    @threads for idx in 1:nT
        rng = Xoshiro(_derive_seed(spec.seed, idx))
        T = spec.temps[idx]
        rec, _ = run_point(spec, model, T, rng)
        recs[idx] = rec
    end
    return recs
end

#=
---- 磁场扫描（M-H 迟滞回线）----

与温度扫描的关键区别：迟滞需要**状态延续**，场点之间不能重新初始化，
因此单个 case 内严格串行；并行只能跨 case（run_field_cases）。

协议（对齐 VAMPIRE field-sweep）：
  有序初始化（模型 init_dir）→ 饱和场预热 warmup_sweeps →
  逐分支逐场点：set_field! → 点内预热 → 点内测量。
每个分支一行 (Hstart, Hend, Hincr, steps_per_field)；
steps_per_field 按 warmup_frac 拆成点内预热/测量两段。
=#

struct FieldSweepSpec{MF,SF,OB}
    make_model::MF            # () -> model（每 case 独立实例；邻居表可按引用共享）
    sampler_factory::SF       # (model, beta) -> sampler
    observables::OB           # Tuple of AbstractObservable
    temp::Float64             # 固定温度 (K)
    branches::Vector{NTuple{4,Float64}}  # (Hstart, Hend, Hincr, steps_per_field)
    sat_field::Float64        # 初始平衡场强（VAMPIRE equilibration-applied-field-strength）
    warmup_sweeps::Int        # 初始平衡 sweep 数（饱和场下）
    warmup_frac::Float64      # 每场点内预热占比（其余为测量）
    measure_interval::Int     # 每多少 sweep 采一次样
    kB::Float64
    seed::UInt64
end

function FieldSweepSpec(; make_model, sampler_factory, observables, temp,
                        branches, sat_field=0.0, warmup_sweeps=0,
                        warmup_frac=0.3, measure_interval=1, kB=1.0,
                        seed=0x00000000_00000001)
    obs = observables isa Tuple ? observables : Tuple(observables)
    brs = [(Float64(b[1]), Float64(b[2]), Float64(b[3]), Float64(b[4])) for b in branches]
    FieldSweepSpec(make_model, sampler_factory, obs, Float64(temp), brs,
                   Float64(sat_field), Int(warmup_sweeps), Float64(warmup_frac),
                   Int(measure_interval), Float64(kB), UInt64(seed))
end

struct FieldSweepResult
    Hs::Vector{Float64}       # 每个场点的场强
    branch::Vector{Int}       # 每个场点所属分支（1-based）
    recs::Vector{Recorder}    # 每个场点的原始时间序列
end

# 单个场点：状态延续（不重新初始化），点内先预热再测量。
function run_field_point!(model, sampler, state, rng, observables,
                          n_equil::Int, n_measure::Int, interval::Int;
                          adapt_interval::Int=1000)
    @inbounds for w in 1:n_equil
        sweep!(sampler, state, rng)
        if w % adapt_interval == 0
            maybe_adapt!(sampler)
        end
    end
    rec = Recorder(observables)
    @inbounds for s in 1:n_measure
        sweep!(sampler, state, rng)
        if s % interval == 0
            record!(rec, observables, model, state)
        end
    end
    return rec
end

# 一个分支：Hstart→Hend 逐点串行，状态延续。结果 push! 到 result。
function run_field_branch!(result::FieldSweepResult, spec::FieldSweepSpec,
                           model, sampler, state, rng, ibranch::Int)
    Hstart, Hend, Hincr, steps = spec.branches[ibranch]
    step = Hend >= Hstart ? abs(Hincr) : -abs(Hincr)
    npts = round(Int, abs(Hend - Hstart) / abs(Hincr)) + 1
    n_equil = round(Int, steps * spec.warmup_frac)
    n_measure = round(Int, steps) - n_equil
    for k in 0:npts-1
        H = Hstart + k * step
        set_field!(model, H)
        rec = run_field_point!(model, sampler, state, rng, spec.observables,
                               n_equil, n_measure, spec.measure_interval)
        push!(result.Hs, H)
        push!(result.branch, ibranch)
        push!(result.recs, rec)
    end
    return result
end

"""
    run_field_sweep(spec::FieldSweepSpec) -> FieldSweepResult

单 case 的完整 M-H 扫描：有序初始化 → 饱和场预热 → 逐分支逐场点（状态延续）。
串行执行（迟滞回线的物理要求）；跨 case 并行请用 `run_field_cases`。
"""
function run_field_sweep(spec::FieldSweepSpec)
    model = spec.make_model()
    rng = Xoshiro(spec.seed)
    beta = 1.0 / (spec.kB * spec.temp)
    sampler = spec.sampler_factory(model, beta)
    state = init_state(model, rng)

    # 饱和场预热（对齐 VAMPIRE equilibration-applied-field-strength）
    if spec.warmup_sweeps > 0
        set_field!(model, spec.sat_field)
        @inbounds for w in 1:spec.warmup_sweeps
            sweep!(sampler, state, rng)
            if w % 1000 == 0
                maybe_adapt!(sampler)
            end
        end
    end

    result = FieldSweepResult(Float64[], Int[], Recorder[])
    for ib in eachindex(spec.branches)
        run_field_branch!(result, spec, model, sampler, state, rng, ib)
    end
    return result
end

"""
    run_field_cases(specs::Vector{<:FieldSweepSpec}) -> Vector{FieldSweepResult}

跨 case 并行（case 内串行）。每 case 由自身 spec.seed 派生独立 Xoshiro，可复现。
注意：各 spec 的 make_model 必须返回**独立的 model 实例**（field_B 会被就地修改）。
"""
function run_field_cases(specs::Vector{<:FieldSweepSpec})
    n = length(specs)
    results = Vector{FieldSweepResult}(undef, n)
    @threads for i in 1:n
        results[i] = run_field_sweep(specs[i])
    end
    return results
end
