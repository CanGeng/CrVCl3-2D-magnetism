#=
Recorder：存储每个 observable 的完整逐样本时间序列。

完整保留时间序列是计算 τ_int 的前提（见设计决策 4/5）。
每列一个 observable，行数 = 采样次数。列名保存供输出。

measure_interval 以 sweep 为单位由 driver 控制；recorder 只在被调用时 push 一行。
=#

struct Recorder
    names::Vector{String}
    series::Vector{Vector{Float64}}   # series[k] 是第 k 个 observable 的时间序列
end

function Recorder(obs::Tuple)
    names = String[name(o) for o in obs]
    series = [Float64[] for _ in obs]
    return Recorder(names, series)
end

nobs(r::Recorder) = length(r.names)
nsamples(r::Recorder) = isempty(r.series) ? 0 : length(r.series[1])

# 采一次样：对每个 observable 测量并追加。obs 作为参数传入以保持类型稳定。
@inline function record!(r::Recorder, obs::Tuple, model, state)
    _record_impl!(r.series, obs, model, state, 1)
    return r
end

# 递归展开 tuple，保持每个 measure 调用的具体类型（避免 Any 容器动态派发）
@inline function _record_impl!(series, obs::Tuple, model, state, k::Int)
    o = obs[1]
    push!(series[k], measure(o, model, state))
    _record_impl!(series, Base.tail(obs), model, state, k + 1)
end
@inline _record_impl!(series, ::Tuple{}, model, state, k::Int) = nothing

# 便捷取列
getseries(r::Recorder, name::AbstractString) = r.series[findfirst(==(name), r.names)]
