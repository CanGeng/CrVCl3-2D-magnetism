#=
Metropolis 单点更新采样器。参数化 Model 类型以保证静态派发。

一个 "sweep" = nsites 次单点尝试更新。

自适应步长：对 has_tunable_proposal(model)==true 的连续自旋模型，sampler 持有一个锥角
步长 width∈(0,1]（乘以 π 为实际张角），在预热阶段由 driver 周期性调用 adapt_width!
向目标接受率靠拢。对离散模型 width 无意义（propose 忽略之）。
=#

mutable struct MetropolisSampler{M<:AbstractModel}
    model::M
    beta::Float64          # 1/(kB T)
    width::Float64         # 锥角步长（连续模型用）
    tunable::Bool
    target_rate::Float64
    accept::Int
    trials::Int
end

function MetropolisSampler(model::AbstractModel, beta::Real; width::Real=1.0, target_rate::Real=0.5)
    MetropolisSampler(model, Float64(beta), Float64(width),
                      has_tunable_proposal(model), Float64(target_rate), 0, 0)
end

@inline function _mc_step!(s::MetropolisSampler, state, rng)
    m = s.model
    i = rand(rng, 1:nsites(m))
    newspin = propose(m, rng, state, i, s.width)
    dE = delta_energy(m, state, i, newspin)
    s.trials += 1
    if dE <= 0.0 || rand(rng) < exp(-s.beta * dE)
        setspin!(state, i, newspin)
        s.accept += 1
        return true
    end
    return false
end

# 执行一个 sweep（nsites 次尝试）
function sweep!(s::MetropolisSampler, state, rng)
    n = nsites(s.model)
    @inbounds for _ in 1:n
        _mc_step!(s, state, rng)
    end
    return state
end

acceptance(s::MetropolisSampler) = s.trials == 0 ? 0.0 : s.accept / s.trials
reset_stats!(s::MetropolisSampler) = (s.accept = 0; s.trials = 0; s)

# 依据当前接受率调整步长，向 target_rate 靠拢（预热阶段调用）
function adapt_width!(s::MetropolisSampler)
    s.tunable || return s
    rate = acceptance(s)
    adj = 1.0 + 0.2 * (rate / s.target_rate - 1.0)
    s.width = clamp(s.width * adj, 1e-3, 1.0)
    reset_stats!(s)
    return s
end
