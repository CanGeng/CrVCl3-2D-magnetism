#=
Over-relaxation（过弛豫）采样器，连续自旋专用。

微正则移动：把自旋绕局域场 H_i 反射 S' = 2(Ŝ·Ĥ)Ĥ - S。该反射精确保持
交换+塞曼（双线性+线性）能量；各向异性 D·S_z² 项不被保持，故仍以 Metropolis 概率
接受 ΔE（当 D=0 时恒接受，纯微正则）。过弛豫本身不遍历相空间，需与 Metropolis 混合。

要求 model 实现 local_field(model, state, i)。
一个 sweep = nsites 次反射尝试。
=#

mutable struct OverrelaxSampler{M<:AbstractModel}
    model::M
    beta::Float64
    accept::Int
    trials::Int
end

OverrelaxSampler(model::AbstractModel, beta::Real) =
    OverrelaxSampler(model, Float64(beta), 0, 0)

@inline function _reflect(s::SVector{3,Float64}, h::SVector{3,Float64})
    h2 = dot(h, h)
    h2 == 0.0 && return -s               # 无局域场时退化为反演
    return 2 * (dot(s, h) / h2) * h - s
end

@inline function _or_step!(s::OverrelaxSampler, state, rng)
    m = s.model
    i = rand(rng, 1:nsites(m))
    old = getspin(state, i)
    h = local_field(m, state, i)
    new = _reflect(old, h)
    dE = reflection_delta_energy(m, state, i, new, old)
    s.trials += 1
    if dE <= 0.0 || rand(rng) < exp(-s.beta * dE)
        setspin!(state, i, new)
        s.accept += 1
        return true
    end
    return false
end

function sweep!(s::OverrelaxSampler, state, rng)
    n = nsites(s.model)
    @inbounds for _ in 1:n
        _or_step!(s, state, rng)
    end
    return state
end

acceptance(s::OverrelaxSampler) = s.trials == 0 ? 0.0 : s.accept / s.trials
reset_stats!(s::OverrelaxSampler) = (s.accept = 0; s.trials = 0; s)

#=
MixedSampler：每个对外 sweep 执行 n_over 次过弛豫 sweep + 1 次 Metropolis sweep。
过弛豫快速去关联，Metropolis 保证遍历性与正确的正则分布。步长自适应作用于 Metropolis 部分。
=#
mutable struct MixedSampler{M<:AbstractModel}
    metro::MetropolisSampler{M}
    over::OverrelaxSampler{M}
    n_over::Int
end

function MixedSampler(model::AbstractModel, beta::Real; n_over::Int=5,
                      width::Real=1.0, target_rate::Real=0.5)
    MixedSampler(MetropolisSampler(model, beta; width=width, target_rate=target_rate),
                 OverrelaxSampler(model, beta), n_over)
end

function sweep!(s::MixedSampler, state, rng)
    @inbounds for _ in 1:s.n_over
        sweep!(s.over, state, rng)
    end
    sweep!(s.metro, state, rng)
    return state
end

acceptance(s::MixedSampler) = acceptance(s.metro)
reset_stats!(s::MixedSampler) = (reset_stats!(s.metro); reset_stats!(s.over); s)
