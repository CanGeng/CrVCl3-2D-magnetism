#=
Wolff 单团簇算法（Ising 特化）。

关键性能点：不使用 Set/Queue。团簇成长时，被加入团簇的自旋**立即翻转**，因此翻转后的
自旋值 ≠ 种子的原始自旋值，state 本身即充当 visited 标记 —— 无需额外哈希/分配。
唯一的堆分配是一个可复用的栈 (Vector{Int})，随 sampler 持有，跨 sweep 复用。

P_add = 1 - exp(-2 β J)   （J>0 铁磁）

一个 "sweep" 约定为 1 次团簇翻转（团簇算法的自然时间单位）。
=#

mutable struct WolffSampler{M<:AbstractModel}
    model::M
    beta::Float64
    Padd::Float64
    stack::Vector{Int}          # 复用栈
    last_cluster::Int           # 上次团簇大小（诊断/自相关参考）
end

function WolffSampler(model::AbstractModel, beta::Real)
    @assert supports_cluster(model) "$(typeof(model)) 不支持团簇算法"
    b = Float64(beta)
    Padd = 1.0 - exp(-2.0 * b * model.J)
    WolffSampler(model, b, Padd, Int[], 0)
end

function sweep!(s::WolffSampler, state, rng)
    m = s.model
    L = m.L
    stack = s.stack
    empty!(stack)

    seed = rand(rng, 1:nsites(m))
    s0 = getspin(state, seed)          # 种子原始自旋
    setspin!(state, seed, -s0)         # 立即翻转 -> 兼作 visited 标记
    push!(stack, seed)
    csize = 1

    Padd = s.Padd
    @inbounds while !isempty(stack)
        i = pop!(stack)
        for j in neighbors_linear(m, i)
            # 邻居仍等于种子原始自旋 <=> 未翻转且同向
            if getspin(state, j) == s0 && rand(rng) < Padd
                setspin!(state, j, -s0)
                push!(stack, j)
                csize += 1
            end
        end
    end
    s.last_cluster = csize
    return state
end

acceptance(::WolffSampler) = 1.0   # 团簇算法总接受
reset_stats!(s::WolffSampler) = s
