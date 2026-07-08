#=
2D Ising 模型（方格子，周期边界）。

state 独立：这里的 IsingState 就是一个 Matrix{Int8}，Model 只存 L/J/B。
能量约定：H = -J Σ_<ij> s_i s_j - B Σ_i s_i
=#

# ---- state 表示：直接用 Matrix{Int8}，线性索引即站点索引 ----
const IsingState = Matrix{Int8}

struct IsingModel <: AbstractModel
    L::Int
    J::Float64
    B::Float64
end

IsingModel(L::Integer; J::Real=1.0, B::Real=0.0) = IsingModel(Int(L), Float64(J), Float64(B))

@inline nsites(m::IsingModel) = m.L * m.L
@inline spintype(::IsingModel) = Int8

function init_state(m::IsingModel, rng)
    L = m.L
    st = Matrix{Int8}(undef, L, L)
    @inbounds for i in eachindex(st)
        st[i] = rand(rng, Bool) ? Int8(1) : Int8(-1)
    end
    return st
end

@inline getspin(state::IsingState, i::Int) = @inbounds state[i]
@inline function setspin!(state::IsingState, i::Int, s::Int8)
    @inbounds state[i] = s
    return s
end

# 线性索引 <-> (row,col)，列优先。周期邻居的四个线性偏移预计算在 delta/energy 里。
@inline function _neighbors_linear(L::Int, i::Int)
    # i 是 1-based 线性索引；恢复 (r,c)
    c = (i - 1) ÷ L + 1
    r = (i - 1) % L + 1
    rm = r == 1 ? L : r - 1
    rp = r == L ? 1 : r + 1
    cm = c == 1 ? L : c - 1
    cp = c == L ? 1 : c + 1
    up    = (c - 1) * L + rm
    down  = (c - 1) * L + rp
    left  = (cm - 1) * L + r
    right = (cp - 1) * L + r
    return (up, down, left, right)
end

function total_energy(m::IsingModel, state::IsingState)
    L = m.L
    J = m.J
    B = m.B
    inter = 0
    magsum = 0
    @inbounds for i in 1:L*L
        s = Int(state[i])
        up, down, left, right = _neighbors_linear(L, i)
        # 只数 down + right 避免重复计边
        inter += s * (Int(state[down]) + Int(state[right]))
        magsum += s
    end
    return -J * inter - B * magsum
end

@inline function delta_energy(m::IsingModel, state::IsingState, i::Int, newspin::Int8)
    s = Int(state[i])
    L = m.L
    up, down, left, right = _neighbors_linear(L, i)
    @inbounds nb = Int(state[up]) + Int(state[down]) + Int(state[left]) + Int(state[right])
    ds = Int(newspin) - s
    # ΔE = -J * ds * Σnb - B * ds
    return -m.J * ds * nb - m.B * ds
end

# Metropolis 候选：单自旋翻转（离散模型忽略 width）
@inline propose(::IsingModel, rng, state::IsingState, i::Int, width) = -getspin(state, i)

# ---- 团簇（Wolff）能力 ----
supports_cluster(::IsingModel) = true
@inline neighbors_linear(m::IsingModel, i::Int) = _neighbors_linear(m.L, i)
