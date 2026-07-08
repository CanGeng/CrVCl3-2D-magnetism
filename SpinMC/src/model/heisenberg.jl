#=
海森堡模型（连续 O(3) 自旋，任意晶格由邻居表描述）。

哈密顿量：
  H = Σ_<ij> J_ij S_i·S_j  +  D Σ_i (S_i^z)^2  -  B Σ_i μ_i (S_i·ĥ)
（约定与旧代码一致：J<0 铁磁，D<0 易轴）

塞曼项：
  - ĥ = field_dir（单位矢量，case 内固定）；B = field_B（可变，扫场时 set_field! 就地改）。
  - μ_i = site_moment(m,i)：站点磁矩（J/T，即 μ_s·μ_B），按晶胞内原子查表
    atom_moment[(i-1) % natoms + 1] —— 要求站点线性索引以胞内原子为最快变化维
    （cell-major：site = cell*natoms + a + 1）。默认 natoms=1、atom_moment=[1]，
    ĥ=ẑ，退化为旧标量约定 H ⊃ -B Σ S_z（完全向后兼容）。

state 独立：state 是 Vector{SVector{3,Float64}}，线性索引即站点。
Model 除 field_B 外全部只读（const 字段），可被多温度点共享；扫场时每 case 用
独立 model 实例（邻居表可按引用共享），场内串行 mutate field_B。

邻居表 neighbors[i] = 向量 of (j, J_ij)，须对称（i∈nb(j) ⟺ j∈nb(i)）。
=#

include(joinpath(@__DIR__, "rotation.jl"))
using .Rotation
using StaticArrays
using LinearAlgebra

const Spin3 = SVector{3,Float64}
const HeisenbergState = Vector{Spin3}

mutable struct HeisenbergModel <: AbstractModel
    const nsite::Int
    const neighbors::Vector{Vector{Tuple{Int,Float64}}}
    const D::Float64
    const field_dir::Spin3               # ĥ，塞曼场方向（单位矢量）
    field_B::Float64                     # 场强（扫场时可变）
    const natoms::Int                    # 晶胞内原子数（moment 查表周期）
    const atom_moment::Vector{Float64}   # 每胞内原子磁矩（长度 natoms）
    const site_moments::Vector{Float64}  # 预计算每站点磁矩（= atom_moment 查表展开，消热点取模）
    const init_dir::Spin3                # 初始有序方向；若为零矢量则随机初始化
end

function HeisenbergModel(neighbors::Vector{Vector{Tuple{Int,Float64}}};
                         D::Real=0.0, B::Real=0.0, init_dir=nothing,
                         field_dir=nothing, atom_moment=nothing)
    dir = init_dir === nothing ? Spin3(0.0, 0.0, 0.0) : normalize(Spin3(init_dir...))
    hdir = field_dir === nothing ? Spin3(0.0, 0.0, 1.0) : normalize(Spin3(field_dir...))
    mom = atom_moment === nothing ? [1.0] : collect(Float64.(atom_moment))
    isempty(mom) && throw(ArgumentError("atom_moment 不能为空"))
    n = length(neighbors)
    nat = length(mom)
    smom = Float64[mom[(i - 1) % nat + 1] for i in 1:n]  # 预展开：与 site_moment 旧公式逐值一致
    HeisenbergModel(n, neighbors, Float64(D), hdir, Float64(B),
                    nat, mom, smom, dir)
end

"就地设置塞曼场强（Tesla 或与 atom_moment 匹配的单位）。"
@inline set_field!(m::HeisenbergModel, B::Real) = (m.field_B = Float64(B); m)

"站点 i 的磁矩：预计算查表（消掉热点内的整数取模）。"
@inline site_moment(m::HeisenbergModel, i::Int) = @inbounds m.site_moments[i]

@inline nsites(m::HeisenbergModel) = m.nsite
@inline spintype(::HeisenbergModel) = Spin3
has_tunable_proposal(::HeisenbergModel) = true

function init_state(m::HeisenbergModel, rng)
    st = Vector{Spin3}(undef, m.nsite)
    if m.init_dir == Spin3(0.0, 0.0, 0.0)
        # 随机初始化（高温/无偏）
        @inbounds for i in 1:m.nsite
            st[i] = generate_rotation(rng)
        end
    else
        # 有序初始化（沿指定方向），避免低温亚稳畴态陷阱
        @inbounds for i in 1:m.nsite
            st[i] = m.init_dir
        end
    end
    return st
end

@inline getspin(state::HeisenbergState, i::Int) = @inbounds state[i]
@inline function setspin!(state::HeisenbergState, i::Int, s::Spin3)
    @inbounds state[i] = s
    return s
end

function total_energy(m::HeisenbergModel, state::HeisenbergState)
    exch = 0.0
    aniso = 0.0
    zeeman = 0.0   # Σ_i μ_i (S_i·ĥ)
    hdir = m.field_dir
    @inbounds for i in 1:m.nsite
        si = state[i]
        for (j, J) in m.neighbors[i]
            exch += J * dot(si, state[j])
        end
        aniso += si[3]^2
        zeeman += site_moment(m, i) * dot(si, hdir)
    end
    return 0.5 * exch + m.D * aniso - m.field_B * zeeman
end

@inline function delta_energy(m::HeisenbergModel, state::HeisenbergState, i::Int, newspin::Spin3)
    @inbounds old = state[i]
    dS = newspin - old
    dE = m.D * (newspin[3]^2 - old[3]^2) -
         site_moment(m, i) * m.field_B * dot(dS, m.field_dir)
    @inbounds for (j, J) in m.neighbors[i]
        dE += J * dot(dS, state[j])
    end
    return dE
end

# over-relaxation 反射 ΔE：绕 local_field 反射精确保持交换+塞曼能量，
# 故 ΔE 仅剩各向异性项 D(S_z'^2 - S_z^2)。省去 delta_energy 里的整段邻居求和。
# 这是该微正则移动的**精确** ΔE（比通用 delta_energy 少累积一次解析为零的邻居和舍入）。
@inline reflection_delta_energy(m::HeisenbergModel, state::HeisenbergState,
                                i::Int, newspin::Spin3, oldspin::Spin3) =
    m.D * (newspin[3]^2 - oldspin[3]^2)

# Metropolis 候选：以 width 为锥角的球面随机行走
@inline propose(::HeisenbergModel, rng, state::HeisenbergState, i::Int, width) =
    cone_walk(rng, getspin(state, i), Float64(width))

# 站点 i 的局域场（用于 over-relaxation）：H_i = -Σ_j J_ij S_j + μ_i B ĥ
# 绕 H_i 反射精确保持交换+塞曼能量。
@inline function local_field(m::HeisenbergModel, state::HeisenbergState, i::Int)
    h = (site_moment(m, i) * m.field_B) * m.field_dir
    @inbounds for (j, J) in m.neighbors[i]
        h = h - J * state[j]
    end
    return h
end
