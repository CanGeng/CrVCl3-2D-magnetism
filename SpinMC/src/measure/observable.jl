#=
Observable 系统。

一个 Observable 只负责从 (model, state) 提取一个**原始逐样本标量**。
导出量（χ、C、Binder）不在这里算 —— 它们由 statistics 层从原始时间序列的矩推出。

用户自定义观测量：实现一个回调 `f(model, state)::Float64`，用 `FnObservable(name, f)` 包装。
内置观测量对 Ising 特化以保证零分配、静态派发。

设计约束：measure() 必须零分配、类型稳定。
=#

abstract type AbstractObservable end

name(o::AbstractObservable) = o.name

# ---- 通用函数式观测量（灵活，但注意回调本身要类型稳定）----
struct FnObservable{F} <: AbstractObservable
    name::String
    f::F
end
@inline measure(o::FnObservable, model, state)::Float64 = o.f(model, state)

# ---- 内置：能量（每站点未归一，全局能量）----
struct EnergyObs <: AbstractObservable
    name::String
end
EnergyObs() = EnergyObs("E")
@inline measure(::EnergyObs, model, state)::Float64 = Float64(total_energy(model, state))

# ---- 内置：磁化相关（Ising：标量总磁化）----
# 记录 |M| 与 M 的幂由 statistics 层组合。这里提供最基本的原始量。
struct MagAbsObs <: AbstractObservable
    name::String
end
MagAbsObs() = MagAbsObs("|M|")

@inline function measure(::MagAbsObs, ::IsingModel, state::IsingState)::Float64
    s = 0
    @inbounds @simd for i in eachindex(state)
        s += Int(state[i])
    end
    return Float64(abs(s))
end

# 带符号总磁化（Heisenberg 阶段会给矢量版本；这里 Ising 标量）
struct MagObs <: AbstractObservable
    name::String
end
MagObs() = MagObs("M")
@inline function measure(::MagObs, ::IsingModel, state::IsingState)::Float64
    s = 0
    @inbounds @simd for i in eachindex(state)
        s += Int(state[i])
    end
    return Float64(s)
end

# ---- Heisenberg：矢量总磁化 ----
# |M| = ‖Σ_i S_i‖（总自旋矢量的模）
@inline function measure(::MagAbsObs, ::HeisenbergModel, state::HeisenbergState)::Float64
    mx = 0.0; my = 0.0; mz = 0.0
    @inbounds @simd for i in eachindex(state)
        s = state[i]
        mx += s[1]; my += s[2]; mz += s[3]
    end
    return sqrt(mx*mx + my*my + mz*mz)
end

# 磁化矢量分量观测量（用于研究易轴/取向）
struct MagCompObs <: AbstractObservable
    name::String
    comp::Int
end
@inline function measure(o::MagCompObs, ::HeisenbergModel, state::HeisenbergState)::Float64
    acc = 0.0
    c = o.comp
    @inbounds @simd for i in eachindex(state)
        acc += state[i][c]
    end
    return acc
end
MagXObs() = MagCompObs("Mx", 1)
MagYObs() = MagCompObs("My", 2)
MagZObs() = MagCompObs("Mz", 3)
