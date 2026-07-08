#=
球面随机方向工具（从旧 utils/RandomRotation.jl 迁移并精简）。
SRG-7 均匀球面采样 + 罗德里格锥角随机行走。
=#
module Rotation

using StaticArrays
using LinearAlgebra

export generate_rotation, cone_walk

# 单位球面均匀采样（Marsaglia 方法）
@inline function generate_rotation(rng)::SVector{3,Float64}
    s = 2.0
    u = 0.0; v = 0.0
    while s >= 1.0
        u = 2rand(rng) - 1.0
        v = 2rand(rng) - 1.0
        s = u*u + v*v
    end
    f = 2 * sqrt(1.0 - s)
    return SVector(u*f, v*f, 1.0 - 2s)
end

const _EX = SVector(1.0, 0.0, 0.0)
const _EZ = SVector(0.0, 0.0, 1.0)

@inline function _perp(v::SVector{3,Float64})::SVector{3,Float64}
    if abs(v[3]) > 0.999999999
        return normalize(cross(v, _EX))
    else
        return normalize(cross(v, _EZ))
    end
end

# 在以 spin 为轴、张角 max_angle(=w*π) 的锥内均匀采一个新方向
@inline function cone_walk(rng, spin::SVector{3,Float64}, w::Float64)::SVector{3,Float64}
    cosmax = cos(w * pi)
    cosθ = 1.0 - (1.0 - cosmax) * rand(rng)
    sinθ = sqrt(max(0.0, 1.0 - cosθ*cosθ))
    φ = 2pi * rand(rng)
    sφ, cφ = sincos(φ)
    u = _perp(spin)
    ww = cross(spin, u)
    t = cφ*u + sφ*ww
    return normalize(spin*cosθ + t*sinθ)
end

end # module
