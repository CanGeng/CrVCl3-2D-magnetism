#=
统计后处理层。

从原始时间序列计算：
  - 均值
  - 积分自相关时间 τ_int（自动窗口 Sokal 判据）
  - 误差棒：binning（逐级加倍 bin size 直到方差平台）
  - 有效样本数 N_eff = N / (2 τ_int)
  - jackknife：对导出量（χ、C、Binder 等原始矩的非线性函数）传播误差

所有函数纯粹作用于 Vector{Float64}，与 MC 逻辑解耦，可独立单测。
=#

# ---------- 均值 ----------
smean(x::AbstractVector) = sum(x) / length(x)

# ---------- 积分自相关时间 ----------
# 归一化自相关函数 ρ(t)=C(t)/C(0)，用 Sokal 自动窗口：
# 累加 τ = 1/2 + Σ_{t=1}^{W} ρ(t)，当 W ≥ c·τ(W) 时停止（c=5 常用）。
"""
    autocorr_time(x; c=5.0) -> (τ_int, window)

返回积分自相关时间（以采样间隔为单位）与选定窗口。
"""
function autocorr_time(x::AbstractVector{<:Real}; c::Real=5.0)
    n = length(x)
    n < 2 && return (0.5, 0)
    μ = smean(x)
    # C(0)
    c0 = 0.0
    @inbounds for i in 1:n
        d = x[i] - μ
        c0 += d * d
    end
    c0 /= n
    c0 == 0.0 && return (0.5, 0)   # 常数序列

    τ = 0.5
    window = 0
    maxlag = n - 1
    @inbounds for t in 1:maxlag
        ct = 0.0
        for i in 1:(n - t)
            ct += (x[i] - μ) * (x[i + t] - μ)
        end
        ct /= (n - t)
        ρ = ct / c0
        τ += ρ
        window = t
        if t >= c * τ
            break
        end
    end
    # τ 不应小于 0.5
    return (max(τ, 0.5), window)
end

# ---------- binning 误差 ----------
"""
    binning_error(x) -> (mean, stderr, tau_est)

逐级把序列两两合并求块均值，追踪块均值的标准误随 bin 增大而收敛到的平台值。
返回估计的均值标准误，以及由 (σ_binned/σ_naive)^2/... 推得的 τ 估计。
"""
function binning_error(x::AbstractVector{<:Real})
    n = length(x)
    μ = smean(x)
    n < 2 && return (μ, 0.0, 0.5)

    naive_var = _var(x, μ) / n     # 独立假设下的均值方差

    y = collect(float.(x))
    best_err2 = naive_var
    level = 0
    while length(y) >= 4
        m = length(y) ÷ 2
        z = Vector{Float64}(undef, m)
        @inbounds for k in 1:m
            z[k] = 0.5 * (y[2k - 1] + y[2k])
        end
        y = z
        v = _var(y, smean(y)) / length(y)   # 该 bin level 下的均值方差
        best_err2 = max(best_err2, v)        # 平台取最大（收敛后趋稳）
        level += 1
    end
    stderr = sqrt(best_err2)
    tau = best_err2 / naive_var * 0.5   # τ_int ≈ (σ²_binned/σ²_naive)/2
    return (μ, stderr, max(tau, 0.5))
end

@inline function _var(x, μ)
    n = length(x)
    s = 0.0
    @inbounds for v in x
        d = v - μ
        s += d * d
    end
    return s / (n - 1)
end

# ---------- jackknife ----------
"""
    jackknife(f, cols::Vector{Vector{Float64}}) -> (value, error)

对若干等长时间序列（如 M, M², M⁴）做 delete-1 jackknife，
f 接收各列的均值向量并返回导出量标量。返回导出量的估计值与 jackknife 误差。
为效率对每个 leave-one-out 用总和减单点 O(N) 增量。
"""
function jackknife(f::Function, cols::Vector{<:AbstractVector{<:Real}})
    n = length(cols[1])
    @assert all(length(c) == n for c in cols) "jackknife 列长度必须一致"
    k = length(cols)
    sums = [sum(c) for c in cols]
    full = f([s / n for s in sums])

    # leave-one-out 估计
     jk = Vector{Float64}(undef, n)
    means = Vector{Float64}(undef, k)
    @inbounds for idx in 1:n
        for j in 1:k
            means[j] = (sums[j] - cols[j][idx]) / (n - 1)
        end
        jk[idx] = f(means)
    end
    jbar = smean(jk)
    var = 0.0
    @inbounds for v in jk
        d = v - jbar
        var += d * d
    end
    var *= (n - 1) / n
    return (full, sqrt(var))
end

# ---------- 便捷：单序列完整报告 ----------
struct ObsStats
    name::String
    mean::Float64
    stderr::Float64
    tau_int::Float64
    n::Int
    n_eff::Float64
end

function analyze(name::AbstractString, x::AbstractVector{<:Real})
    μ, err, _ = binning_error(x)
    τ, _ = autocorr_time(x)
    n = length(x)
    neff = n / (2τ)
    return ObsStats(String(name), μ, err, τ, n, neff)
end
