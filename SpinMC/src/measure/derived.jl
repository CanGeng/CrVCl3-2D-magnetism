#=
导出量：从原始时间序列用 jackknife 传播误差计算 χ、C、Binder。

定义（每站点归一，N=nsites）：
  χ  = (⟨M²⟩ − ⟨|M|⟩²) / (kB T N)
  C  = (⟨E²⟩ − ⟨E⟩²) / (kB T² N)
  U₄ = 1 − ⟨M⁴⟩ / (3 ⟨M²⟩²)

这里修正了旧代码 Binder 多除一次 N_measure 的 bug：导出量一律作为原始矩的
函数由 jackknife 一次性算出，不做任何手工累加/归一。
=#

struct Derived
    name::String
    value::Float64
    error::Float64
end

# 磁化率：需要 |M| 与 M² 两条序列
function susceptibility(mabs::AbstractVector, m2::AbstractVector, T::Real, N::Integer, kB::Real)
    f(mv) = (mv[2] - mv[1]^2) / (kB * T * N)   # mv = [⟨|M|⟩, ⟨M²⟩]
    val, err = jackknife(f, [collect(float.(mabs)), collect(float.(m2))])
    return Derived("susceptibility", val, err)
end

# 比热：需要 E 与 E² 两条序列
function specific_heat(e::AbstractVector, e2::AbstractVector, T::Real, N::Integer, kB::Real)
    f(mv) = (mv[2] - mv[1]^2) / (kB * T^2 * N)  # mv = [⟨E⟩, ⟨E²⟩]
    val, err = jackknife(f, [collect(float.(e)), collect(float.(e2))])
    return Derived("specific_heat", val, err)
end

# Binder 累积量：需要 M² 与 M⁴ 两条序列
function binder_cumulant(m2::AbstractVector, m4::AbstractVector)
    f(mv) = 1.0 - mv[2] / (3.0 * mv[1]^2)      # mv = [⟨M²⟩, ⟨M⁴⟩]
    val, err = jackknife(f, [collect(float.(m2)), collect(float.(m4))])
    return Derived("binder_cumulant", val, err)
end

# 从一条 |M| 或 M 序列派生 M², M⁴（供上面函数使用）
sq(x::AbstractVector) = x .^ 2
quartic(x::AbstractVector) = x .^ 4
