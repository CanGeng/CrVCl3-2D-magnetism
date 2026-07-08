#=
IO 与结果汇总层。

analyze_sweep：把 run_sweep 得到的原始时间序列，逐温度点分析成
（均值、误差棒、τ_int、Neff）表；并按声明计算导出量（χ/C/Binder）。

save_results：把结果写成机器可读的 CSV（含表头），并单独写一个 metadata 文件
记录完整 SimulationSpec，保证可复现。核心不依赖 Plots。
=#

using Printf

# 导出量声明：给定原始序列字典 -> Derived
struct DerivedSpec
    name::String
    fn::Function   # (series::Dict{String,Vector{Float64}}, T, N, kB) -> Derived
end

# 便捷构造常用导出量（需要对应的原始观测量存在）
chi_spec(magname="|M|") = DerivedSpec("susceptibility",
    (s, T, N, kB) -> susceptibility(s[magname], sq(s[magname]), T, N, kB))
cv_spec(ename="E") = DerivedSpec("specific_heat",
    (s, T, N, kB) -> specific_heat(s[ename], sq(s[ename]), T, N, kB))
binder_spec(magname="|M|") = DerivedSpec("binder_cumulant",
    (s, T, N, kB) -> binder_cumulant(sq(s[magname]), quartic(s[magname])))

"""
    analyze_sweep(spec, recs; N, derived=DerivedSpec[]) -> (rows, colnames)

返回一个矩阵 rows（每行一个温度点）与列名。列含 T、每个观测量的 mean/err/tau/neff、
以及每个导出量的 value/err。观测量均值按 /N 归一（每站点）。
"""
function analyze_sweep(spec::SimulationSpec, recs::Vector{Recorder};
                       N::Integer, derived::Vector{DerivedSpec}=DerivedSpec[])
    obsnames = recs[1].names
    colnames = String["T"]
    for on in obsnames
        append!(colnames, ["$(on)_mean", "$(on)_err", "$(on)_tau", "$(on)_neff"])
    end
    for d in derived
        append!(colnames, ["$(d.name)_val", "$(d.name)_err"])
    end

    nT = length(spec.temps)
    rows = Matrix{Float64}(undef, nT, length(colnames))
    for idx in 1:nT
        T = spec.temps[idx]
        rec = recs[idx]
        series = Dict{String,Vector{Float64}}(n => getseries(rec, n) for n in obsnames)
        col = 1
        rows[idx, col] = T; col += 1
        for on in obsnames
            st = analyze(on, series[on])
            rows[idx, col]   = st.mean / N
            rows[idx, col+1] = st.stderr / N
            rows[idx, col+2] = st.tau_int
            rows[idx, col+3] = st.n_eff
            col += 4
        end
        for d in derived
            dv = d.fn(series, T, N, spec.kB)
            rows[idx, col]   = dv.value
            rows[idx, col+1] = dv.error
            col += 2
        end
    end
    return rows, colnames
end

"""
    save_results(dir, rows, colnames; meta=Dict()) 

写 dir/results.csv（表头 + 数据）与 dir/meta.txt（元数据，逐行 key = value）。
"""
function save_results(dir::AbstractString, rows::Matrix{Float64}, colnames::Vector{String};
                      meta::AbstractDict=Dict{String,Any}())
    mkpath(dir)
    open(joinpath(dir, "results.csv"), "w") do io
        println(io, join(colnames, ","))
        for i in 1:size(rows, 1)
            println(io, join((@sprintf("%.10g", rows[i, j]) for j in 1:size(rows, 2)), ","))
        end
    end
    open(joinpath(dir, "meta.txt"), "w") do io
        for (k, v) in meta
            println(io, "$k = $v")
        end
    end
    return dir
end

# 从 SimulationSpec 提取可复现元数据
function spec_meta(spec::SimulationSpec; extra...)
    d = Dict{String,Any}(
        "kB" => spec.kB,
        "warmup_sweeps" => spec.warmup_sweeps,
        "measure_sweeps" => spec.measure_sweeps,
        "measure_interval" => spec.measure_interval,
        "seed" => repr(spec.seed),
        "n_temps" => length(spec.temps),
        "T_min" => minimum(spec.temps),
        "T_max" => maximum(spec.temps),
        "julia_version" => string(VERSION),
        "nthreads" => Threads.nthreads(),
    )
    for (k, v) in extra
        d[string(k)] = v
    end
    return d
end

#=
---- M-H 磁场扫描结果分析与落盘 ----

M_parallel = (Mx,My,Mz)·ĥ 在这里（分析层）逐样本投影 —— 观测量本身保持场无关。
输出列对齐 VAMPIRE mh_moment_summary.csv（point,branch,H_T,M,M_length,Mx,My,Mz，
单位 μB/TM 原子），并附加误差棒与 τ 列（框架增值）。
=#

"""
    analyze_field_sweep(result, hdir; N, moment_muB=1.0) -> (rows, colnames)

逐场点分析 `run_field_sweep` 的原始时间序列。要求观测量含 Mx/My/Mz/|M|。
`hdir` 为场方向单位矢量；`N` 站点数；`moment_muB` 为每原子磁矩（μB），
输出均按 μB/原子（moment_muB=1 时即单位自旋归一值）。
"""
function analyze_field_sweep(result::FieldSweepResult, hdir; N::Integer, moment_muB::Real=1.0)
    colnames = ["point", "branch", "H_T",
                "M_muB_per_TM", "M_length_muB_per_TM",
                "Mx_muB_per_TM", "My_muB_per_TM", "Mz_muB_per_TM",
                "M_err_muB_per_TM", "M_length_err_muB_per_TM",
                "M_tau", "M_neff"]
    npts = length(result.Hs)
    rows = Matrix{Float64}(undef, npts, length(colnames))
    scale = Float64(moment_muB) / N
    hx, hy, hz = Float64(hdir[1]), Float64(hdir[2]), Float64(hdir[3])
    pt = 0
    lastbr = 0
    for idx in 1:npts
        br = result.branch[idx]
        pt = br == lastbr ? pt + 1 : 1     # 点编号在分支内重新计数
        lastbr = br
        rec = result.recs[idx]
        mx = getseries(rec, "Mx"); my = getseries(rec, "My"); mz = getseries(rec, "Mz")
        mlen = getseries(rec, "|M|")
        mpar = @. hx * mx + hy * my + hz * mz
        sp = analyze("M_parallel", mpar)
        sl = analyze("|M|", mlen)
        rows[idx, 1]  = pt
        rows[idx, 2]  = br
        rows[idx, 3]  = result.Hs[idx]
        rows[idx, 4]  = sp.mean * scale
        rows[idx, 5]  = sl.mean * scale
        rows[idx, 6]  = mean(mx) * scale
        rows[idx, 7]  = mean(my) * scale
        rows[idx, 8]  = mean(mz) * scale
        rows[idx, 9]  = sp.stderr * scale
        rows[idx, 10] = sl.stderr * scale
        rows[idx, 11] = sp.tau_int
        rows[idx, 12] = sp.n_eff
    end
    return rows, colnames
end

"""
    save_mh(dir, rows, colnames; meta=Dict(), branch_labels=["up","down"])

写 dir/mh_summary.csv（point 取整、branch 转标签）与 dir/meta.txt。
"""
function save_mh(dir::AbstractString, rows::Matrix{Float64}, colnames::Vector{String};
                 meta::AbstractDict=Dict{String,Any}(),
                 branch_labels::Vector{String}=["up", "down"])
    mkpath(dir)
    open(joinpath(dir, "mh_summary.csv"), "w") do io
        println(io, join(colnames, ","))
        for i in 1:size(rows, 1)
            cells = Vector{String}(undef, size(rows, 2))
            for j in 1:size(rows, 2)
                if colnames[j] == "point"
                    cells[j] = string(round(Int, rows[i, j]))
                elseif colnames[j] == "branch"
                    cells[j] = branch_labels[round(Int, rows[i, j])]
                else
                    cells[j] = @sprintf("%.10g", rows[i, j])
                end
            end
            println(io, join(cells, ","))
        end
    end
    open(joinpath(dir, "meta.txt"), "w") do io
        for (k, v) in meta
            println(io, "$k = $v")
        end
    end
    return dir
end

# 从 FieldSweepSpec 提取可复现元数据
function field_spec_meta(spec::FieldSweepSpec; extra...)
    d = Dict{String,Any}(
        "kB" => spec.kB,
        "temperature" => spec.temp,
        "sat_field" => spec.sat_field,
        "warmup_sweeps" => spec.warmup_sweeps,
        "warmup_frac" => spec.warmup_frac,
        "measure_interval" => spec.measure_interval,
        "seed" => repr(spec.seed),
        "branches" => join(("$(b[1])→$(b[2]) step $(b[3]) steps $(Int(b[4]))" for b in spec.branches), "; "),
        "julia_version" => string(VERSION),
        "nthreads" => Threads.nthreads(),
    )
    for (k, v) in extra
        d[string(k)] = v
    end
    return d
end
