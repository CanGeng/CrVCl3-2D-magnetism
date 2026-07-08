#=
Cr₃Te₆ 三子格晶格构建器（从旧 main_heisenberg.jl 的字典配置迁移）。

把 (edge × edge × 3) 的三子格结构展开成线性站点，构建对称邻居表，返回 HeisenbergModel。
线性索引约定：site(i,j,a) = ((a-1)*edge + (j-1))*edge + i  （i,j∈1..edge, a∈1..3）
=#

const CR3TE6_ATOMS = ("Cr1", "Cr2", "Cr3")

# 论文表 IV 交换耦合 J_ij S^2 (meV)，S=1
function cr3te6_Jdict()
    Dict{Tuple{String,String},Float64}(
        ("Cr1","Cr1") => -17.1, ("Cr2","Cr2") => -11.5, ("Cr3","Cr3") => -24.4,
        ("Cr1","Cr2") => -12.6, ("Cr1","Cr3") => -19.6, ("Cr2","Cr3") => -37.4,
        ("Cr2","Cr1") => -12.6, ("Cr3","Cr1") => -19.6, ("Cr3","Cr2") => -37.4,
    )
end

const _ATOM_IDX = Dict("Cr1"=>1, "Cr2"=>2, "Cr3"=>3)

const _IN_CELL = Dict(
    "Cr1" => ["Cr2","Cr3"], "Cr2" => ["Cr2","Cr3"], "Cr3" => ["Cr1","Cr2"],
)

const _SHIFT = Dict(
    "xp"=>(1,0), "yp"=>(0,1), "xyp"=>(1,1),
    "xm"=>(-1,0), "ym"=>(0,-1), "xym"=>(-1,-1),
)

const _BETWEEN = Dict(
    "xp"  => Dict("Cr1"=>String[],          "Cr2"=>["Cr1"],            "Cr3"=>["Cr1"]),
    "yp"  => Dict("Cr1"=>["Cr1"],           "Cr2"=>["Cr1","Cr2"],      "Cr3"=>["Cr1","Cr3"]),
    "xyp" => Dict("Cr1"=>String[],          "Cr2"=>["Cr1"],            "Cr3"=>["Cr1"]),
    "xm"  => Dict("Cr1"=>["Cr2","Cr3"],     "Cr2"=>String[],           "Cr3"=>String[]),
    "ym"  => Dict("Cr1"=>["Cr1","Cr2","Cr3"],"Cr2"=>["Cr2"],           "Cr3"=>["Cr3"]),
    "xym" => Dict("Cr1"=>["Cr2","Cr3"],     "Cr2"=>String[],           "Cr3"=>String[]),
)

@inline _lin(edge, i, j, a) = ((a-1)*edge + (j-1))*edge + i

"""
    build_cr3te6(edge; D=-0.14, B=0.0) -> HeisenbergModel

构建 edge×edge 的 Cr₃Te₆ 三子格 HeisenbergModel。

注意：旧代码的 between-cell 字典是**非对称**的（存在只单向列出的半键），
这会让哈密顿量不自洽（翻转 A 看到某键、翻转 B 却看不到）。这里把所有生成的有向边
折叠成**无向键**（去重），再对称展开成邻接表，保证 delta/total 能量严格自洽。
"""
function build_cr3te6(edge::Integer; D::Real=-0.14, B::Real=0.0)
    edge = Int(edge)
    nsite = edge * edge * 3
    Jd = cr3te6_Jdict()

    # 收集无向键：键为 (min,max)，值为 J（碰撞时校验一致）
    bonds = Dict{Tuple{Int,Int},Float64}()
    function addbond!(a, b, J)
        a == b && return
        key = a < b ? (a, b) : (b, a)
        if haskey(bonds, key)
            @assert isapprox(bonds[key], J) "bond $key J 冲突: $(bonds[key]) vs $J"
        else
            bonds[key] = J
        end
    end

    for i in 1:edge, j in 1:edge, a in 1:3
        atom = CR3TE6_ATOMS[a]
        s = _lin(edge, i, j, a)
        for t in _IN_CELL[atom]
            addbond!(s, _lin(edge, i, j, _ATOM_IDX[t]), Jd[(atom, t)])
        end
        for (sh, (di, dj)) in _SHIFT
            ni = mod1(i + di, edge); nj = mod1(j + dj, edge)
            for t in _BETWEEN[sh][atom]
                addbond!(s, _lin(edge, ni, nj, _ATOM_IDX[t]), Jd[(atom, t)])
            end
        end
    end

    # 对称展开成邻接表
    nb = [Tuple{Int,Float64}[] for _ in 1:nsite]
    for ((a, b), J) in bonds
        push!(nb[a], (b, J))
        push!(nb[b], (a, J))
    end
    return HeisenbergModel(nb; D=D, B=B)
end
