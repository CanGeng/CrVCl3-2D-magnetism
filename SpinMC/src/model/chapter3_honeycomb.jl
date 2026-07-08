#=
Chapter 3 honeycomb ferromagnets.

Two magnetic sites per cell on a periodic Lx x Ly honeycomb lattice. The
nearest-neighbor bonds connect A(i,j) to B(i,j), B(i-1,j), and B(i,j-1).
SpinMC uses H = sum J S_i.S_j + D sum Sz_i^2, so J < 0 is ferromagnetic.
=#

const MU_B_MEV_PER_T = 5.7883818060e-2

struct Chapter3Material
    name::String
    J::Float64
    D::Float64
    moment_muB::Float64
end

const CHAPTER3_MATERIALS = Dict{String,Chapter3Material}(
    "CrCl3" => Chapter3Material("CrCl3", -5.7085, 0.0080, 3.0),
    "VCl3"  => Chapter3Material("VCl3",  -3.6420, -0.6860, 2.0),
    "CrI3"  => Chapter3Material("CrI3", -11.69225, 0.2260, 3.0),
)

@inline _hc_site(Lx::Int, Ly::Int, ix::Int, iy::Int, sub::Int) =
    ((iy - 1) * Lx + (ix - 1)) * 2 + sub

function chapter3_material(name::AbstractString)
    key = String(name)
    haskey(CHAPTER3_MATERIALS, key) ||
        throw(ArgumentError("unknown Chapter 3 material: $name"))
    return CHAPTER3_MATERIALS[key]
end

function build_honeycomb(Lx::Integer, Ly::Integer; J::Real, D::Real=0.0,
                         B::Real=0.0, field_dir=nothing, atom_moment=nothing,
                         init_dir=nothing)
    lx = Int(Lx)
    ly = Int(Ly)
    lx > 0 && ly > 0 || throw(ArgumentError("Lx and Ly must be positive"))
    nsite = 2 * lx * ly
    nb = [Tuple{Int,Float64}[] for _ in 1:nsite]

    function addbond!(a::Int, b::Int)
        push!(nb[a], (b, Float64(J)))
        push!(nb[b], (a, Float64(J)))
    end

    for iy in 1:ly, ix in 1:lx
        a = _hc_site(lx, ly, ix, iy, 1)
        addbond!(a, _hc_site(lx, ly, ix, iy, 2))
        addbond!(a, _hc_site(lx, ly, mod1(ix - 1, lx), iy, 2))
        addbond!(a, _hc_site(lx, ly, ix, mod1(iy - 1, ly), 2))
    end

    return HeisenbergModel(nb; D=D, B=B, field_dir=field_dir,
                           atom_moment=atom_moment, init_dir=init_dir)
end

function build_chapter3_honeycomb(material::AbstractString, L::Integer;
                                  B::Real=0.0, field_dir=nothing,
                                  init_dir=nothing, moment_in_field_units::Bool=true)
    mat = chapter3_material(material)
    moment = moment_in_field_units ? mat.moment_muB * MU_B_MEV_PER_T : mat.moment_muB
    return build_honeycomb(L, L; J=mat.J, D=mat.D, B=B, field_dir=field_dir,
                           atom_moment=[moment, moment], init_dir=init_dir)
end
