include("elements.jl")
include("partitioncoeff.jl")

"""
    single(x) -> Float64

The value that TLUSTY computes with for a real literal written without a `D` exponent: such a literal is
single precision in Fortran, and is widened to double precision only where it meets a double-precision value.
"""
single(x::Real) = Float64(Float32(x))

"""
    horner(c, x) -> c[1] + x (c[2] + x (c[3] + …))

The polynomial with coefficients `c` in increasing order, by Horner's rule, without fused multiply-adds, in the order of operations of the Fortran fits.
"""
function horner(c::NTuple{N,<:Real}, x::Real) where {N}
    r = c[N]
    for i in N-1:-1:1
        r = c[i] + r * x
    end
    r
end

"""
    Chemistry

The chemical elements of a model, as set up by `STATE` with `MODE = 0`: which elements are considered
(`mode`: 0 not at all, 1 non-explicitly, with LTE ionization only, 2 explicitly), their highest ionization
stage, atomic weights, abundances normalized to the reference atom, and the derived particle sums
`ytot` (number of nuclei per reference atom), `wmy` (their mass in units of the hydrogen mass) and `wmm`
(mean mass per particle in g).

Create with `chemistry(spec)`.
"""
struct Chemistry{T<:Real}
    mode::Vector{Int}
    stage::Vector{Int}
    weight::Vector{T}
    abundance::Matrix{T}           # (element, depth), relative to the reference atom
    ytot::Vector{T}
    wmy::Vector{T}
    wmm::Vector{T}
    reference::Int                 # atomic number of the reference atom
    irwin::Int                     # IIRWIN: Irwin partition functions below 16000 K
    molecules::Int                 # IFMOL
    tmolim::T                      # TMOLIM
    irwintable::Union{Nothing,IrwinTable}   # Irwin partition functions, if their data file was found
end

Base.length(c::Chemistry) = length(c.mode)
ndepth(c::Chemistry) = length(c.ytot)

function Base.show(io::IO, c::Chemistry)
    n = count(>(0), c.mode)
    print(io, "Chemistry(", n, " elements, ", count(==(2), c.mode), " explicit, ", ndepth(c), " depths)")
end

"""
    chemistry(spec) -> Chemistry

Set up the chemical elements of `spec` as `STATE` does for `MODE = 0`: abundances (the solar table, or the
`abn` of the deck: positive absolute, negative relative to solar, above `1e6` depth dependent), the highest
ionization stages, and the sums over elements.
"""
function chemistry(spec::Spec{T}; dir::AbstractString = pwd(), nd::Integer = 70, refatom::Integer = 1, table::Integer = 0,
                   irwin::Integer = 1, irwintable::Integer = 1, molecules::Integer = 0, Tmolecules::Real = 9000.0,
                   kw...) where {T}
    ab = spec.abundances
    natoms = length(ab)
    natoms <= 30 || throw(ArgumentError("more than 30 elements are not supported yet"))
    spec.pfmode == 0 || throw(ArgumentError("Opacity Project partition functions (NATOMS < 0) are not supported yet"))
    teff = spec.object isa Star ? spec.object.teff : zero(T)
    solar = spec.iabset == 1 ? [10.0^(a - 12) for a in ABUNDANCE_ALT] :
            spec.iabset == 2 ? STANDARD_ABUNDANCE :
            [10.0^(a - 12) for a in ABUNDANCE_GS98]

    mode = zeros(Int, natoms)
    stage = zeros(Int, natoms)
    weight = T.(ATOMIC_WEIGHT[1:natoms])
    abund = zeros(T, natoms, nd)
    explicit = 0
    refatom = 0
    refabund = ones(T, nd)
    for i in 1:natoms
        a = ab[i]
        a.modpf == 0 || throw(ArgumentError("partition-function mode $(a.modpf) of element $i is not supported yet"))
        if a.mode == 0
            abund[i, :] .= solar[i] * 1e-10
            continue
        end
        mode[i] = a.mode == 1 ? 1 : 2
        stage[i] = HIGHEST_STAGE[i]
        if teff > 5e4
            i == 7 && (stage[i] = 6)
            i == 8 && (stage[i] = 7)
            i == 10 && (stage[i] = 9)
            i == 26 && (stage[i] = 9)
        end
        x = a.abundance > 0 ? a.abundance : a.abundance < 0 ? abs(a.abundance) * solar[i] : solar[i]
        if a.abundance > 1e6
            abund[i, :] .= a.profile
        else
            abund[i, :] .= x
        end
        if mode[i] == 2
            explicit += 1
            if explicit == refatom
                refatom = i
                refabund = abund[i, :]
            end
        end
    end
    if table > 0 || refabund[1] == 0
        refabund = ones(T, nd)
    end
    ytot = zeros(T, nd)
    wmy = zeros(T, nd)
    for i in 1:natoms
        mode[i] == 0 && continue
        abund[i, :] ./= refabund
        ytot .+= abund[i, :]
        wmy .+= abund[i, :] .* weight[i]
    end
    wmm = wmy .* constants().HMASS ./ ytot
    Chemistry{T}(mode, stage, weight, abund, ytot, wmy, wmm, refatom == 0 ? 1 : refatom,
                 irwin, molecules, T(Tmolecules), irwin > 0 ? loadirwin(dir, irwintable) : nothing)
end
