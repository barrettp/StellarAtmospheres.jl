# The lines of molecules in a spectrum: Synspec's molecular line lists (`INMOLI`), the choice of the lines that matter,
# and their profiles (`MOLOP`). They are Voigt profiles in local thermodynamic equilibrium, as those of the atomic lines,
# and are counted as far from their centers.

"""
    MolecularLine

A line of a [`MolecularLineList`](@ref).

- `λ`: vacuum wavelength, Å
- `molecule`: its Tsuji index, the place in the molecule data
- `loggf`: decimal logarithm of the oscillator strength times the statistical weight
- `E`: excitation energy of the lower level, cm⁻¹
- `γ`: radiative damping parameter (s⁻¹), and Stark and van der Waals parameters per perturbing particle
- `pressure`: broadening by H₂ and by helium of ExoMol, each a half width (cm⁻¹ atm⁻¹ at 296 K) and the exponent of
  its temperature dependence; zeros in a list without them, where `γ` has the van der Waals broadening
"""
struct MolecularLine{T<:Real}
    λ::T
    molecule::Int
    loggf::T
    E::T
    γ::NTuple{3,T}
    pressure::NTuple{4,T}
end

"""
    MolecularLineList

The lines of molecules of a line list of Synspec, in the order of their wavelengths. `read(path, MolecularLineList;
λ = (first, last))` reads a list in Synspec's text format (unit 20), of which it takes the lines between the vacuum
wavelengths `first` and `last` (Å). A record has the wavelength (nm, in air beyond 200 nm), the code of the molecule as
Kurucz has it (606 is C₂), log gf and the excitation energy (cm⁻¹), and then nothing, three damping parameters, or one
and the broadening by H₂ and helium. `merge` puts lists together.
"""
struct MolecularLineList{T<:Real} <: AbstractVector{MolecularLine{T}}
    lines::Vector{MolecularLine{T}}
end

Base.size(l::MolecularLineList) = size(l.lines)
Base.getindex(l::MolecularLineList, i::Int) = l.lines[i]
Base.IndexStyle(::Type{<:MolecularLineList}) = IndexLinear()
Base.show(io::IO, l::MolecularLineList) = print(io, "MolecularLineList(", length(l), " lines)")

Base.merge(a::MolecularLineList, b::MolecularLineList...) =
    MolecularLineList(sort!(vcat(a.lines, (l.lines for l in b)...); by = l -> l.λ))

# the codes of Kurucz and the Tsuji indices of the molecules (MOLIND); the others are left out
const MOLECULE_CODES = Dict(101 => 2, 106 => 5, 107 => 12, 108 => 4, 111 => 122, 112 => 32, 114 => 17, 116 => 16,
    120 => 34, 124 => 198, 126 => 214, 606 => 8, 607 => 7, 608 => 6, 614 => 21, 616 => 20, 707 => 9, 708 => 11,
    714 => 24, 716 => 23, 808 => 10, 812 => 126, 813 => 134, 814 => 25, 816 => 26, 820 => 179, 822 => 29, 823 => 30,
    10108 => 3)

# the damping parameters of a list without them (GSSTD, GWSTD), and the radiative one over 1/λ² with λ in nm
const MOLECULAR_STARK = degrade(3.1e-5)
const MOLECULAR_WAALS = degrade(1.0e-7)
const MOLECULAR_RADIATIVE = 2.4e13
const MOLECULAR_FIELDS = (9, 7, 4)

# the numbers of a record, as many as there are up to the most a list has
function fields(record::AbstractString)
    x = MVector{first(MOLECULAR_FIELDS),Float64}(undef)
    n = 0
    for token in eachsplit(record, (' ', ',', '\t'); keepempty = false)
        v = tryparse(Float64, token)
        v === nothing && break
        x[n+=1] = v
        n == length(x) && break
    end
    x, n
end

# the line of a record of a list with `np` numbers in each, or nothing for a molecule that is not known
function MolecularLine(x, np::Integer)
    λ, code, loggf, E = x[1], x[2], x[3], abs(x[4])
    molecule = get(MOLECULE_CODES, trunc(Int, code + 1.0e-4), 0)
    molecule == 0 && return nothing
    γ, pressure = if np == 9
        (x[5], 0.0, 0.0), (x[6], x[7], x[8], x[9])
    elseif np == 7
        (x[5], x[6], x[7]), (0.0, 0.0, 0.0, 0.0)
    else
        (MOLECULAR_RADIATIVE / λ^2, MOLECULAR_STARK, MOLECULAR_WAALS), (0.0, 0.0, 0.0, 0.0)
    end
    MolecularLine{Float64}(λ > AIR_LIMIT ? refract(10λ) : 10λ, molecule, loggf, E, γ, pressure)
end

function Base.read(io::IO, ::Type{MolecularLineList}; λ::Tuple{Real,Real} = (0.0, Inf))
    lines = MolecularLine{Float64}[]
    np = 0
    for record in eachline(io)
        x, n = fields(record)
        if np == 0                               # the first record tells the form of the list
            k = findfirst(<=(n), MOLECULAR_FIELDS)
            k === nothing && throw(ArgumentError("a record of a molecular line list has 4, 7 or 9 numbers"))
            np = MOLECULAR_FIELDS[k]
        end
        n >= np || continue
        line = MolecularLine(x, np)
        line === nothing && continue
        line.λ < λ[1] && continue
        line.λ > λ[2] && break
        push!(lines, line)
    end
    MolecularLineList(lines)
end

Base.read(path::AbstractString, ::Type{MolecularLineList}; kw...) =
    open(io -> read(io, MolecularLineList; kw...), path)

"""
    SelectedMolecularLine

A line of a molecule that [`select`](@ref) keeps, with what its profile needs: the [`MolecularLine`](@ref) `line`, the
frequency `ν` (Hz), the natural logarithm `gf` as in a [`SelectedLine`](@ref), the excitation energy `χ` (K), the damping
parameters `γ`, the `weight` of the molecule (hydrogen masses) and the `reach` (Hz).
"""
struct SelectedMolecularLine{T<:Real}
    line::MolecularLine{T}
    ν::T
    gf::T
    χ::T
    γ::NTuple{3,T}
    weight::T
    reach::T
end

const MOLECULAR_STARK_SCALE = degrade(3.125e-5)       # of the Stark parameter of a molecular line
const PRESSURE_BROADENING = degrade(4.1388e-12)       # 1e-6 c k, Hz per (cm⁻¹ atm⁻¹), K and particle cm⁻³
const PRESSURE_TEMPERATURE = 296.0                    # K, of the half widths of ExoMol

# the molecules take their wings as the light metals do
reach(ratio::Real) = 10ratio > 10 ? sqrt(10ratio) : CORE_REACH

"""
    select(lines::MolecularLineList, spec, atoms, model, λ; kw...) -> Vector{SelectedMolecularLine}

The lines of molecules that matter for the spectrum, chosen as the atomic lines are, with the same keywords. The model
needs molecules (`molecules = true`).
"""
function select(lines::MolecularLineList{R}, spec::Spec{<:Real,<:Star}, atoms::Atoms, model::Model,
                λ::AbstractVector{<:Real}; strength::Real = 1.0e-4, cutoff::Real = 10.0,
                depth::Integer = 2 * length(model.dm) ÷ 3, vturb::Real = 2.0, molecules::Bool = false,
                gas::Union{Nothing,Gas} = nothing, kw...) where {R}
    nd = length(model.dm)
    1 <= depth <= nd || throw(ArgumentError("the standard depth must be one of the $nd depth points"))
    strength > 0 || throw(ArgumentError("the strength of the weakest line must be positive"))
    all(>(0), λ) || throw(ArgumentError("wavelengths must be positive"))
    gas = equilibrate(spec, model; molecules, gas, kw...)
    gas === nothing && throw(ArgumentError("the lines of molecules need `molecules = true`"))
    first, last = extrema(λ)
    K = constants()

    ν = [K.LIGHT / first, K.LIGHT / last]
    χ, _, σ = absorb(spec, atoms, dissolve!(tabulate(atoms, ν; program = Synthesis), atoms; kw...), model; kw..., gas)
    continuum = min(χ[1, depth] - σ[1, depth], χ[2, depth] - σ[2, depth])

    T = model.temp[depth]
    speed = thermal(T, vturb)
    chosen = SelectedMolecularLine{R}[]
    for line in lines
        first - cutoff <= line.λ <= last + cutoff || continue
        gf = K.LN10 * line.loggf - STRENGTH_SHIFT
        excitation = line.E * WAVENUMBER_KELVIN
        x = gf - excitation / T
        x > NEGLIGIBLE_EXPONENT || continue
        width = 1.0e8 / anchor(behaviour(), line, first) * speed
        ratio = exp(x) * gas.molecules[line.molecule, depth] / (width * continuum * strength)
        ratio >= 1 || continue
        γrad, γstark, γwaals = line.γ
        push!(chosen, SelectedMolecularLine{R}(line, K.LIGHT / line.λ, gf, excitation,
                                               (γrad, γstark * MOLECULAR_STARK_SCALE, γwaals),
                                               gas.weights[line.molecule], reach(ratio) * width))
    end
    chosen
end

# the lines of molecules of a spectrum: none, those of a selection, or those chosen from a list
select(::Nothing, spec::Spec{<:Real,<:Star}, atoms::Atoms, model::Model, λ::AbstractVector{<:Real}; kw...) =
    SelectedMolecularLine{Float64}[]
select(lines::AbstractVector{<:SelectedMolecularLine}, spec::Spec{<:Real,<:Star}, atoms::Atoms, model::Model,
       λ::AbstractVector{<:Real}; kw...) = lines

anchor(::Behaviour, line::MolecularLine, first::Real) = line.λ
anchor(::Tlusty, line::MolecularLine, first::Real) = first

# MOLSET finds the point nearest to a molecular line one point at a time, INISET that to an atomic line two at a time
pace(::SelectedMolecularLine) = 1

# what the lines of molecules need of the gas at depth id: the molecules over their partition functions and the
# densities of those that broaden
perturber(gas::Gas, id::Integer) = (u = view(gas.molecules, :, id), h2 = gas.h2[id], helium = gas.helium[id])

function center(line::SelectedMolecularLine, b::Behaviour, ν::Real, T::Real, ne::Real, broadening::Real, n,
                vturb::Real)
    Δν = ν * doppler(b, T, line.weight, vturb)
    κ = exp(line.gf - line.χ / T) * n.u[line.line.molecule] / Δν
    γH2, xH2, γHe, xHe = line.line.pressure
    t = PRESSURE_TEMPERATURE / T
    w = PRESSURE_BROADENING * T * (t^xH2 * γH2 * n.h2 + t^xHe * γHe * n.helium)       # a half width, Hz
    Γ = line.γ[1] + line.γ[2] * ne + line.γ[3] * broadening + 4π * w
    κ, damping(b, Γ, Δν), Δν
end

wavelength(λ::Real) = λ
wavelength(line::SelectedMolecularLine) = line.line.λ

# the lines of molecules of an interval of Synspec (MOLSET): those within a fifth of `cutoff` (Å) of its wavelengths
# whose reach, with the spacing of the points, gets to it
function window(lines::AbstractVector{<:SelectedMolecularLine}, λ::AbstractVector, ν::AbstractVector, spaced::Real,
                cutoff::Real)
    from = searchsortedfirst(lines, λ[1] - cutoff / 5; by = wavelength)
    to = searchsortedlast(lines, λ[end] + cutoff / 5; by = wavelength)
    [i for i in from:to if !(lines[i].line.λ < λ[1] && lines[i].ν - ν[1] > lines[i].reach + spaced) &&
                           !(ν[end] - lines[i].ν > lines[i].reach + spaced)]
end
