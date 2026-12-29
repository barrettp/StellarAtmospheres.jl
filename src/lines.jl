# The line list of Synspec, and the choice of the lines that matter for a spectrum (`INILIN`). A line is kept if at its
# center, at the standard depth, it is not too weak beside the continuum.

"""
    SpectralLine

A line of a [`LineList`](@ref).

- `λ`: vacuum wavelength, Å
- `atom`, `stage`: atomic number, and ionization stage (1 for the neutral)
- `loggf`: decimal logarithm of the oscillator strength times the statistical weight
- `E`, `J`: excitation energies (cm⁻¹) and angular momenta of the lower and the upper level
- `γ`: decimal logarithms of the radiative, Stark and van der Waals damping parameters, 0 where the list has none
"""
struct SpectralLine{T<:Real}
    λ::T
    atom::Int
    stage::Int
    loggf::T
    E::NTuple{2,T}
    J::NTuple{2,T}
    γ::NTuple{3,T}
end

"""
    LineList

The lines of a line list of Synspec, in the order of their wavelengths. `read(path, LineList; λ = (first, last))`
reads a list in Synspec's text format (unit 19), of which it takes the lines between the vacuum wavelengths `first` and
`last` (Å). As in Synspec's lists, the wavelengths of the file beyond 2000 Å are those in air; they are converted to
vacuum.
"""
struct LineList{T<:Real} <: AbstractVector{SpectralLine{T}}
    lines::Vector{SpectralLine{T}}
end

Base.size(l::LineList) = size(l.lines)
Base.getindex(l::LineList, i::Int) = l.lines[i]
Base.IndexStyle(::Type{<:LineList}) = IndexLinear()
Base.show(io::IO, l::LineList) = print(io, "LineList(", length(l), " lines)")

const RECORD_FIELDS = 11                  # λ (nm), code, loggf, E, J, E, J, three damping parameters, and a flag

# the numbers at the start of a record of a line list, or nothing if it has too few of them or one does not parse, as
# where two numbers run together
function numbers(record::AbstractString)
    x = MVector{RECORD_FIELDS,Float64}(undef)
    n = 0
    for token in eachsplit(record)
        v = tryparse(Float64, token)
        v === nothing && return nothing
        x[n+=1] = v
        n == RECORD_FIELDS && return SVector(x)
    end
    nothing
end

const AIR_LIMIT = 200.0                        # nm: a list has wavelengths in air beyond it
const AIR_INDEX = (degrade(64.328), degrade(29498.1), 146.0, degrade(255.4), 41.0)     # of air, less 1, over 1e-6

# the vacuum wavelength (Å) of the wavelength λ in air, with Synspec's refractive index
function refract(λ::Real)
    a, b, c, d, e = AIR_INDEX
    s = 1.0e8 / (λ * λ)
    λ * ((a + b / (c - s) + d / (e - s)) * 1.0e-6 + 1)
end

# the line of a record, with the lower level first; a negative energy marks a predicted level
function SpectralLine(x::SVector{RECORD_FIELDS})
    λ, code, loggf, E₁, J₁, E₂, J₂ = x
    atom = trunc(Int, code)
    stage = trunc(Int, (code - atom + 1.0e-4) * 100) + 1
    lower, upper = (abs(E₁), J₁), (abs(E₂), J₂)
    lower[1] > upper[1] && ((lower, upper) = (upper, lower))
    wavelength = λ > AIR_LIMIT ? refract(10λ) : 10λ
    SpectralLine(wavelength, atom, stage, loggf, (lower[1], upper[1]), (lower[2], upper[2]), (x[8], x[9], x[10]))
end

function Base.read(io::IO, ::Type{LineList}; λ::Tuple{Real,Real} = (0.0, Inf))
    lines = SpectralLine{Float64}[]
    skip = false
    for record in eachline(io)
        if skip                                # the data of the line above for a profile of its own
            skip = false
            continue
        end
        x = numbers(record)
        x === nothing && continue
        skip = x[RECORD_FIELDS] != 0
        line = SpectralLine(x)
        line.λ < λ[1] && continue
        line.λ > λ[2] && break
        push!(lines, line)
    end
    LineList(lines)
end

Base.read(path::AbstractString, ::Type{LineList}; kw...) = open(io -> read(io, LineList; kw...), path)

"""
    SelectedLine

A line that [`select`](@ref) keeps, with what its profile needs.

- `line`: the [`SpectralLine`](@ref)
- `ν`: frequency, Hz
- `gf`: natural logarithm of √π e² gf / (m c), so that the line opacity is exp(gf - χ/T) times the population over the
  partition function and the profile in frequency
- `χ`: excitation energies of the lower and the upper level over Boltzmann's constant, K
- `γ`: radiative damping parameter (s⁻¹), and Stark and van der Waals parameters per perturbing particle
- `reach`: the distance from the center, Hz, to which the line is counted
- `levels`: for a line in NLTE, the ion among those of the atoms and its lower and upper level (0 where the line has no
  explicit level); three zeros for a line in LTE
"""
struct SelectedLine{T<:Real}
    line::SpectralLine{T}
    ν::T
    gf::T
    χ::NTuple{2,T}
    γ::NTuple{3,T}
    reach::T
    levels::NTuple{3,Int}
end

SelectedLine(line::SpectralLine{T}, ν, gf, χ, γ, reach) where {T} =
    SelectedLine{T}(line, ν, gf, χ, γ, reach, (0, 0, 0))

const STRENGTH_SHIFT = degrade(4.2014672)         # -ln(√π e² / (m c))
const WAVENUMBER_KELVIN = degrade(1.4387886)      # h c / k, cm K
const WAVENUMBER_EV = degrade(8067.6)             # cm⁻¹ of an electron volt
const RYDBERG_EV = degrade(13.595)                # ionization energy of hydrogen, eV
const MAXIMUM_NEFF2 = 25.0                        # of the effective quantum number of an upper level
const SYNSPEC_DAMPING = degrade(2.4734e-22)     # radiative damping over ν²
const STARK_DAMPING = degrade(1.0e-8)             # Stark damping of a level over n^5
const WAALS_DAMPING = degrade(4.5e-9)             # van der Waals damping over the mean square radius to the 0.4
const WAALS_POWER = degrade(0.4)
const THERMAL_SPEED2 = 1.4e7                      # square of the thermal speed over T, cm² s⁻² K⁻¹, for mass 12
const CORE_REACH = degrade(3.17)                  # Doppler widths to which a weak metal line is counted
const NEGLIGIBLE_EXPONENT = -30.0                 # of a line that is not considered at all
const SYNSPEC_EXPONENT = -50.0                    # the same for SYNSPEC 2.01
const HYPERION = 31                               # the first element without partition functions here
const LEVEL_WAVENUMBER = degrade(5.03411142e15)   # 1/(h c), cm⁻¹ per erg

# the exponent of a line's strength below which it is not considered
reject(::Behaviour) = NEGLIGIBLE_EXPONENT
reject(::Tlusty302) = SYNSPEC_EXPONENT

# whether a line of the list is used: with `ionizedhelium` those of He II are computed like hydrogen's
listed(line::SpectralLine, ionizedhelium::Bool) = !(ionizedhelium && line.atom == 2 && line.stage == 2)

# the logarithms of the damping parameters of a line, or their estimates where the list has none
function broaden(line::SpectralLine, ν::Real)
    K = constants()
    z = line.stage
    ionization = z <= length(ELEMENTS[line.atom].χ) ? ELEMENTS[line.atom].χ[z] : 0.0
    n² = z^2 * (RYDBERG_EV / (ionization - line.E[2] / WAVENUMBER_EV))
    (n² <= 0 || n² > MAXIMUM_NEFF2) && (n² = MAXIMUM_NEFF2)
    γrad, γstark, γwaals = line.γ
    radiative = γrad > 0 ? exp(K.LN10 * γrad) : SYNSPEC_DAMPING * ν^2
    stark = γstark != 0 ? exp(K.LN10 * γstark) : STARK_DAMPING * n² * n² * sqrt(n²)
    r² = line.atom < 21 ? 2.5 * (n² / z)^2 : line.atom < 45 ? (45 - line.atom) / z : 0.5
    waals = γwaals != 0 ? exp(K.LN10 * γwaals) : WAALS_DAMPING * r²^WAALS_POWER
    (radiative, stark, waals)
end

# The excitation energies, cm⁻¹, up to which each level of each ion takes the lines (`NLTSET` of Synspec): halfway to
# the next level, and for the last the ionization energy. Hydrogen, helium and ions of one level take none.
function bound(atoms::Atoms)
    map(atoms.ions) do ion
        (ion.atom <= 2 || ion.nfirst == ion.nlast) && return Float64[]
        ground = atoms.levels[ion.nfirst].E
        energy(i) = (ground - atoms.levels[i].E) * LEVEL_WAVENUMBER
        [i < ion.nlast ? (energy(i) + energy(i + 1)) / 2 : ground * LEVEL_WAVENUMBER for i in ion.nfirst:ion.nlast]
    end
end

# the ion of a line and its lower and upper level, three zeros for a line in LTE
assign(line::SpectralLine, atoms::Atoms, ::Nothing) = (0, 0, 0)

function assign(line::SpectralLine, atoms::Atoms, limits::AbstractVector)
    k = findfirst(i -> i.atom == line.atom && i.iz == line.stage && !isempty(limits[i.index]), atoms.ions)
    k === nothing && return (0, 0, 0)
    ion = atoms.ions[k]
    function level(E)
        j = findfirst(>=(E), limits[ion.index])
        j === nothing ? 0 : ion.nfirst + j - 1
    end
    lower = level(line.E[1])
    (k, lower, lower == 0 ? 0 : level(line.E[2]))
end

# the distance to which a line is counted, in Doppler widths, from its opacity over the threshold at its center
function extent(atom::Integer, ratio::Real)
    atom <= 2 && return sqrt(10 * ratio)
    x = atom <= 14 ? 10 * ratio : ratio
    x > 10 ? sqrt(x) : CORE_REACH
end

# Synspec sets the strength of the weakest line before it reads the tables of its detailed cross-sections (PHTX) and
# before INIMOD gives the number of helium atoms, so the continuum of that test lacks both. `omit!` takes the tables
# out of `table` and returns the switches of the sources to leave out.
omit!(::Behaviour, table::CrossSections, atoms::Atoms) = (;)

function omit!(::Tlusty, table::CrossSections, atoms::Atoms)
    for (j, k) in enumerate(table.transitions)
        atoms.transitions[k].data.xsection isa Precomputed && fill!(view(table.σ, :, j), 0)
    end
    (; heminus = false, ciah2he = false, ciahhe = false)
end

# The wavelength at which the Doppler width of the selection is taken. Synspec takes the start of the spectrum for all
# lines.
anchor(::Behaviour, line::SpectralLine, first::Real) = line.λ
anchor(::Tlusty208, line::SpectralLine, first::Real) = first

# the ionization stages of each element up to zinc that Synspec counts in a star of effective temperature teff
ceiling(atom::Integer, teff::Real) = teff > 3.0e4 ? (atom <= 8 ? atom + 1 : 9) : ELEMENTS[atom].stage

# the atoms of each stage over its partition function of the elements up to zinc, per cm³, at depth id
function inventory(spec::Spec, composed::Abundances, model::Model, id::Integer)
    T, ne = model.temp[id], model.elec[id]
    n = hydrogen(spec, composed, model, id)
    teff = emit(spec.object)
    table = composed.irwintable              # Synspec takes Irwin's partition functions of the atoms
    [n * abundance(spec, composed, i, id) .* ionize(i, ceiling(i, teff), T, ne; table) for i in 1:HYPERION-1]
end

"""
    select(lines, spec, atoms, model, λ; strength = 1e-4, cutoff = 10, depth, vturb = 2) -> Vector{SelectedLine}

The lines of a [`LineList`](@ref) that matter for the spectrum of the `model` of a star between the smallest and the
largest of the vacuum wavelengths `λ` (Å), as Synspec chooses them: those within `cutoff` (Å) of these whose opacity at
the center, at the standard `depth`, is at least `strength` times that of the continuum. The lines have the thermal
velocity of an atom of mass 12 and the turbulent velocity `vturb` (km/s). The other keywords are those of
[`synthesize`](@ref).

Lines of hydrogen are left out, since their profiles are computed apart (see [`StarkLines`](@ref)), and so are those of
He II with `ionizedhelium = true`, and those of the elements above zinc, for which there are no partition functions
yet. With [`Tlusty208`](@ref) the Doppler width of every line is that at the start of the spectrum, and with
[`Tlusty302`](@ref) that of every line of a molecule.

With `nlte`, the default for a model that is not in LTE, a line of an ion with explicit levels, other than of hydrogen
and helium, is assigned to the levels that hold its energies, as Synspec assigns it (`NLTSET`), and takes their
populations: a level holds the energies up to halfway to the next, and the last those up to the ionization energy.
"""
function select(lines::LineList{R}, spec::Spec{<:Real,<:Star}, atoms::Atoms, model::Model,
                λ::AbstractVector{<:Real}; strength::Real = 1.0e-4, cutoff::Real = 10.0,
                depth::Integer = 2 * length(model.dm) ÷ 3, vturb::Real = 2.0, ionizedhelium::Bool = false,
                molecules::Bool = false, gas::Union{Nothing,Gas} = nothing, nlte::Bool = !spec.lte, kw...) where {R}
    nd = length(model.dm)
    limits = nlte ? bound(atoms) : nothing
    1 <= depth <= nd || throw(ArgumentError("the standard depth must be one of the $nd depth points"))
    strength > 0 || throw(ArgumentError("the strength of the weakest line must be positive"))
    all(>(0), λ) || throw(ArgumentError("wavelengths must be positive"))
    first, last = extrema(λ)
    K = constants()

    # the smaller of the thermal opacities of the continuum at both ends of the spectrum
    ν = [K.LIGHT / first, K.LIGHT / last]
    gas = equilibrate(spec, model; molecules, gas, kw...)
    table = dissolve!(tabulate(atoms, ν; program = Synthesis), atoms; kw...)
    omitted = omit!(behaviour(), table, atoms)
    χ, _, σ = absorb(spec, atoms, table, model; kw..., molecules, gas, omitted...)
    continuum = min(χ[1, depth] - σ[1, depth], χ[2, depth] - σ[2, depth])

    n = gas === nothing ? inventory(spec, compose(spec; kw..., nd), model, depth) : gas.atoms[depth]
    T = model.temp[depth]
    speed = thermal(T, vturb)

    chosen = SelectedLine{R}[]
    heavy = 0
    for line in lines
        first - cutoff <= line.λ <= last + cutoff || continue
        2 <= line.atom <= length(ELEMENTS) || continue
        listed(line, ionizedhelium) || continue
        if line.atom >= HYPERION
            heavy += 1
            continue
        end
        line.stage <= ceiling(line.atom, emit(spec.object)) || continue
        gf = K.LN10 * line.loggf - STRENGTH_SHIFT
        excitation = line.E .* WAVENUMBER_KELVIN
        x = gf - excitation[1] / T
        x > reject(behaviour()) || continue
        width = 1.0e8 / anchor(behaviour(), line, first) * speed
        ratio = exp(x) * n[line.atom][line.stage] / (width * continuum * strength)
        ratio >= 1 || continue
        νline = K.LIGHT / line.λ
        push!(chosen, SelectedLine{R}(line, νline, gf, excitation, broaden(line, νline),
                                      extent(line.atom, ratio) * width, assign(line, atoms, limits)))
    end
    heavy > 0 && @warn "left out $heavy lines of elements above zinc, which have no partition functions yet"
    chosen
end
