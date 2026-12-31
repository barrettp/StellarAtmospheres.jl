# Atomic data of one ion: levels and transitions, as read from a TLUSTY ion data file (e.g. `data/h1.dat`).
#
# The files have three sections, each introduced by a label record starting with `*`:
#   levels, continuum (bound-free) transitions, and line (bound-bound) transitions.
# The reader follows subroutine `RDATA` of tlusty208.f, but separates the file content from its
# interpretation: this file only decodes the records. Everything that depends on run options (frequency limits,
# opacity tables, hydrogen profile choices) is applied later.
#
# The integer switches of the data files are types: the treatment of level dissolution, the photoionization
# cross-section, the line profile and the collision target. Values that the file gives as numbers are decoded
# when it is read.

# ---------------------------------------------------------------------------------------------------
# levels

"The occupation probability of the level is calculated and used in the rate equations and the opacities (`IFWOP = 1`)."
struct Occupation end

"An iron-peak superlevel with a depth-dependent statistical weight from a generalized occupation probability (`IFWOP = 2`)."
struct Superlevel end

"A level that lumps together the Rydberg states of its series (`IFWOP < 0`); it has no energy of its own."
struct MergedLevel end

"""
    Dissolution

The treatment of level dissolution: `nothing` (the occupation probability is 1), [`Occupation`](@ref),
[`Superlevel`](@ref) or [`MergedLevel`](@ref).
"""
const Dissolution = Union{Nothing,Occupation,Superlevel,MergedLevel}

"""
    decode(Dissolution, ifwop) -> Dissolution

The treatment that the integer `ifwop` of a level record stands for.
"""
function decode(::Type{Dissolution}, ifwop::Integer)
    ifwop < 0 && return MergedLevel()
    ifwop == 0 && return nothing
    ifwop == 1 && return Occupation()
    ifwop == 2 && return Superlevel()
    throw(ArgumentError("unknown level dissolution mode IFWOP = $ifwop"))
end

"""
    LevelData{I,R}

One energy level as it appears in the file: `E` in the units given by its size (see [`measure`](@ref)),
statistical weight `g`, principal quantum number `n`, `label`, the treatment of its dissolution `mode` (a
[`Dissolution`](@ref)), and `group`, the model-ion flag `IMODL` that forms level groups for the linearization.
The obsolete frequency of the ODF (`FRODF`) is read and discarded.
"""
struct LevelData{I<:Integer,R<:Real}
    E::R
    g::R
    n::I
    label::String
    mode::Dissolution
    group::I
end

"""
    measure(level, index, iz) -> energy in erg

Ionization energy of a level. `index` is the position of the level within its ion (1 for the ground state)
and `iz` the ionic charge plus one. As in TLUSTY, an energy of 0 means the hydrogenic value for the
principal quantum number `index`, magnitudes between 1e-7 and 100 are eV, between 100 and 1e7 cm^-1, and above 1e7
Hz. The sign of the input is kept; a negative energy marks a level treated specially in TLUSTY.
A merged level gets energy 0.
"""
function measure(l::LevelData, index::Integer, iz::Integer)
    l.mode isa MergedLevel && return 0.0      # a level merged into a superlevel has no energy of its own
    e = abs(l.E)
    e0 = e
    K = constants()
    e == 0 && (e0 = K.EH * iz^2 / index^2)
    ENERGY_LIMITS[1] < e < ENERGY_LIMITS[2] && (e0 = K.EV_LEVEL * e)
    ENERGY_LIMITS[2] < e < ENERGY_LIMITS[3] && (e0 = K.HC * e)
    e > ENERGY_LIMITS[3] && (e0 = K.PLANCK * e)
    l.E >= 0 ? e0 : -e0
end

# magnitudes of the level energy in the data files: eV between these limits, then cm⁻¹ up to the second limit, then Hz
const ENERGY_LIMITS = (1e-7, 100.0, 1e7)
const FREQUENCY_MIN = 1e10    # a frequency below this value is a wavelength in Å

"Statistical weight of a level; 0 in the file means the hydrogenic value `2 index^2`."
weigh(l::LevelData, index::Integer) = l.g == 0 ? 2.0 * index^2 : l.g

"Principal quantum number of a level (0 in the file means the position `index` in the ion) and the LTE flag (negative input)."
function quantize(l::LevelData, index::Integer)
    n = l.n == 0 ? index : l.n
    abs(n), n < 0
end

# ---------------------------------------------------------------------------------------------------
# collisions

"The particle that collides with the ion, for a table of collision rates."
abstract type Target end
"Collisions with electrons."
struct Electron <: Target end
"Collisions with protons."
struct Proton <: Target end
"Collisions with neutral hydrogen."
struct Hydrogen <: Target end

"""
    decode(Target, kind) -> Target

The target that the integer `kind` of a collision record stands for: 1 electrons, 2 protons, 3 hydrogen.
"""
function decode(::Type{Target}, kind::Integer)
    kind == 1 && return Electron()
    kind == 2 && return Proton()
    kind == 3 && return Hydrogen()
    throw(ArgumentError("unknown collision target $kind"))
end

"The number that stands for a collision target in the data files."
encode(::Electron) = 1
encode(::Proton) = 2
encode(::Hydrogen) = 3

"A table of collision rates `Ω` at the temperatures `T` for one collision `target`."
struct TabularCollision{R<:Real}
    target::Union{Electron,Proton,Hydrogen}
    T::Vector{R}
    Ω::Vector{R}
end

# ---------------------------------------------------------------------------------------------------
# photoionization cross-sections

"""
    XSection

The photoionization cross-section of a bound-free transition, which the switch `IBF` of the data file selects.
The subtypes hold the parameters that the file gives, and [`absorb`](@ref) evaluates them.
"""
abstract type XSection end

"Hydrogenic cross-section; with `exact` the Gaunt factor is used, otherwise it is 1 (`IBF` = 1 or 0)."
struct Hydrogenic <: XSection
    exact::Bool
end

"Peach's cross-section `s₀, α, β, γ` (`IBF` = 2); `γ` is the cut-off wavelength or frequency, 0 for none."
struct Peach{R<:Real} <: XSection
    s₀::R
    α::R
    β::R
    γ::R
end

"The cross-section of Peach modified by Henry, `s₀, α, β, γ` (`IBF` = 3)."
struct Henry{R<:Real} <: XSection
    s₀::R
    α::R
    β::R
    γ::R
end

"Butler's fit `exp(s₀ + α log x + β log² x)` with `x = ν₀ / ν` (`IBF` = 4)."
struct Butler{R<:Real} <: XSection
    s₀::R
    α::R
    β::R
end

"The fits of Verner et al. (1996) and Verner and Yakovlev (1995), which are tabulated in the code (`IBF` = 5)."
struct Verner <: XSection end

"A polynomial in `log x`, `x = ν₀ / ν`, with six coefficients `coefs`, as DETAIL gives them (`IBF` = 6)."
struct Detailed{R<:Real} <: XSection
    coefs::NTuple{6,R}
end

"Hydrogenic cross-section with the Gaunt factors of Klaus Werner (`IBF` = 7)."
struct Werner <: XSection end

"""
    Helium(s)

The Opacity Project cross-sections of neutral helium with Fernley's cubic fits, hard-wired in the code: for the
states of multiplicity `s` = 1 (`IBF` = 11) or 3 (`IBF` = 13), or `s` = 0 for a level that averages the states of the same
`n` (`IBF` = 10).
"""
struct Helium <: XSection
    s::Int
end

"The fits of Koester (1985) to the cross-sections of the He I states of multiplicity `s` = 1 or 3 (`IBF` = 21 or 23)."
struct Koester <: XSection
    s::Int
end

"Tabulated cross-section: `x = log10(ν/ν₀)` and `logσ = log10(σ / 1e-18 cm²)` at the fit points (`IBF > 100`)."
struct Tabular{R<:Real} <: XSection
    x::Vector{R}
    logσ::Vector{R}
end

"""
Inner-shell photoionization data (`IBF` = 15): threshold energy `et`, shell parameters, and the fit
coefficients `b` (length `nax`) and `a` (11 by `nax`).
"""
struct InnerShell{I<:Integer,R<:Real} <: XSection
    et::R
    nmax::I
    iz::I
    nsh::I
    ss::R
    dx::R
    b::Vector{R}
    a::Matrix{R}
end

"The Opacity Project fits of the file `RBF.DAT` (`IBF` = 9, obsolete); not supported."
struct OpacityProject <: XSection end

"""
    Precomputed(ibf, ν, σ)

A cross-section pre-calculated for a level of an iron-peak ion (`IBF` = 50 to 99), in units of 10⁻¹⁸ cm² at the
frequencies `ν` (decreasing). The tables come from the file of the ion (`ODFSpec`), one for each continuum with a
mode other than 0, in the order of the levels (`SIGAVE`); until [`attach`](@ref) has read them both vectors are empty.
"""
struct Precomputed{R<:Real} <: XSection
    ibf::Int
    ν::Vector{R}
    σ::Vector{R}
end
Precomputed(ibf::Integer) = Precomputed(Int(ibf), Float64[], Float64[])

"A non-standard expression that a user-supplied routine gives (`IBF` < 0); not supported."
struct UserDefined <: XSection end

"A switch `IBF` that the code does not know."
struct Unknown <: XSection
    ibf::Int
end

"""
    take!(records, XSection, ibf) -> XSection

Read the cross-section that the switch `ibf` of a continuum record selects, with the records that follow the
transition record in the file (four numbers for `IBF` = 2 to 4, six for `IBF` = 6, and the table of `IBF` > 100).
"""
function Base.take!(recs::Records, ::Type{XSection}, ibf::Integer)
    ibf < 0 && return UserDefined()
    ibf <= 1 && return Hydrogenic(ibf == 1)
    if 2 <= ibf <= 4
        v = scan.(Float64, take!(recs, 4))
        return ibf == 2 ? Peach(v...) : ibf == 3 ? Henry(v...) : Butler(v[1], v[2], v[3])
    end
    ibf == 5 && return Verner()
    ibf == 6 && return Detailed(Tuple(scan.(Float64, take!(recs, 6))))
    ibf == 7 && return Werner()
    ibf == 9 && return OpacityProject()
    ibf == 10 && return Helium(0)
    ibf == 11 && return Helium(1)
    ibf == 13 && return Helium(3)
    ibf == 21 && return Koester(1)
    ibf == 23 && return Koester(3)
    if ibf > 100
        nfit = ibf - 100
        x = scan.(Float64, take!(recs, nfit))
        logσ = scan.(Float64, take!(recs, nfit))
        return Tabular(x, logσ)
    end
    50 <= ibf <= 99 && return Precomputed(ibf)
    Unknown(ibf)
end

# ---------------------------------------------------------------------------------------------------
# transitions

"""
    ContinuumData{I,R}

A bound-free transition record. `lower` and `upper` are level numbers within the ion as written (`upper` is
the continuum level, `>= 1000` for charge-exchange and inner-shell records). `mode` is the TLUSTY switch for the
treatment of the radiative rates, `xsection` the photoionization cross-section, `collision` the switch `ICOL` of the
formula for the collision rate, `linear` the range of the frequency points of the continuum that are linearized
(empty if none) and `σ₀` the cross-section at threshold in cm² that the collision formulas use (`OSC0`). `ν` is an explicitly given threshold frequency (Hz),
`νcut` the frequency of a pseudo-continuum edge (for |`mode`| 5 or 15), and `tables` any tabulated collision
rates. The dummy parameter `CPARAM` of the record is discarded.
"""
struct ContinuumData{I<:Integer,R<:Real}
    lower::I
    upper::I
    mode::I
    xsection::XSection
    collision::I
    linear::UnitRange{I}
    σ₀::R
    ν::Union{Nothing,R}
    νcut::Union{Nothing,R}
    tables::Vector{TabularCollision{R}}
end

"Damping parameters of a Voigt line profile: natural `Γnat`, Stark (three values) and van der Waals `ΓvdW`."
struct Damping{R<:Real}
    Γnat::R
    stark::NTuple{3,R}
    ΓvdW::R
end
Damping(Γnat, s₁, s₂, s₃, ΓvdW) = Damping(Γnat, (s₁, s₂, s₃), ΓvdW)

"""
    Profile

The absorption profile of a line, which `IPROF` selects: [`Doppler`](@ref), [`Voigt`](@ref), [`Stark`](@ref),
[`Lemke`](@ref), [`Tremblay`](@ref), [`Quasimolecular`](@ref), or one that is [`UserProfile`](@ref) or [`UnknownProfile`](@ref).
"""
abstract type Profile end

"Doppler profile (`IPROF` = 0)."
struct Doppler <: Profile end

"Voigt profile with its `damping` parameters, if the record gives them (`IPROF` = ±1)."
struct Voigt{R<:Real} <: Profile
    damping::Union{Nothing,Damping{R}}
end
Voigt(::Nothing) = Voigt{Float64}(nothing)

"Approximate Stark profile with Doppler broadening after Hubeny et al. (1994) (`IPROF` = ±2)."
struct Stark <: Profile end

"A profile of a hydrogen line from a table, which `assemble` reads from the files of its `dir`."
abstract type Tabulated <: Profile end

"Hydrogen line profile from the `table` of its line in `data/lemke.dat` (`IPROF` = ±3)."
struct Lemke <: Tabulated
    table::Union{Nothing,StarkTable{Float64}}
end
Lemke() = Lemke(nothing)

"Hydrogen line profile from the `table` of its line in `data/tremblay.dat` (`IPROF` = ±4)."
struct Tremblay <: Tabulated
    table::Union{Nothing,StarkTable{Float64}}
end
Tremblay() = Tremblay(nothing)

"Lyman α or β profile from the `table` of Koester, with the satellites of H₂⁺ and H₂ (`IPROF` = ±5)."
struct Quasimolecular <: Tabulated
    table::Union{Nothing,LymanTable}
end
Quasimolecular() = Quasimolecular(nothing)

# A Lyman line of hydrogen with quasi-molecular satellites, which leave half of the Stark wings of `profile` to it.
# `tables` are those whose satellites the populations of this line weigh
struct Perturbed{P<:Profile} <: Profile
    profile::P
    tables::Vector{SatelliteTable}
end

# the profile of a line without its satellites, and the share of its Stark wings that they leave to it
plain(p) = p                                        # a continuum has none
plain(p::Perturbed) = p.profile
share(::Profile) = 1.0
share(gas::NamedTuple) = get(gas, :share, 1.0)      # the whole, where nothing says
share(p::Perturbed) = p.profile isa Quasimolecular ? 1.0 : SATELLITE_SHARE

# the profile of the line from the ground level of hydrogen to the level m, with the satellites of the lines up to
# `satellites` from the tables of `dir/data`
function perturb(::Behaviour, p::Profile, satellites::Union{Nothing,Symbol}, dir::AbstractString, m::Integer)
    m <= extent(satellites) ? Perturbed(p, [select(SatelliteTable, joinpath(dir, "data"), m)]) : p
end
# Koester's tables have satellites of their own
perturb(::Corrected, p::Quasimolecular, satellites::Union{Nothing,Symbol}, dir::AbstractString, m::Integer) = p
# 3.02 weighs those of Lyβ with the populations of Lyα, and reads none of Lyγ
function perturb(::Tlusty302, p::Profile, satellites::Union{Nothing,Symbol}, dir::AbstractString, m::Integer)
    top = min(extent(satellites), 3)
    m <= top || return p
    Perturbed(p, m == 2 ? [select(SatelliteTable, joinpath(dir, "data"), j) for j in 2:top] : SatelliteTable[])
end

# the file of the tables of a profile
source(::Lemke) = "lemke.dat"
source(::Tremblay) = "tremblay.dat"
source(::Quasimolecular) = "dkdata"

# the profile with the table of its line, of the principal quantum numbers n and m, if `dir` has it
attach(p::Profile, dir::AbstractString, n::Integer, m::Integer) = p
function attach(p::Tabulated, dir::AbstractString, n::Integer, m::Integer)
    path = joinpath(dir, "data", source(p))
    isfile(path) ? typeof(p)(get(select(StarkTable, path), (n, m), nothing)) : p
end
function attach(p::Quasimolecular, dir::AbstractString, n::Integer, m::Integer)
    folder = joinpath(dir, "data", source(p))
    isdir(folder) ? Quasimolecular(select(LymanTable, folder, m)) : p
end

"A profile that a user-supplied routine gives (`IPROF` ≥ 10); not supported."
struct UserProfile <: Profile end

"A switch `IPROF` that the code does not know."
struct UnknownProfile <: Profile
    iprof::Int
end

"""
    decode(Profile, iprof[, damping]) -> (profile, exact)

The profile that the integer `iprof` of a line record stands for, with `exact` true for a negative one (the profile
at the farthest frequency points is evaluated exactly instead of set to zero). A [`Voigt`](@ref) profile carries
`damping`.
"""
function decode(::Type{Profile}, iprof::Integer, damping = nothing)
    p = abs(iprof)
    exact = iprof < 0
    p == 0 && return (Doppler(), exact)
    p == 1 && return (Voigt(damping), exact)
    p == 2 && return (Stark(), exact)
    p == 3 && return (Lemke(), exact)
    p == 4 && return (Tremblay(), exact)
    p >= 10 && return (UserProfile(), exact)
    (UnknownProfile(p), exact)
end

"""
    Sampling{I,R}

How the profile of a line is sampled: `varying` (depth-dependent profile), `scheme` (frequency-point scheme),
`nν` points, `xmax` (extent in Doppler widths), `T_std` (standard temperature) and `grid = (x, w)`, the read-in
points and weights for `scheme == 4`.
"""
struct Sampling{I<:Integer,R<:Real}
    varying::Bool
    scheme::I
    nν::I
    xmax::R
    T_std::R
    grid::Union{Nothing,Tuple{Vector{R},Vector{R}}}
end

"The four-interval integration scheme of a merged superline (`|mode| == 2`): `n` points at spacings `Δx`, and `n₄` points in the wing."
struct Superline{I<:Integer,R<:Real}
    n::NTuple{3,I}
    Δx::NTuple{3,R}
    n₄::I
end

"""
    LineData{I,R}

A bound-bound transition record, like [`ContinuumData`](@ref), with the `profile` of the line (a [`Profile`](@ref); `exact`
if it is evaluated exactly at the farthest frequency points), its oscillator strength `f`, the collision parameter
`c₀` (`CPARAM`) and the frequency `ν` (Hz) if the record gives one. `sampling` describes the frequency points of
|`mode`| = 1 lines, and `superline` the integration scheme of |`mode`| = 2.
"""
struct LineData{I<:Integer,R<:Real}
    lower::I
    upper::I
    mode::I
    profile::Profile
    exact::Bool
    collision::I
    linear::UnitRange{I}
    f::R
    c₀::R
    ν::Union{Nothing,R}
    sampling::Union{Nothing,Sampling{I,R}}
    superline::Union{Nothing,Superline{I,R}}
    tables::Vector{TabularCollision{R}}
end

"""
    AtomicData{I,R}

The data of one explicit ion: `levels`, `continuum` and `lines` transitions, the energy `bands` of iron
superlevels `(even, odd)` in cm^-1 if the file has them, and any other unread `trailer` records.
"""
struct AtomicData{I<:Integer,R<:Real}
    levels::Vector{LevelData{I,R}}
    continuum::Vector{ContinuumData{I,R}}
    lines::Vector{LineData{I,R}}
    bands::Union{Nothing,Tuple{Vector{R},Vector{R}}}
    trailer::Vector{String}
end

Base.show(io::IO, a::AtomicData) =
    print(io, "AtomicData(", length(a.levels), " levels, ", length(a.continuum), " continuum and ",
          length(a.lines), " line transitions)")

"""
    attach(data::AtomicData, path) -> AtomicData

`data` with the tables of the file `path` as the [`Precomputed`](@ref) cross-sections of its continua. The file has the
element, the charge and the number of tables, then for each table the number, the energy, a weight and the number of
points, followed by one frequency and cross-section for each point, with increasing frequencies. As `SIGAVE` does,
the tables go to the continua with a mode other than 0 in order, and a table that no continuum takes is left unread.
"""
function attach(data::AtomicData{I,R}, path::AbstractString) where {I,R}
    recs = open(io -> Records(io; comments = false), path)
    take!(recs, 3)                                         # IERR, IZRR, NLRR
    continuum = similar(data.continuum)
    for (k, c) in enumerate(data.continuum)
        x = c.xsection
        if x isa Precomputed && c.mode != 0
            n = scan(Int, take!(recs, 4)[4])
            v = [scan.(Float64, take!(recs, 2)) for _ in 1:n]
            x = Precomputed(x.ibf, reverse!([p[1] for p in v]), reverse!([p[2] for p in v]))
        end
        continuum[k] = ContinuumData(c.lower, c.upper, c.mode, x, c.collision, c.linear, c.σ₀, c.ν, c.νcut, c.tables)
    end
    AtomicData{I,R}(data.levels, continuum, data.lines, data.bands, data.trailer)
end

@compare LevelData TabularCollision Peach Henry Butler Detailed Tabular InnerShell ContinuumData
@compare Damping Voigt Sampling Superline LineData AtomicData

# frequencies may be given as wavelengths in Angstrom (values below 1e10)
normalize(x::Real) = x < FREQUENCY_MIN ? constants().LIGHT / x : x

function collide!(recs::Records, ncol::Integer)
    out = TabularCollision{Float64}[]
    for _ in 1:ncol
        h = take!(recs, 2)
        kind, n = scan(Int, h[1]), scan(Int, h[2])
        temps = scan.(Float64, take!(recs, n))
        rates = scan.(Float64, take!(recs, n))
        push!(out, TabularCollision(decode(Target, kind), temps, rates))
    end
    out
end

# the first nine values of a transition record, and the optional tenth (number of collision tables)
function decode(vals)
    length(vals) >= 9 || return nothing
    ints = tryparse.(Int, vals[1:7])
    any(isnothing, ints) && return nothing
    osc = attempt(Float64, vals[8])
    cpar = attempt(Float64, vals[9])
    (osc === nothing || cpar === nothing) && return nothing
    ncol = length(vals) >= 10 ? something(tryparse(Int, vals[10]), 0) : 0
    (ii, jj, mode, ifancy, icolis, ifrq0, ifrq1) = ints
    (; ii, jj, mode, ifancy, icolis, ifrq0, ifrq1, osc, cpar, ncol)
end

# the range of the frequency points between `IFRQ0` and `IFRQ1`; empty if both are zero
points(ifrq0::Integer, ifrq1::Integer) = ifrq0 == 0 && ifrq1 == 0 ? (1:0) : (ifrq0:ifrq1)
# for a line IFRQ1 = 0 with IFRQ0 > 0 means up to its last point
cover(ifrq0::Integer, ifrq1::Integer) = ifrq0 > 0 && ifrq1 == 0 ? (ifrq0:typemax(ifrq0)) : points(ifrq0, ifrq1)

function penetrate!(recs::Records, jup::Integer)
    et = scan(Float64, take!(recs, 1)[1])
    v = take!(recs, 3)
    nmax, iz, nsh = scan(Int, v[1]), scan(Int, v[2]), scan(Int, v[3])
    ss = scan(Float64, take!(recs, 1)[1])
    nax = scan(Int, take!(recs, 1)[1])
    dx = scan(Float64, take!(recs, 1)[1])
    b = [scan(Float64, take!(recs, 1)[1]) for _ in 1:nax]
    a = zeros(11, nax)
    for j in 1:nax, i in 1:11
        a[i, j] = scan(Float64, take!(recs, 1)[1])
    end
    InnerShell(et, nmax, iz, nsh, ss, dx, b, a)
end

"""
    read(path_or_io, AtomicData; nlevels = nothing, ispodf = nothing)

Read an ion data file. With `nlevels` only the first `nlevels` levels and the transitions among them are kept
(the file may describe more levels than a run uses); records of other transitions are skipped, together with
their continuation records. Opacity sampling (`ispodf`) drops repeated ODF line records (|`mode`| 3 or 4) of the same
level pair,
as TLUSTY does when ODFs are used.
"""
function Base.read(io::IO, ::Type{AtomicData}; nlevels::Union{Nothing,Integer} = nothing,
    ispodf::Union{Nothing,Symbol} = nothing)
    recs = Records(io; comments = false)
    recs.pos = 2                                   # the first record is a label

    # ---- levels
    levels = LevelData{Int,Float64}[]
    while !eof(recs) && (nlevels === nothing ? !startswith(recs.lines[recs.pos], "*") : length(levels) < nlevels)
        v = take!(recs, 7)                         # the sixth value is the obsolete FRODF
        push!(levels, LevelData(scan(Float64, v[1]), scan(Float64, v[2]), scan(Int, v[3]), String(v[4]),
                                decode(Dissolution, scan(Int, v[5])), scan(Int, v[7])))
    end
    nlev = length(levels)
    while !eof(recs)                               # skip surplus levels and the section label
        r = recs.lines[recs.pos]; recs.pos += 1
        startswith(r, "*") && break
    end

    # ---- continuum transitions
    continuum = ContinuumData{Int,Float64}[]
    sawlabel = false
    while !eof(recs)
        rec = recs.lines[recs.pos]
        if startswith(rec, "*")
            recs.pos += 1; sawlabel = true
            break
        end
        vals = tokenize(rec)
        if isempty(vals)
            recs.pos += 1
            continue
        end
        t = decode(vals)
        t === nothing && throw(ArgumentError("cannot read continuum transition record: $rec"))
        recs.pos += 1
        mode = t.mode
        ν = nothing
        if abs(mode) > 100
            mode = mode > 0 ? mode - 100 : mode + 100
            ν = normalize(scan(Float64, take!(recs, 1)[1]))
        end
        νcut = nothing
        if abs(mode) == 5 || abs(mode) == 15
            νcut = normalize(scan(Float64, take!(recs, 1)[1]))
        end
        if t.ifancy == 15
            xsection = penetrate!(recs, t.jj)
            push!(continuum, ContinuumData(t.ii, t.jj, mode, xsection, t.icolis, points(t.ifrq0, t.ifrq1), t.osc,
                                           ν, νcut, TabularCollision{Float64}[]))
            continue
        end
        xsection = take!(recs, XSection, t.ifancy)
        tables = collide!(recs, t.ncol)
        push!(continuum, ContinuumData(t.ii, t.jj, mode, xsection, t.icolis, points(t.ifrq0, t.ifrq1), t.osc,
                                       ν, νcut, tables))
        nlevels !== nothing && t.ii >= nlev && break
    end
    if !sawlabel
        while !eof(recs)                           # skip records up to the label of the line section
            r = recs.lines[recs.pos]; recs.pos += 1
            startswith(r, "*") && break
        end
    end

    # ---- line transitions
    lines = LineData{Int,Float64}[]
    iip = jjp = 0
    while !eof(recs)
        rec = recs.lines[recs.pos]
        t = decode(tokenize(rec))
        t === nothing && break
        recs.pos += 1
        ii, jj, mode = t.ii, t.jj, t.mode
        if ispodf !== nothing
            repeated = ii == iip && jj == jjp
            if repeated && abs(mode) in (3, 4)
                collide!(recs, t.ncol)
                continue
            end
            iip, jjp = ii, jj
        end
        ν = nothing
        if abs(mode) > 100
            mode = mode > 0 ? mode - 100 : mode + 100
            ν = normalize(scan(Float64, take!(recs, 1)[1]))
        end
        if nlevels !== nothing && jj > nlev       # transition to a level that is not used
            if abs(mode) == 2
                take!(recs, 7)
            else
                abs(mode) == 1 && take!(recs, 1)
                abs(t.ifancy) == 1 && take!(recs, 1)
            end
            collide!(recs, t.ncol)
            continue
        end
        sampling = nothing
        superline = nothing
        damping = nothing
        if abs(mode) == 2
            v = take!(recs, 7)
            superline = Superline((scan(Int, v[1]), scan(Int, v[2]), scan(Int, v[3])),
                                  (scan(Float64, v[4]), scan(Float64, v[5]), scan(Float64, v[6])),
                                  scan(Int, v[7]))
        elseif mode != 0 && abs(mode) != 3 && abs(mode) != 4
            v = take!(recs, 5)
            varying, scheme, nν = scan(Bool, v[1]), scan(Int, v[2]), scan(Int, v[3])
            xmax, T_std = scan(Float64, v[4]), scan(Float64, v[5])
            if abs(t.ifancy) == 1
                w = scan.(Float64, take!(recs, 5))
                damping = Damping(w...)
            end
            grid = nothing
            if scheme == 4
                n = xmax < 0 ? nν : 2nν - 1     # XMAX >= 0 (0 means the default 4.55) is doubled to a full profile of 2nν-1 points
                w = scan.(Float64, take!(recs, 2n))
                grid = (w[1:n], w[n+1:2n])
            end
            sampling = Sampling(varying, scheme, nν, xmax, T_std, grid)
        end
        profile, exact = decode(Profile, t.ifancy, damping)
        tables = collide!(recs, t.ncol)
        push!(lines, LineData(ii, jj, mode, profile, exact, t.icolis, cover(t.ifrq0, t.ifrq1), t.osc, t.cpar,
                              ν, sampling, superline, tables))
    end

    # ---- energy bands of iron-peak superlevels
    bands = nothing
    if !eof(recs) && startswith(recs.lines[recs.pos], "*") && occursin("nergy bands", recs.lines[recs.pos])
        recs.pos += 1
        nev = scan(Int, take!(recs, 1)[1])
        even = scan.(Float64, take!(recs, nev))
        nod = scan(Int, take!(recs, 1)[1])
        odd = scan.(Float64, take!(recs, nod))
        bands = (even, odd)
    end

    AtomicData{Int,Float64}(levels, continuum, lines, bands, recs.lines[recs.pos:end])
end

Base.read(path::AbstractString, ::Type{AtomicData}; kw...) = open(io -> read(io, AtomicData; kw...), path)
