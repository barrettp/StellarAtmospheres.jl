# Atomic data of one ion: levels and transitions, as read from a TLUSTY ion data file (e.g. `data/h1.dat`).
#
# The files have three sections, each introduced by a label record starting with `*`:
#   levels, continuum (bound-free) transitions, and line (bound-bound) transitions.
# The reader follows subroutine `RDATA` of tlusty208.f, but separates the file content from its
# interpretation: this file only decodes the records. Everything that depends on run options (frequency limits,
# opacity tables, hydrogen profile choices) is applied later.

"""
    LevelData{T}

One energy level as it appears in the file: `energy` in the units given by its size (see
[`levelenergy`](@ref)), statistical weight `g`, principal quantum number `nquant`, `label`, the ODF flag `ifwop`
(`< 0` for a level merged into a superlevel), the ODF frequency `frodf`, and the model-ion flag `imodl`.
"""
struct LevelData{T<:Real}
    energy::T
    g::T
    nquant::Int
    label::String
    ifwop::Int
    frodf::T
    imodl::Int
end

"""
    levelenergy(level, index, iz) -> energy in erg

Ionization energy of a level. `index` is the position of the level within its ion (1 for the ground state)
and `iz` the ionic charge plus one. As in TLUSTY, an energy of 0 means the hydrogenic value for the
principal quantum number `index`, magnitudes between 1e-7 and 100 are eV, between 100 and 1e7 cm^-1, and above 1e7
Hz. The sign of the input is kept; a negative energy marks a level treated specially in TLUSTY.
A level with `ifwop < 0` (merged into a superlevel) gets energy 0.
"""
function levelenergy(l::LevelData, index::Integer, iz::Integer)
    l.ifwop < 0 && return 0.0                 # a level merged into a superlevel has no energy of its own
    e = abs(l.energy)
    e0 = e
    K = constants()
    e == 0 && (e0 = K.EH * iz^2 / index^2)
    ENERGY_LIMITS[1] < e < ENERGY_LIMITS[2] && (e0 = K.EV_LEVEL * e)
    ENERGY_LIMITS[2] < e < ENERGY_LIMITS[3] && (e0 = K.HC * e)
    e > ENERGY_LIMITS[3] && (e0 = K.PLANCK * e)
    l.energy >= 0 ? e0 : -e0
end

# magnitudes of the level energy in the data files: eV between these limits, then cm⁻¹ up to the second limit, then Hz
const ENERGY_LIMITS = (1e-7, 100.0, 1e7)
const FREQUENCY_MIN = 1e10    # a frequency below this value is a wavelength in Å

"Statistical weight of a level; 0 in the file means the hydrogenic value `2 index^2`."
levelweight(l::LevelData, index::Integer) = l.g == 0 ? 2.0 * index^2 : l.g

"Principal quantum number of a level (0 in the file means the position `index` in the ion) and the LTE flag (negative input)."
function levelquantum(l::LevelData, index::Integer)
    n = l.nquant == 0 ? index : l.nquant
    abs(n), n < 0
end

"A temperature-dependent collision rate table: `kind` 1 = electron, 2 = proton, 3 = hydrogen collisions."
struct CollisionTable{T<:Real}
    kind::Int
    temperature::Vector{T}
    rate::Vector{T}
end

"Photoionization cross-section given by the parameters `s0, alf, bet, gam` (`IFANCY` = 2, 3, 4)."
struct FitCrossSection{T<:Real}
    s0::T
    alf::T
    bet::T
    gam::T
end

"Cross-section from six fit parameters (`IFANCY` = 6)."
struct SixParameterCrossSection{T<:Real}
    c::NTuple{6,T}
end

"Tabulated cross-section: `x = log10(nu/nu0)` and `c = log10(sigma / 1e-18)` at the fit points (`IFANCY > 100`)."
struct TabulatedCrossSection{T<:Real}
    x::Vector{T}
    c::Vector{T}
end

"""
Inner-shell photoionization data (`IFANCY` = 15): threshold energy `et`, shell parameters, and the fit
coefficients `b` (length `nax`) and `a` (11 by `nax`).
"""
struct InnerShellCrossSection{T<:Real}
    et::T
    nmax::Int
    iz::Int
    nsh::Int
    ss::T
    dx::T
    b::Vector{T}
    a::Matrix{T}
end

const CrossSection{T} = Union{Nothing,FitCrossSection{T},SixParameterCrossSection{T},TabulatedCrossSection{T},
                              InnerShellCrossSection{T}}

"""
    ContinuumData{T}

A bound-free transition record. `lower` and `upper` are level numbers within the ion as written (`upper` is
the continuum level, `>= 1000` for charge-exchange and inner-shell records). `mode`, `ifancy`, `icolis`,
`ifrq0`, `ifrq1`, `osc` and `cpar` are the TLUSTY transition switches and parameters. `frequency` is
an explicitly given threshold frequency (Hz), `threshold` the frequency of a pseudo-continuum
edge (for |`mode`| 5 or 15), `cross` the cross-section data and `collisions` any tabulated collision rates.
"""
struct ContinuumData{T<:Real}
    lower::Int
    upper::Int
    mode::Int
    ifancy::Int
    icolis::Int
    ifrq0::Int
    ifrq1::Int
    osc::T
    cpar::T
    frequency::Union{Nothing,T}
    threshold::Union{Nothing,T}
    cross::CrossSection{T}
    collisions::Vector{CollisionTable{T}}
end

"Damping parameters of a Voigt line profile (`IFANCY` = ±1): natural, Stark (three values) and van der Waals."
struct Damping{T<:Real}
    gamr::T
    stark1::T
    stark2::T
    stark3::T
    vdwh::T
end

"""
    LineProfile{T}

How the profile of a line is sampled: `lcomp` (depth-dependent profile), `intmod` (frequency-point scheme),
`nf` points, `xmax` (extent in Doppler widths) and `tstd` (standard temperature); `damping` for Voigt lines and
`grid = (x, w)` the read-in points and weights for `intmod == 4`.
"""
struct LineProfile{T<:Real}
    lcomp::Bool
    intmod::Int
    nf::Int
    xmax::T
    tstd::T
    damping::Union{Nothing,Damping{T}}
    grid::Union{Nothing,Tuple{Vector{T},Vector{T}}}
end

"The four-interval integration scheme of a merged superline (`|mode| == 2`): points `kdo` at spacings `xdo`, and `kdo4` points in the wing."
struct Superline{T<:Real}
    kdo::NTuple{3,Int}
    xdo::NTuple{3,T}
    kdo4::Int
end

"""
    LineData{T}

A bound-bound transition record, like [`ContinuumData`](@ref) with `profile` for |`mode`| = 1 lines,
`superline` for |`mode`| = 2, and `frequency` an explicit line frequency (Hz).
"""
struct LineData{T<:Real}
    lower::Int
    upper::Int
    mode::Int
    ifancy::Int
    icolis::Int
    ifrq0::Int
    ifrq1::Int
    osc::T
    cpar::T
    frequency::Union{Nothing,T}
    profile::Union{Nothing,LineProfile{T}}
    superline::Union{Nothing,Superline{T}}
    collisions::Vector{CollisionTable{T}}
end

"""
    AtomicData{T}

The data of one explicit ion: `levels`, `continuum` and `lines` transitions, the energy `bands` of iron
superlevels `(even, odd)` in cm^-1 if the file has them, and any other unread `trailer` records.
"""
struct AtomicData{T<:Real}
    levels::Vector{LevelData{T}}
    continuum::Vector{ContinuumData{T}}
    lines::Vector{LineData{T}}
    bands::Union{Nothing,Tuple{Vector{T},Vector{T}}}
    trailer::Vector{String}
end

Base.show(io::IO, a::AtomicData) =
    print(io, "AtomicData(", length(a.levels), " levels, ", length(a.continuum), " continuum and ",
          length(a.lines), " line transitions)")

# value equality for the data records (default `==` would compare the arrays by identity)
for T in (:LevelData, :CollisionTable, :FitCrossSection, :SixParameterCrossSection, :TabulatedCrossSection,
          :InnerShellCrossSection, :ContinuumData, :Damping, :LineProfile, :Superline, :LineData, :AtomicData)
    @eval Base.:(==)(a::$T, b::$T) = all(getfield(a, f) == getfield(b, f) for f in fieldnames($T))
end

# frequencies may be given as wavelengths in Angstrom (values below 1e10)
tofrequency(x::Real) = x < FREQUENCY_MIN ? constants().LIGHT / x : x

function collisions!(d::Deck, ncol::Integer)
    out = CollisionTable{Float64}[]
    for _ in 1:ncol
        h = take!(d, 2)
        kind, n = parseint(h[1]), parseint(h[2])
        temps = parsereal.(Float64, take!(d, n))
        rates = parsereal.(Float64, take!(d, n))
        push!(out, CollisionTable(kind, temps, rates))
    end
    out
end

# the first nine values of a transition record, and the optional tenth (number of collision tables)
function transitionrecord(vals)
    length(vals) >= 9 || return nothing
    ints = tryparse.(Int, vals[1:7])
    any(isnothing, ints) && return nothing
    osc = tryparsereal(Float64, vals[8])
    cpar = tryparsereal(Float64, vals[9])
    (osc === nothing || cpar === nothing) && return nothing
    ncol = length(vals) >= 10 ? something(tryparse(Int, vals[10]), 0) : 0
    (ii, jj, mode, ifancy, icolis, ifrq0, ifrq1) = ints
    (; ii, jj, mode, ifancy, icolis, ifrq0, ifrq1, osc, cpar, ncol)
end

function innershell!(d::Deck, jup::Integer)
    et = parsereal(Float64, take!(d, 1)[1])
    v = take!(d, 3)
    nmax, iz, nsh = parseint(v[1]), parseint(v[2]), parseint(v[3])
    ss = parsereal(Float64, take!(d, 1)[1])
    nax = parseint(take!(d, 1)[1])
    dx = parsereal(Float64, take!(d, 1)[1])
    b = [parsereal(Float64, take!(d, 1)[1]) for _ in 1:nax]
    a = zeros(11, nax)
    for j in 1:nax, i in 1:11
        a[i, j] = parsereal(Float64, take!(d, 1)[1])
    end
    InnerShellCrossSection(et, nmax, iz, nsh, ss, dx, b, a)
end

"""
    read(path_or_io, AtomicData; nlevels = nothing, ispodf = 0)

Read an ion data file. With `nlevels` only the first `nlevels` levels and the transitions among them are kept
(the file may describe more levels than a run uses); records of other transitions are skipped, together with
their continuation records. `ispodf >= 1` drops repeated ODF line records (|`mode`| 3 or 4) of the same level pair,
as TLUSTY does when ODFs are used.
"""
function Base.read(io::IO, ::Type{AtomicData}; nlevels::Union{Nothing,Integer} = nothing, ispodf::Integer = 0)
    d = Deck(io; comments = false)
    d.pos = 2                                   # the first record is a label

    # ---- levels
    levels = LevelData{Float64}[]
    while !eof(d) && (nlevels === nothing ? !startswith(d.records[d.pos], "*") : length(levels) < nlevels)
        v = take!(d, 7)
        push!(levels, LevelData(parsereal(Float64, v[1]), parsereal(Float64, v[2]), parseint(v[3]), String(v[4]),
                                parseint(v[5]), parsereal(Float64, v[6]), parseint(v[7])))
    end
    nlev = length(levels)
    while !eof(d)                               # skip surplus levels and the section label
        r = d.records[d.pos]; d.pos += 1
        startswith(r, "*") && break
    end

    # ---- continuum transitions
    continuum = ContinuumData{Float64}[]
    sawlabel = false
    while !eof(d)
        rec = d.records[d.pos]
        if startswith(rec, "*")
            d.pos += 1; sawlabel = true
            break
        end
        vals = listvalues(rec)
        if isempty(vals)
            d.pos += 1
            continue
        end
        t = transitionrecord(vals)
        t === nothing && throw(ArgumentError("cannot read continuum transition record: $rec"))
        d.pos += 1
        mode = t.mode
        frequency = nothing
        if abs(mode) > 100
            mode = mode > 0 ? mode - 100 : mode + 100
            frequency = tofrequency(parsereal(Float64, take!(d, 1)[1]))
        end
        threshold = nothing
        if abs(mode) == 5 || abs(mode) == 15
            threshold = tofrequency(parsereal(Float64, take!(d, 1)[1]))
        end
        cross = nothing
        if t.ifancy == 15
            cross = innershell!(d, t.jj)
            push!(continuum, ContinuumData(t.ii, t.jj, mode, t.ifancy, t.icolis, t.ifrq0, t.ifrq1, t.osc, t.cpar,
                                           frequency, threshold, cross, CollisionTable{Float64}[]))
            continue
        end
        if 2 <= t.ifancy <= 4
            v = parsereal.(Float64, take!(d, 4))
            cross = FitCrossSection(v...)
        elseif t.ifancy == 6
            cross = SixParameterCrossSection(Tuple(parsereal.(Float64, take!(d, 6))))
        elseif t.ifancy > 100
            nfit = t.ifancy - 100
            x = parsereal.(Float64, take!(d, nfit))
            c = parsereal.(Float64, take!(d, nfit))
            cross = TabulatedCrossSection(x, c)
        end
        cols = collisions!(d, t.ncol)
        push!(continuum, ContinuumData(t.ii, t.jj, mode, t.ifancy, t.icolis, t.ifrq0, t.ifrq1, t.osc, t.cpar,
                                       frequency, threshold, cross, cols))
        nlevels !== nothing && t.ii >= nlev && break
    end
    if !sawlabel
        while !eof(d)                           # skip records up to the label of the line section
            r = d.records[d.pos]; d.pos += 1
            startswith(r, "*") && break
        end
    end

    # ---- line transitions
    lines = LineData{Float64}[]
    iip = jjp = 0
    while !eof(d)
        rec = d.records[d.pos]
        t = transitionrecord(listvalues(rec))
        t === nothing && break
        d.pos += 1
        ii, jj, mode = t.ii, t.jj, t.mode
        if ispodf >= 1
            repeated = ii == iip && jj == jjp
            if repeated && abs(mode) in (3, 4)
                collisions!(d, t.ncol)
                continue
            end
            iip, jjp = ii, jj
        end
        frequency = nothing
        if abs(mode) > 100
            mode = mode > 0 ? mode - 100 : mode + 100
            frequency = tofrequency(parsereal(Float64, take!(d, 1)[1]))
        end
        if nlevels !== nothing && jj > nlev       # transition to a level that is not used
            if abs(mode) == 2
                take!(d, 7)
            else
                abs(mode) == 1 && take!(d, 1)
                abs(t.ifancy) == 1 && take!(d, 1)
            end
            collisions!(d, t.ncol)
            continue
        end
        profile = nothing
        superline = nothing
        if abs(mode) == 2
            v = take!(d, 7)
            superline = Superline((parseint(v[1]), parseint(v[2]), parseint(v[3])),
                                  (parsereal(Float64, v[4]), parsereal(Float64, v[5]), parsereal(Float64, v[6])),
                                  parseint(v[7]))
        elseif mode != 0 && abs(mode) != 3 && abs(mode) != 4
            v = take!(d, 5)
            lcomp, intmod, nf = parselogical(v[1]), parseint(v[2]), parseint(v[3])
            xmax, tstd = parsereal(Float64, v[4]), parsereal(Float64, v[5])
            damping = nothing
            if abs(t.ifancy) == 1
                w = parsereal.(Float64, take!(d, 5))
                damping = Damping(w...)
            end
            grid = nothing
            if intmod == 4
                n = xmax < 0 ? nf : 2nf - 1     # XMAX >= 0 (0 means the default 4.55) is doubled to a full profile of 2nf-1 points
                w = parsereal.(Float64, take!(d, 2n))
                grid = (w[1:n], w[n+1:2n])
            end
            profile = LineProfile(lcomp, intmod, nf, xmax, tstd, damping, grid)
        end
        cols = collisions!(d, t.ncol)
        push!(lines, LineData(ii, jj, mode, t.ifancy, t.icolis, t.ifrq0, t.ifrq1, t.osc, t.cpar,
                              frequency, profile, superline, cols))
    end

    # ---- energy bands of iron-peak superlevels
    bands = nothing
    if !eof(d) && startswith(d.records[d.pos], "*") && occursin("nergy bands", d.records[d.pos])
        d.pos += 1
        nev = parseint(take!(d, 1)[1])
        even = parsereal.(Float64, take!(d, nev))
        nod = parseint(take!(d, 1)[1])
        odd = parsereal.(Float64, take!(d, nod))
        bands = (even, odd)
    end

    AtomicData{Float64}(levels, continuum, lines, bands, d.records[d.pos:end])
end

Base.read(path::AbstractString, ::Type{AtomicData}; kw...) = open(io -> read(io, AtomicData; kw...), path)
