# The explicit atomic model of a run: all energy levels and all transitions of all explicit ions, numbered
# globally, as TLUSTY's INITIA and RDATA build them from the ion table of the input file and the ion data files.
#
# `AtomicData` (atomic.jl) holds what a data file says; this file applies the rest of the specification
# (level numbering, frequency limits, line-profile options, default oscillator strengths, collision codes).

const LINE_TSTD = 0.75          # standard temperature of a line profile, in units of Teff
const LINE_XMAX = degrade(4.55) # default extent of a line profile in Doppler widths, single precision in TLUSTY
const RDATA_SIGMA0 = 2.815e-20   # threshold cross-section that RDATA assigns to hydrogenic continua without a given one (at 10¹⁶ Hz, in cm²)

"Highest principal quantum number of the hydrogenic levels that are considered (`NLMX` of TLUSTY)."
const MAXLEVEL = 80

# statistical weights of the ground states of the last ionization stage, indexed by the number of electrons
const GROUND_WEIGHT = (
    default = (2, 1, 2, 1, 6, 9, 4, 9, 6, 1, 2, 1, 6, 9, 4, 9, 6, 1),
    manganese = (2, 1, 2, 1, 6, 9, 4, 9, 6, 1, 2, 1, 6, 9, 4, 9, 6, 1, 10, 21, 28, 25, 6, 7, 6),
    iron = (2, 1, 2, 1, 6, 9, 4, 9, 6, 1, 2, 1, 6, 9, 4, 9, 6, 1, 10, 21, 28, 25, 6, 25, 30, 25),
    nickel = (2, 1, 2, 1, 6, 9, 4, 9, 6, 1, 2, 1, 6, 9, 4, 9, 6, 1, 10, 21, 28, 25, 6, 25, 28, 21, 10, 21),
)

function conclude(atom::Integer, charge::Integer, ilast::Integer)
    ilast == 1 && atom > charge || return float(ilast)
    table = atom < 25 ? GROUND_WEIGHT.default : atom == 25 ? GROUND_WEIGHT.manganese :
            atom == 26 ? GROUND_WEIGHT.iron : atom == 28 ? GROUND_WEIGHT.nickel : nothing
    n = atom - charge
    table === nothing || n > length(table) ? float(ilast) : float(table[n])
end

"""
    Level{T}

An explicit energy level. `ion` is the index of the explicit ion that owns the level (the highest level of an
ion belongs to the next ion of the element, if there is one), `atom` the atomic number, `energy` the
ionization energy `E` in erg (zero for the highest level of an element and for merged levels), `g` the statistical
weight, `n` the principal quantum number, `lte` marks a level that is always kept in LTE, `group` the model-ion
flag `IMODL` (6 for a level that follows the level `guide`, which the file gives as `IMODL > 100`), and `mode` the
treatment of its dissolution (a [`Dissolution`](@ref)).
"""
struct Level{T<:Real}
    label::String
    ion::Int
    atom::Int
    E::T
    g::T
    n::Int
    lte::Bool
    group::Int
    guide::Int
    mode::Dissolution
end

"""
    Transition{T}

One transition between explicit levels `lower` and `upper` (global level numbers). `mode` is TLUSTY's
`INDEXP`: 0 for a transition that is not treated explicitly, and otherwise the sign and type of the treatment
(line: 1 classical, 2 merged superline, 3 and 4 ODF; continuum: 1, 5, ...). `f` is the oscillator strength of a
line and `σ₀` the cross-section at threshold of a continuum in cm² (each 0 for the other kind; TLUSTY keeps both in
`OSC0`), `c₀` the collision parameter of a line,
`collision` the collision code, `ν` the line frequency or threshold frequency in Hz, and `νcut` the pseudo-continuum edge of
continua of mode 5 or 15. `points` is the range of frequency points of a line (counted among the points that
lines add; empty if none) or of a continuum that are linearized. `profile` is the [`Profile`](@ref) of a line,
`exact` its sign, `sampling` the sampling of an active classical line, and `data` the record of the data file.
"""
struct Transition{T<:Real}
    ion::Int
    lower::Int
    upper::Int
    mode::Int
    f::T
    σ₀::T
    c₀::T
    collision::Int
    ν::T
    νcut::T
    points::UnitRange{Int}
    profile::Union{Nothing,Profile}
    exact::Bool
    sampling::Union{Nothing,Sampling{Int,T}}
    data::Union{ContinuumData{Int,T},LineData{Int,T}}
end

"True for a bound-bound transition."
isline(t::Transition) = t.data isa LineData

"""
    Atoms{T}

The explicit model atoms: `ions` (level numbering of each explicit ion), `levels` and `transitions`, in the
order of TLUSTY (for each ion, its continuum transitions and then its lines). `ihydpr` is the hydrogen
line-profile mode after the data files have been read. `iron` has the levels, lines and superlevel bands of the iron-peak ions
that opacity sampling treats (`ISPODF ≥ 1`), by the number of the ion.
"""
struct Atoms{T<:Real}
    ions::Vector{IonLevels}
    levels::Vector{Level{T}}
    transitions::Vector{Transition{T}}
    ihydpr::Int
    irwin::Bool                                # IIRWIN
    irwintable::Union{Nothing,IrwinTable}      # the Irwin table, if its data file was found
    iron::Dict{Int,IronData{T}}
end

Atoms(ions, levels::Vector{Level{T}}, transitions, ihydpr, irwin, irwintable) where {T<:Real} =
    Atoms{T}(ions, levels, transitions, ihydpr, irwin, irwintable, Dict{Int,IronData{T}}())

Base.show(io::IO, a::Atoms) = print(io, "Atoms(", length(a.ions), " ions, ", length(a.levels), " levels, ",
    count(isline, a.transitions), " lines and ", count(!isline, a.transitions), " continua)")

function classify(icol::Integer, tables, continuum::Bool)
    isempty(tables) && return icol
    code = sum(2^(encode(t.target) - 1) for t in tables)
    if isodd(code) && (!continuum || icol < 10)
        1000code                       # keeps the information on electron collisions
    elseif icol < 0
        -1000code + icol - 1
    else
        1000code + icol + 1
    end
end

# Whether the scaling for the charge is applied to the cross-section at threshold, which has been computed (`fresh`)
# or is left from the previous continuum. `RDATA` of TLUSTY scales it in both cases.
rescale(::Corrected, fresh::Bool) = fresh
rescale(::Tlusty, fresh::Bool) = true

# the cross-section, before the scaling for the charge, of a continuum without a threshold to compute it from
carry(::Behaviour, previous::Real) = previous
carry(::Tlusty302, previous::Real) = one(previous)

# Oscillator strength of a transition to a merged level: the rest of the series up to MAXLEVEL.
function fuse(nlow::Integer, njm1::Integer)
    f = 0.0
    j20 = min(20, MAXLEVEL)
    for j in njm1:j20
        f += HYDROGENIC_OSCILLATOR[nlow, j]
    end
    if MAXLEVEL > 20
        xii = float(nlow)^2
        tail = sum((j / (j^2 - xii))^3 for j in 21:MAXLEVEL)
        xitr = (400.0 - xii) / 20.0
        f += HYDROGENIC_OSCILLATOR[nlow, 20] * tail * xitr^3
    end
    f
end

# RDATA takes a negative Stark parameter as a logarithm; 3.02 leaves it to DOPGAM
exponentiate(::Behaviour, s::Real) = s < 0 ? exp(constants().LN10 * s) : s
exponentiate(::Tlusty302, s::Real) = s

# The profile of an active classical line after the keywords have been applied (second half of RDATA).
function resample(p::Sampling{I,T}, profile::Profile, exact::Bool, local_lower::Integer,
                  table::Union{Nothing,Symbol}, hydrogen::Bool) where {I,T}
    varying, scheme, nν, xmax = p.varying, p.scheme, p.nν, p.xmax
    if profile isa Voigt && profile.damping !== nothing
        g = profile.damping
        ln10 = constants().LN10
        Γnat = 0 < g.Γnat < 10 ? exp(ln10 * g.Γnat) : g.Γnat
        s₁ = exponentiate(behaviour(), g.stark[1])
        profile = Voigt(Damping(Γnat, (s₁, g.stark[2], g.stark[3]), g.ΓvdW))
    end
    if table === :hybrid && profile isa Voigt && !exact
        nν = max(nν, 25)
        xmax < 4000 && (xmax = T(4000))
    end
    if table === :hybrid && profile isa Doppler && !hydrogen
        profile = Voigt(Damping(zero(T), zero(T), zero(T), zero(T), one(T)))
        varying = true
        scheme = 3
        n = local_lower
        nmin, xmin, xval = n == 1 ? (25, 4000, 4000) : n <= 3 ? (21, 1000, 2000) : n <= 5 ? (17, 300, 600) :
                           n <= 10 ? (13, 100, 200) : (9, 30, 60)
        nν = max(nν, nmin)
        xmax < xmin && (xmax = T(xval))
    end
    (Sampling(varying, scheme, nν, xmax, p.T_std, p.grid), profile)
end

function finish(p::Sampling{I,T}, teff) where {I,T}
    T_std = p.T_std == 0 ? T(LINE_TSTD * teff) : p.T_std
    xmax, nν = p.xmax, p.nν
    xmax == 0 && (xmax = T(LINE_XMAX))
    if xmax > 0
        xmax = -xmax
        nν = 2nν - 1
    end
    Sampling(p.varying, p.scheme, nν, xmax, T_std, p.grid)
end

"""
    assemble(spec; dir = root(), data = path -> read(path, AtomicData; ...)) -> Atoms

Build the explicit atomic model of `spec`: read the data file of every explicit ion (paths in the ion table are
relative to `dir`), number the levels and transitions, and apply the option-dependent rules of `RDATA`: the
level energy units and defaults, the frequency window (`frlmin`, `frlmax`) and the lowest line level (`ilvlin`)
that switch lines off, the hydrogen-line profile modes (`ihydpr`), the opacity-table treatment (`table`),
the default oscillator strengths, and the cutoffs `cutlym` and `cutbal` of the hydrogen continua.

`hydrogenprofile = :lemke` gives the lines of hydrogen from the levels 1 to 4 the tabulated profiles of Lemke, and
`:tremblay` gives those from the levels 1 and 2 up to the level 10 the profiles of Tremblay & Bergeron; with `nothing`
each line keeps the profile of its data file. `lymanprofile = :koester` gives Lyα and Lyβ the profiles of Koester's
tables in `dir/data/dkdata`, with their quasi-molecular satellites (`IHYDDK`). `satellites = :lyα`, `:lyβ` or `:lyγ`
adds those of Allard's tables `laquasi.dat`, … of `dir/data` to the Lyman lines up to that one (`IQUASI`), and
halves their Stark wings; `Tlusty302()` has none of Lyγ.

The standard temperature of line profiles that do not give one is `0.75 Teff`; for a disk, the `Teff` of its annulus.
"""
function assemble(spec::Spec; dir::AbstractString = root(), data = nothing, table::Union{Nothing,Symbol} = nothing,
                  sampling::Union{Nothing,Symbol} = nothing,
                  hydrogenprofile::Union{Nothing,Symbol} = nothing, lymanprofile::Union{Nothing,Symbol} = nothing,
                  satellites::Union{Nothing,Symbol} = nothing, νcutlyman::Real = 0.0, νcutbalmer::Real = 0.0,
               νlmin::Real = 1e13, νlmax::Real = 0.0, νlinemax::Real = 4.5, irwin::Bool = true,
               irwintable::Symbol = :improved, kw...)
    admit(:table, table); admit(:sampling, sampling)
    sampling = spec.ltgrey ? nothing : sampling                     # NSTPAR: no opacity sampling for the LTE-grey model
    frlmin = scale(νlmin, FREQUENCY_UNIT_LINE)
    frlmax = scale(νlmax, FREQUENCY_UNIT_CONTINUUM)
    frlmax == 0 && (frlmax = max(FREQUENCY_UNIT_TEFF * νlinemax * foresee(behaviour(), spec.object), FREQUENCY_LYMAN))
    teff = emit(spec.object)
    ions = tabulate(spec)
    explicit = [i for i in spec.ions if i.ilast == 0]
    nlev = isempty(ions) ? 0 : ions[end].nnext
    levs = Vector{Union{Nothing,Level{Float64}}}(nothing, nlev)
    energy = zeros(nlev)                              # ENION, filled as the data files are read
    nka = Dict{Int,Int}()                             # continuum level of each element
    nquant(i) = levs[i].n

    # the final stage of each element: a single level without a data file
    k = 0
    for ion in spec.ions
        if ion.ilast == 0
            k += 1
        elseif ion.ilast > 0 && k > 0
            n = ions[k].nnext
            levs[n] = Level(ion.label, k, ion.atom, 0.0, conclude(ion.atom, ion.charge, ion.ilast), 1, false, 0, 0, nothing)
            nka[ion.atom] = n
        end
    end

    ielh = findfirst(i -> i.atom == 1 && i.charge == 0, explicit)
    profiles = KEYWORD_NAMES.hydrogenprofile
    hydrogenprofile in profiles ||
        throw(ArgumentError("hydrogenprofile is :lemke, :tremblay or nothing, not :$hydrogenprofile"))
    ihydpr = findfirst(==(hydrogenprofile), profiles) - 1     # IHYDPR of TLUSTY
    admit(:lymanprofile, lymanprofile); admit(:satellites, satellites)
    ihydp0 = 0
    transitions = Transition{Float64}[]
    seen = Set{Tuple{Int,Int}}()                      # ITRA(II, JJ) != 0
    nlaste = 0                                        # line frequency points are counted from 1
    sig0 = 0.0
    inner = Int[]                                     # inner-shell continua whose upper level is resolved at the end
    iron = Dict{Int,IronData{Float64}}()              # the iron-peak ions of opacity sampling

    for (k, (ion, il)) in enumerate(zip(explicit, ions))
        path = joinpath(dir, ion.file)
        ad = data === nothing ? read(path, AtomicData; nlevels = ion.nlevels, ispodf = sampling) :
             data(path, ion.nlevels)
        length(ad.levels) == ion.nlevels ||
            throw(ArgumentError("$(ion.file) has fewer than the $(ion.nlevels) levels requested"))
        if any(c -> c.xsection isa Precomputed, ad.continuum)
            ion.extra isa ODFSpec && !isempty(strip(ion.extra.bfcs)) ||
                throw(ArgumentError("$(ion.file) has pre-calculated cross-sections (IBF 50 to 99) and needs a file of them"))
            ad = attach(ad, joinpath(dir, ion.extra.bfcs))
        end
        if sampling !== nothing && ion.extra isa ODFSpec && ion.ilvlin < ion.nlevels      # the ions of IROSET
            ad.bands === nothing && throw(ArgumentError("$(ion.file) has no energy bands of the iron superlevels"))
            iron[k] = read(joinpath(dir, ion.extra.file1), joinpath(dir, ion.extra.file2), IronData; bands = ad.bands)
        end
        ii0 = il.nfirst - 1
        illim = ion.ilvlin + ii0

        # ---- levels
        for (j, l) in enumerate(ad.levels)
            l.mode isa MergedLevel && j != ion.nlevels &&
                throw(ArgumentError("level $j of $(ion.file) is merged but is not the last level"))
            n, lte = quantize(l, j)
            mode = sampling === nothing && l.mode isa Superlevel ? nothing : l.mode
            e = measure(LevelData(l.E, l.g, l.n, l.label, mode, l.group), j, il.iz)
            group, guide = l.group, 0
            if group > 100
                guide = group - 100 + il.nfirst - 1
                group = 6
            end
            levs[ii0+j] = Level(l.label, k, ion.atom, e, weigh(l, j), n, lte || ion.lte, group, guide, mode)
            energy[ii0+j] = e
        end
        nki = il.nnext

        # ---- continuum transitions
        jcorr = 0
        jjcx = false
        for c in ad.continuum
            ii, jj = c.lower, c.upper
            if jj < 1000
                (ii == 1 || jjcx) && (jcorr = ion.nlevels + 1 - jj)
                ii += ii0
                jj += ii0 + jcorr
            else
                ii += ii0
                jjcx = true
            end
            threshold = 0.0
            if c.νcut !== nothing
                threshold = c.νcut
                if k == ielh
                    ii == 1 && νcutlyman != 0 && (threshold = normalize(νcutlyman))
                    ii == 2 && νcutbalmer != 0 && (threshold = normalize(νcutbalmer))
                end
            end
            ifancy15 = c.xsection isa InnerShell
            icol = c.collision
            σ₀ = c.σ₀
            fr0 = 0.0
            if !ifancy15
                if (ii, jj) in seen
                    icol = 99
                else
                    push!(seen, (ii, jj))
                end
                fr0 = c.ν === nothing ? (energy[ii] - energy[jj] + energy[nki]) / constants().PLANCK : c.ν
                if c.collision == 0 && (c.xsection isa Hydrogenic || c.xsection isa UserDefined) && c.σ₀ == 0
                    # TLUSTY keeps SIG0 in a local variable: where it is not recomputed (a merged level has no
                    # threshold, FR0 = 0) the value of the previous transition is used again (see `rescale`)
                    zz = float(ions[levs[ii].ion].iz)
                    xq = nquant(ii)
                    fresh = fr0 > 0 && xq > 0
                    sig0 = fresh ? RDATA_SIGMA0 * zz * zz / (fr0 * 1e-16)^3 / xq^5 : carry(behaviour(), sig0)
                    if rescale(behaviour(), fresh)
                        zz > 1.9 && (sig0 *= 2)
                        zz > 2.9 && (sig0 *= 1.5)
                    end
                    σ₀ = sig0
                end
                icol == 99 || (icol = classify(icol, c.tables, true))
            else
                push!(inner, length(transitions) + 1)
            end
            push!(transitions, Transition(k, ii, jj, c.mode, 0.0, σ₀, 0.0, icol, fr0, threshold, c.linear, nothing, false, nothing, c))
        end

        # ---- line transitions
        for ld in ad.lines
            ii, jj = ld.lower + ii0, ld.upper + ii0
            icol = ld.collision
            if (ii, jj) in seen
                icol = 99
            else
                push!(seen, (ii, jj))
            end
            mode = ld.mode
            fr0 = ld.ν === nothing ? (energy[ii] - energy[jj]) / constants().PLANCK : ld.ν
            osc = ld.f
            if ld.f == 0 && nquant(ii) <= 20 && nquant(jj) <= 20
                if mode != 3 && mode != 4
                    osc = HYDROGENIC_OSCILLATOR[nquant(ii), nquant(jj)] * levs[ii].g / (2.0 * nquant(ii)^2)
                end
                if levs[jj].mode isa MergedLevel
                    osc = fuse(nquant(ii), nquant(jj - 1))
                end
            end
            pts = ld.linear
            off = ii < illim || fr0 <= frlmin || fr0 >= frlmax
            prof = nothing
            exact = false
            sampled = nothing
            if mode == 0
                # not treated explicitly
            elseif abs(mode) == 2
                off && (mode = 0)
            elseif abs(mode) == 3 || abs(mode) == 4
                # without opacity sampling these lines have the points of the ODF files of the ion (`ODFSET`), if it has any
                bare = sampling === nothing && !(ion.extra isa ODFSpec && ion.extra.inodf1 > 0)
                (off || bare) && (mode = 0)
            else
                p = ld.sampling::Sampling{Int,Float64}
                prof, exact = ld.profile, ld.exact
                if k == ielh
                    if hydrogenprofile === :lemke
                        nquant(ii) <= 4 && nquant(jj) < 20 && ((prof, exact) = (Lemke(), false))
                    elseif hydrogenprofile === :tremblay
                        nquant(ii) <= 2 && nquant(jj) <= 10 && ((prof, exact) = (Tremblay(), false))
                    end
                    prof isa Lemke && !exact && (ihydp0 = 1)
                    prof isa Tremblay && !exact && (ihydp0 = 2)
                    # IHYDDK, which takes Lyα and Lyβ from either
                    if lymanprofile !== nothing && nquant(ii) == 1 && nquant(jj) <= 3
                        prof, exact = Quasimolecular(), false
                    end
                end
                p, prof = resample(p, prof, exact, ld.lower, table, k == ielh)
                k == ielh && (prof = attach(prof, dir, nquant(ii), nquant(jj)))
                k == ielh && nquant(ii) == 1 &&
                    (prof = perturb(behaviour(), prof, satellites, dir, nquant(jj)))
                if off
                    mode = 0
                else
                    p = finish(p, teff)
                    sampled = p
                    if p.scheme != 0
                        pts = (nlaste + 1):(nlaste + p.nν)
                        nlaste = last(pts)
                    end
                end
            end
            icol = classify(icol, ld.tables, false)
            push!(transitions, Transition(k, ii, jj, mode, osc, 0.0, ld.c₀, icol, fr0, 0.0, pts, prof, exact, sampled, ld))
        end
    end

    # inner-shell photoionization (IFANCY = 15): the upper level is the first level of the ion with the
    # required charge, found once all ions are known (RDATAX)
    for idx in inner
        t = transitions[idx]
        c = t.data::ContinuumData{Int,Float64}
        cs = c.xsection::InnerShell{Int,Float64}
        atom = levs[t.lower].atom
        iz1 = t.upper - 1000
        jj = 0
        for i in 1:nlev
            li = levs[i]
            li === nothing && continue
            if li.atom == atom && ions[li.ion].iz == iz1
                jj = i
                break
            end
        end
        if jj == 0 && haskey(nka, atom) && iz1 == ions[levs[nka[atom]-1].ion].iz + 1
            jj = nka[atom]
        end
        transitions[idx] = jj == 0 ?
            Transition(t.ion, t.lower, t.upper, 0, t.f, t.σ₀, t.c₀, t.collision, t.ν, t.νcut, t.points, nothing, false, nothing, c) :
            Transition(t.ion, t.lower, jj, t.mode, t.f, t.σ₀, t.c₀, t.collision, cs.et / constants().H_EV, t.νcut, t.points, nothing, false, nothing, c)
    end

    ihydpr = ihydp0 == 1 ? 21 : ihydpr == 2 ? 22 : ihydpr
    Atoms{Float64}(ions, [l === nothing ? error("level of an ion is missing") : l for l in levs], transitions, ihydpr,
                   irwin, irwin ? select(dir, irwintable) : nothing, iron)
end
