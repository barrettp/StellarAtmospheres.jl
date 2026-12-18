# The explicit atomic model of a run: all energy levels and all transitions of all explicit ions, numbered
# globally, as TLUSTY's INITIA and RDATA build them from the ion table of the deck and the ion data files.
#
# `AtomicData` (atomic.jl) holds what a data file says; this file applies the rest of the specification
# (level numbering, frequency limits, line-profile options, default oscillator strengths, collision codes).

include("hydrogenic.jl")

const LINE_TSTD = 0.75          # standard temperature of a line profile, in units of Teff
const LINE_XMAX = 4.55         # default extent of a line profile in Doppler widths
const RDATA_SIGMA0 = 2.815e-20   # threshold cross-section that RDATA assigns to hydrogenic continua without a given one (at 10¹⁶ Hz, in cm²)

"Highest hydrogenic level considered (`NLMX`)."
const NLMX = 80

# statistical weights of the ground states of the last ionization stage, indexed by the number of electrons
const GROUND_WEIGHT = (
    default = (2, 1, 2, 1, 6, 9, 4, 9, 6, 1, 2, 1, 6, 9, 4, 9, 6, 1),
    manganese = (2, 1, 2, 1, 6, 9, 4, 9, 6, 1, 2, 1, 6, 9, 4, 9, 6, 1, 10, 21, 28, 25, 6, 7, 6),
    iron = (2, 1, 2, 1, 6, 9, 4, 9, 6, 1, 2, 1, 6, 9, 4, 9, 6, 1, 10, 21, 28, 25, 6, 25, 30, 25),
    nickel = (2, 1, 2, 1, 6, 9, 4, 9, 6, 1, 2, 1, 6, 9, 4, 9, 6, 1, 10, 21, 28, 25, 6, 25, 28, 21, 10, 21),
)

function finalweight(atom::Integer, charge::Integer, ilast::Integer)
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
ionization energy in erg (zero for the highest level of an element and for merged levels), `g` the statistical
weight, `nquant` the principal quantum number, `lte` marks a level that is always kept in LTE, `imodl`
the model-ion flag, `guide` the level that this one follows (`imodl > 100` in the file), and `ifwop` and
`frodf` are the ODF flag and frequency.
"""
struct Level{T<:Real}
    label::String
    ion::Int
    atom::Int
    energy::T
    g::T
    nquant::Int
    lte::Bool
    imodl::Int
    guide::Int
    ifwop::Int
    frodf::T
end

"""
    Transition{T}

One transition between explicit levels `lower` and `upper` (global level numbers). `mode` is TLUSTY's
`INDEXP`: 0 for a transition that is not treated explicitly, and otherwise the sign and type of the treatment
(line: 1 classical, 2 merged superline, 3 and 4 ODF; continuum: 1, 5, ...). `osc` is the oscillator strength
(lines) or the cross-section at threshold (continua), `cpar` the collision parameter, `icol` the collision
code, `frequency` the line frequency or threshold frequency in Hz, and `threshold` the pseudo-continuum edge of
continua of mode 5 or 15. `ifreq0` and `ifreq1` give the frequency points of a line (counted among the points that
lines add; `0` if none) or the `IFRQ0`, `IFRQ1` of a continuum. `iprof` is the line-profile type, `profile`
the sampling of an active classical line, and `data` the record of the data file.
"""
struct Transition{T<:Real}
    ion::Int
    lower::Int
    upper::Int
    mode::Int
    osc::T
    cpar::T
    icol::Int
    frequency::T
    threshold::T
    ifreq0::Int
    ifreq1::Int
    iprof::Int
    profile::Union{Nothing,LineProfile{T}}
    data::Union{ContinuumData{T},LineData{T}}
end

"True for a bound-bound transition."
isline(t::Transition) = t.data isa LineData

"""
    Atoms{T}

The explicit model atoms: `ions` (level numbering of each explicit ion), `levels` and `transitions`, in the
order of TLUSTY (for each ion, its continuum transitions and then its lines). `ihydpr` is the hydrogen
line-profile mode after the data files have been read.
"""
struct Atoms{T<:Real}
    ions::Vector{IonLevels}
    levels::Vector{Level{T}}
    transitions::Vector{Transition{T}}
    ihydpr::Int
    irwin::Int                                 # IIRWIN
    irwintable::Union{Nothing,IrwinTable}      # the Irwin table, if its data file was found
end

Base.show(io::IO, a::Atoms) = print(io, "Atoms(", length(a.ions), " ions, ", length(a.levels), " levels, ",
    count(isline, a.transitions), " lines and ", count(!isline, a.transitions), " continua)")

function collisioncode(icol::Integer, tables, continuum::Bool)
    isempty(tables) && return icol
    code = sum(2^(t.kind - 1) for t in tables)
    if isodd(code) && (!continuum || icol < 10)
        1000code                       # keeps the information on electron collisions
    elseif icol < 0
        -1000code + icol - 1
    else
        1000code + icol + 1
    end
end

# Oscillator strength of a transition to a merged level: the rest of the series up to NLMX.
function mergedoscillator(nlow::Integer, njm1::Integer)
    f = 0.0
    j20 = min(20, NLMX)
    for j in njm1:j20
        f += HYDROGENIC_OSCILLATOR[nlow, j]
    end
    if NLMX > 20
        xii = float(nlow)^2
        tail = sum((j / (j^2 - xii))^3 for j in 21:NLMX)
        xitr = (400.0 - xii) / 20.0
        f += HYDROGENIC_OSCILLATOR[nlow, 20] * tail * xitr^3
    end
    f
end

# The profile of an active classical line after the keywords have been applied (second half of RDATA).
function resample(p::LineProfile{T}, iprof::Integer, local_lower::Integer, ioptab::Integer, hydrogen::Bool) where {T}
    lcomp, intmod, nf, xmax = p.lcomp, p.intmod, p.nf, p.xmax
    damping = p.damping
    if damping !== nothing
        g = damping
        ln10 = constants().LN10
        gamr = 0 < g.gamr < 10 ? exp(ln10 * g.gamr) : g.gamr
        s1 = g.stark1 < 0 ? exp(ln10 * g.stark1) : g.stark1
        damping = Damping(gamr, s1, g.stark2, g.stark3, g.vdwh)
    end
    if ioptab > 0 && iprof == 1
        nf = max(nf, 25)
        xmax < 4000 && (xmax = T(4000))
    end
    if ioptab > 0 && iprof == 0 && !hydrogen
        iprof = 1
        damping = Damping(zero(T), zero(T), zero(T), zero(T), one(T))
        lcomp = true
        intmod = 3
        n = local_lower
        nmin, xmin, xval = n == 1 ? (25, 4000, 4000) : n <= 3 ? (21, 1000, 2000) : n <= 5 ? (17, 300, 600) :
                           n <= 10 ? (13, 100, 200) : (9, 30, 60)
        nf = max(nf, nmin)
        xmax < xmin && (xmax = T(xval))
    end
    (LineProfile(lcomp, intmod, nf, xmax, p.tstd, damping, p.grid), iprof)
end

function finish(p::LineProfile{T}, teff) where {T}
    tstd = p.tstd == 0 ? T(LINE_TSTD * teff) : p.tstd
    xmax, nf = p.xmax, p.nf
    xmax == 0 && (xmax = T(LINE_XMAX))
    if xmax > 0
        xmax = -xmax
        nf = 2nf - 1
    end
    LineProfile(p.lcomp, p.intmod, nf, xmax, tstd, p.damping, p.grid)
end

"""
    atoms(spec; dir = pwd(), data = path -> read(path, AtomicData; ...)) -> Atoms

Build the explicit atomic model of `spec`: read the data file of every explicit ion (paths in the ion table are
relative to `dir`), number the levels and transitions, and apply the option-dependent rules of `RDATA`: the
level energy units and defaults, the frequency window (`frlmin`, `frlmax`) and the lowest line level (`ilvlin`)
that switch lines off, the hydrogen-line profile modes (`ihydpr`), the opacity-table treatment (`ioptab`),
the default oscillator strengths, and the cutoffs `cutlym` and `cutbal` of the hydrogen continua.

The standard temperature of line profiles that do not give one is `0.75 Teff`; for a disk, which has no
single `Teff`, it stays 0.
"""
function atoms(spec::Spec; dir::AbstractString = pwd(), data = nothing, table::Integer = 0, sampling::Integer = 0,
               hydrogenprofile::Integer = 0, νcutlyman::Real = 0.0, νcutbalmer::Real = 0.0, νlmin::Real = 1e13,
               νlmax::Real = 0.0, νlinemax::Real = 4.5, irwin::Integer = 1, irwintable::Integer = 1, kw...)
    sampling = spec.ltgrey ? 0 : sampling                     # NSTPAR: no opacity sampling for the LTE-grey model
    frlmin = scalefrequency(νlmin, FREQUENCY_UNIT_LINE)
    frlmax = scalefrequency(νlmax, FREQUENCY_UNIT_CONTINUUM)
    frlmax == 0 && (frlmax = max(FREQUENCY_UNIT_TEFF * νlinemax * (spec.object isa Star ? spec.object.teff : 0.0), FREQUENCY_LYMAN))
    teff = spec.object isa Star ? spec.object.teff : 0.0
    ions = levels(spec)
    explicit = [i for i in spec.ions if i.ilast == 0]
    nlev = isempty(ions) ? 0 : ions[end].nnext
    levs = Vector{Union{Nothing,Level{Float64}}}(nothing, nlev)
    energy = zeros(nlev)                              # ENION, filled as the data files are read
    nka = Dict{Int,Int}()                             # continuum level of each element
    nquant(i) = levs[i].nquant

    # the final stage of each element: a single level without a data file
    k = 0
    for ion in spec.ions
        if ion.ilast == 0
            k += 1
        elseif ion.ilast > 0 && k > 0
            n = ions[k].nnext
            levs[n] = Level(ion.label, k, ion.atom, 0.0, finalweight(ion.atom, ion.charge, ion.ilast), 1, false, 0, 0, 0, 0.0)
            nka[ion.atom] = n
        end
    end

    ielh = findfirst(i -> i.atom == 1 && i.charge == 0, explicit)
    ihydpr = hydrogenprofile
    ihydp0 = 0
    transitions = Transition{Float64}[]
    seen = Set{Tuple{Int,Int}}()                      # ITRA(II, JJ) != 0
    nlaste = 0                                        # line frequency points are counted from 1
    sig0 = 0.0
    inner = Int[]                                     # inner-shell continua whose upper level is resolved at the end

    for (k, (ion, il)) in enumerate(zip(explicit, ions))
        path = joinpath(dir, ion.file)
        ad = data === nothing ? read(path, AtomicData; nlevels = ion.nlevels, ispodf = sampling) :
             data(path, ion.nlevels)
        length(ad.levels) == ion.nlevels ||
            throw(ArgumentError("$(ion.file) has fewer than the $(ion.nlevels) levels requested"))
        ii0 = il.nfirst - 1
        illim = ion.ilvlin + ii0

        # ---- levels
        for (j, l) in enumerate(ad.levels)
            l.ifwop < 0 && j != ion.nlevels &&
                throw(ArgumentError("level $j of $(ion.file) is merged but is not the last level"))
            n, lte = levelquantum(l, j)
            ifwop = sampling == 0 && l.ifwop >= 2 ? 0 : l.ifwop
            e = levelenergy(LevelData(l.energy, l.g, l.nquant, l.label, ifwop, l.frodf, l.imodl), j, il.iz)
            imodl, guide = l.imodl, 0
            if imodl > 100
                guide = imodl - 100 + il.nfirst - 1
                imodl = 6
            end
            levs[ii0+j] = Level(l.label, k, ion.atom, e, levelweight(l, j), n, lte || ion.lte, imodl, guide, ifwop, l.frodf)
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
            if c.threshold !== nothing
                threshold = c.threshold
                if k == ielh
                    ii == 1 && νcutlyman != 0 && (threshold = tofrequency(νcutlyman))
                    ii == 2 && νcutbalmer != 0 && (threshold = tofrequency(νcutbalmer))
                end
            end
            ifancy15 = c.ifancy == 15
            icol = c.icolis
            osc = c.osc
            fr0 = 0.0
            if !ifancy15
                if (ii, jj) in seen
                    icol = 99
                else
                    push!(seen, (ii, jj))
                end
                fr0 = c.frequency === nothing ? (energy[ii] - energy[jj] + energy[nki]) / constants().PLANCK : c.frequency
                if c.icolis == 0 && c.ifancy <= 1 && c.osc == 0
                    # TLUSTY keeps SIG0 in a local variable: where it is not recomputed (a merged level has no
                    # threshold, FR0 = 0) the value of the previous transition is used again, and the scaling by
                    # the charge is applied to it once more. The same is done here.
                    zz = float(ions[levs[ii].ion].iz)
                    xq = nquant(ii)
                    if fr0 > 0 && xq > 0
                        sig0 = RDATA_SIGMA0 * zz * zz / (fr0 * 1e-16)^3 / xq^5
                    end
                    zz > 1.9 && (sig0 *= 2)
                    zz > 2.9 && (sig0 *= 1.5)
                    osc = sig0
                end
                icol == 99 || (icol = collisioncode(icol, c.collisions, true))
            else
                push!(inner, length(transitions) + 1)
            end
            push!(transitions, Transition(k, ii, jj, c.mode, osc, c.cpar, icol, fr0, threshold, c.ifrq0, c.ifrq1, 0, nothing, c))
        end

        # ---- line transitions
        for ld in ad.lines
            ii, jj = ld.lower + ii0, ld.upper + ii0
            icol = ld.icolis
            if (ii, jj) in seen
                icol = 99
            else
                push!(seen, (ii, jj))
            end
            mode = ld.mode
            fr0 = ld.frequency === nothing ? (energy[ii] - energy[jj]) / constants().PLANCK : ld.frequency
            osc = ld.osc
            if ld.osc == 0 && nquant(ii) <= 20 && nquant(jj) <= 20
                if mode != 3 && mode != 4
                    osc = HYDROGENIC_OSCILLATOR[nquant(ii), nquant(jj)] * levs[ii].g / (2.0 * nquant(ii)^2)
                end
                if levs[jj].ifwop < 0
                    osc = mergedoscillator(nquant(ii), nquant(jj - 1))
                end
            end
            ifr0, ifr1 = ld.ifrq0, ld.ifrq1
            off = ii < illim || fr0 <= frlmin || fr0 >= frlmax
            iprof = 0
            profile = nothing
            if mode == 0
                # not treated explicitly
            elseif abs(mode) == 2
                off && (mode = 0)
            elseif abs(mode) == 3 || abs(mode) == 4
                off && (mode = 0)
            else
                p = ld.profile::LineProfile{Float64}
                iprof = ld.ifancy
                if k == ielh
                    if hydrogenprofile == 1
                        nquant(ii) <= 4 && nquant(jj) < 20 && (iprof = 3)
                    elseif hydrogenprofile == 2
                        nquant(ii) <= 2 && nquant(jj) <= 10 && (iprof = 4)
                    end
                    iprof == 3 && (ihydp0 = 1)
                    iprof == 4 && (ihydp0 = 2)
                end
                p, iprof = resample(p, iprof, ld.lower, table, k == ielh)
                if off
                    mode = 0
                else
                    p = finish(p, teff)
                    profile = p
                    if p.intmod != 0
                        ifr0 = nlaste + 1
                        ifr1 = nlaste + p.nf
                        nlaste = ifr1
                    end
                end
            end
            icol = collisioncode(icol, ld.collisions, false)
            push!(transitions, Transition(k, ii, jj, mode, osc, ld.cpar, icol, fr0, 0.0, ifr0, ifr1, iprof, profile, ld))
        end
    end

    # inner-shell photoionization (IFANCY = 15): the upper level is the first level of the ion with the
    # required charge, found once all ions are known (RDATAX)
    for idx in inner
        t = transitions[idx]
        c = t.data::ContinuumData{Float64}
        cs = c.cross::InnerShellCrossSection{Float64}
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
            Transition(t.ion, t.lower, t.upper, 0, t.osc, t.cpar, t.icol, t.frequency, t.threshold, t.ifreq0, t.ifreq1, 0, nothing, c) :
            Transition(t.ion, t.lower, jj, t.mode, t.osc, t.cpar, t.icol, cs.et / constants().H_EV, t.threshold, t.ifreq0, t.ifreq1, 0, nothing, c)
    end

    ihydpr = ihydp0 == 1 ? 21 : ihydpr == 2 ? 22 : ihydpr
    Atoms{Float64}(ions, [l === nothing ? error("level of an ion is missing") : l for l in levs], transitions, ihydpr,
                   irwin, irwin > 0 ? loadirwin(dir, irwintable) : nothing)
end
