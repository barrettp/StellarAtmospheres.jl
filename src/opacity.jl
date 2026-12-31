# Continuum opacity and emissivity of the explicit levels at one depth, after SIGK, SBFHE1, HEPHOT, GAUNT, SGMER,
# GFREE and OPACF0 of TLUSTY, and the Rosseland and Planck means (MEANOP).

# the free-free Gaunt factor (GFREE0): constants of the fit in θ = 5040 / T
const GFREE_THETA_MIN = 4.0e-2
const GFREE_XMAX = 0.2
const GFREE_G0 = (1.0823, 2.98e-2)
const GFREE_G1 = (1.070192, 3.9999187e-3, -7.8622889e-5)
const GFREE_G2 = (2.6061249e-1, 6.4628601e-2, -6.1953813e-4)
const GFREE_G3 = (5.7917786e-1, 3.7542343e-2, 1.3983474e-5)
const GFREE_G4 = (3.4169006e-1, 1.1852264e-2)
const GFREE_G5 = (6.70e-3, 1.12e-2)

const MEGABARN = 1e-18               # cm² per 10⁻¹⁸ cm², the unit of the tabulated cross-sections
const HEPHOT_EDGE = -0.001           # tolerance of the threshold in log10 frequency (HEPHOT)
const HELIUM_WEIGHT_TOLERANCE = 0.01 # added to the statistical weight before it is truncated to an integer
const GAUNT_REACH = 10.0
const PSEUDO_CONTINUUM_WIDTH = degrade(0.95)   # the Gaunt factor of the hydrogenic cross-section is interpolated between this fraction of the edge and the edge
const PSEUDO_CONTINUUM_DECAY = 1.25  # the cross-section of the pseudo-continuum of H I above n = 2 decays to zero over this factor in frequency
const FREQUENCY_UNIT = 1e-15         # frequencies are scaled to 10¹⁵ Hz in the Planck function
const FREE_FREE_EXPONENT = 0.5       # the free-free absorption goes as T^(-1/2)
const MAX_EXPONENT = 150.0           # largest argument of the exponential in the Planck mean
const PEACH_WAVELENGTH_LIMIT = 1e6  # a Peach cut-off below this is a wavelength in Å, above it a frequency in Hz

"""
    Gaunt(n)

The hydrogenic level with principal quantum number `n`, whose bound-free Gaunt factor [`correct`](@ref) gives.
"""
struct Gaunt
    n::Int
end

"""
    correct(gaunt::Gaunt, ν) -> g

Hydrogenic bound-free Gaunt factor of the level `gaunt.n` at frequency `ν` (function `GAUNT`); 1 for `n > 10`.
"""
function correct(gaunt::Gaunt, ν::Real)
    n = gaunt.n
    n > GAUNT_MAX_N && return 1.0
    x = ν / constants().LIGHT_UM
    xs = (1 / x^3, 1 / x^2, 1 / x, 1.0, x, x * x, x * x * x)
    # the Fortran code forms 1/x, its square and its cube from 1/x
    x3 = 1 / x
    x2 = x3 * x3
    xs = (x2 * x3, x2, x3, 1.0, x, x * x, x * x * x)
    s = 0.0
    for k in 1:7
        s += GAUNT_BF[n, k] * xs[k]
    end
    s
end

"""
    Hephot(s, l, n)

The He I state with multiplicity `s` (1 or 3), angular momentum `l` and principal quantum number `n`.
"""
struct Hephot
    s::Int
    l::Int
    n::Int
end

"""
    absorb(state::Hephot, ν) -> σ

Photoionization cross-section in cm² of the He I state at frequency `ν` (function `HEPHOT`): Seaton and Fernley's
cubic fits to the Opacity Project cross-sections, extended linearly in the logarithm beyond them; hydrogenic for
`l > 2`.
"""
function absorb(state::Hephot, ν::Real)
    s, l, n = state.s, state.l, state.n
    if l > 2
        return constants().SIH0 / ν / ν / ν / n^5 * (2l + 1) * s / (2.0 * n * n)
    end
    ss = (s + 1) ÷ 2
    i = HEPHOT_FIRST[l+1, ss] + n - HEPHOT_NMIN[l+1, ss]
    K = constants()
    x = log10(ν / K.RYD) - HEPHOT_X0[i]
    x >= HEPHOT_EDGE || return 0.0
    tenlg = K.LN10
    if x < HEPHOT_XMAX[i]
        p = HEPHOT_COEF[i, 4]
        for k in 1:3
            p = x * p + HEPHOT_COEF[i, 4-k]
        end
        MEGABARN * exp(tenlg * p)
    else
        MEGABARN * exp(tenlg * (HEPHOT_A[i] + HEPHOT_B[i] * x))
    end
end

"""
    absorb(xsection::Helium, g, n, ν) -> σ

Photoionization cross-section of a neutral-helium level with statistical weight `g` and principal quantum number `n`
at frequency `ν` (function `SBFHE1`): a single state of multiplicity `xsection.s` = 1 or 3, or, for `s = 0`, a level
that averages the states of the same `n` (and the same multiplicity or both).
"""
function absorb(xsection::Helium, g::Real, n::Integer, ν::Real)
    gi = floor(Int, g + HELIUM_WEIGHT_TOLERANCE)
    is = xsection.s
    if is == 1 || is == 3
        l = ((gi ÷ is) - 1) ÷ 2
        return absorb(Hephot(is, l, n), ν)
    end
    h(s, l) = absorb(Hephot(s, l, n), ν)
    if n == 2
        gi == 4 && return (h(1, 0) + 3.0 * h(1, 1)) / 9.0
        gi == 12 && return (h(3, 0) + 3.0 * h(3, 1)) / 9.0
        gi == 16 && return (h(1, 0) + 3.0 * (h(1, 1) + h(3, 0)) + 9.0 * h(3, 1)) / 16.0
    elseif n == 3
        gi == 9 && return (h(1, 0) + 3.0 * h(1, 1) + 5.0 * h(1, 2)) / 9.0
        gi == 27 && return (h(3, 0) + 3.0 * h(3, 1) + 5.0 * h(3, 2)) / 9.0
        gi == 36 && return (h(1, 0) + 3.0 * h(1, 1) + 5.0 * h(1, 2) + 3.0 * h(3, 0) + 9.0 * h(3, 1) + 15.0 * h(3, 2)) / 3.6
    elseif n == 4
        gi == 16 && return (h(1, 0) + 3.0 * h(1, 1) + 5.0 * h(1, 2) + 7.0 * h(1, 3)) / 16.0
        gi == 48 && return (h(3, 0) + 3.0 * h(3, 1) + 5.0 * h(3, 2) + 7.0 * h(3, 3)) / 16.0
        gi == 64 && return (h(1, 0) + 3.0 * h(1, 1) + 5.0 * h(1, 2) + 7.0 * h(1, 3) +
                            3.0 * h(3, 0) + 9.0 * h(3, 1) + 15.0 * h(3, 2) + 21.0 * h(3, 3)) / 64.0
    end
    throw(ArgumentError("inconsistent He I level: n = $n, statistical weight $gi"))
end

# whether a cross-section is cut off at the edge of its transition: the tables of iron levels (`SIGAVE`) have their own
# onset, below the energy of the level
below(::XSection) = true
below(::Precomputed) = false

"""
    absorb(atoms, itr, ν, mode = 0) -> σ

Photoionization cross-section in cm² of the bound-free transition number `itr` at frequency `ν` (function
`SIGK`). With `mode = 0` it is zero longward of the edge, otherwise it is extrapolated, as for the
pseudo-continuum levels (`|mode| = 5` or 15 in the transition). The cross-section is the one that the data file
selects, an [`XSection`](@ref) of the transition: the hydrogenic expressions, the fits of Peach, Henry, Butler,
Verner and DETAIL, the tables, Werner's Gaunt factors, the H⁻ cross-section and the He I cross-sections. The Opacity
Project fits of `OpacityProject`, which need the file `RBF.DAT`, and the inner-shell cross-sections are not supported yet.
The tables of iron levels (`Precomputed`) are read from their files.
"""
function absorb(atoms::Atoms, itr::Integer, ν::Real, mode::Integer = 0)
    tr = atoms.transitions[itr]
    isline(tr) && throw(ArgumentError("transition $itr is a line"))
    tr.mode == 0 && return 0.0
    xsection = tr.data.xsection
    mode == 0 && ν < tr.ν && below(xsection) && return 0.0
    xsection isa UserDefined && throw(ArgumentError("user-supplied cross-sections are not supported"))
    level = atoms.levels[tr.lower]
    ion = atoms.ions[level.ion]
    ion.iz == 0 && return absorb(AnionBoundFree(), ν)
    absorb(xsection, atoms, tr, level, ion, ν)
end

# the cross-section of a transition for each kind of XSection
function absorb(xsection::Peach, atoms::Atoms, tr::Transition, level::Level, ion::IonLevels, ν::Real)
    frel = tr.ν / ν
    if xsection.γ > 0
        fr00 = xsection.γ < PEACH_WAVELENGTH_LIMIT ? constants().LIGHT_SP / xsection.γ : xsection.γ
        ν < fr00 && return 0.0
        frel = fr00 / ν
    end
    frel > 0 ? absorb(xsection, frel) : 0.0
end

function absorb(xsection::Henry, atoms::Atoms, tr::Transition, level::Level, ion::IonLevels, ν::Real)
    frel = tr.ν / ν
    frel > 0 ? absorb(xsection, frel) : 0.0
end

absorb(xsection::Butler, atoms::Atoms, tr::Transition, level::Level, ion::IonLevels, ν::Real) =
    absorb(xsection, log(tr.ν / ν))

absorb(xsection::Detailed, atoms::Atoms, tr::Transition, level::Level, ion::IonLevels, ν::Real) =
    absorb(xsection, log(tr.ν / ν))

absorb(xsection::Tabular, atoms::Atoms, tr::Transition, level::Level, ion::IonLevels, ν::Real) =
    absorb(xsection, log10(ν / tr.ν))

function absorb(xsection::Verner, atoms::Atoms, tr::Transition, level::Level, ion::IonLevels, ν::Real)
    tr.lower == ion.nfirst || throw(ArgumentError("the Verner fits only cover ground states"))
    absorb(xsection, ion.atom, ion.iz, ν)
end

function absorb(xsection::Werner, atoms::Atoms, tr::Transition, level::Level, ion::IonLevels, ν::Real)
    ch = Float64(ion.iz * ion.iz)
    constants().SIH0 / (ν * ν * ν) * ch * ch / level.n^5 * correct(xsection, level.n, ν / ch)
end

absorb(xsection::Union{Helium,Koester}, atoms::Atoms, tr::Transition, level::Level, ion::IonLevels, ν::Real) =
    absorb(xsection, level.g, level.n, ν)

# the first point of a table below ν, but not before the second; the frequencies of the table decrease
function bracket(x::Precomputed, ν::Real)
    f = x.ν
    isempty(f) && throw(ArgumentError("the table of a pre-calculated cross-section has not been read"))
    k = length(f)
    lo, hi = 1, length(f)
    while lo <= hi
        mid = (lo + hi) >> 1
        f[mid] < ν ? (hi = mid - 1; k = mid) : (lo = mid + 1)
    end
    max(k, 2)
end

# the cross-section of a table at ν, linear in frequency between its points and beyond them (`PHTX` of Synspec)
function chord(x::Precomputed, ν::Real)
    k = bracket(x, ν)
    f, s = x.ν, x.σ
    store(behaviour(), MEGABARN * (s[k] + (ν - f[k]) / (f[k-1] - f[k]) * (s[k-1] - s[k])))
end

# The table of a level, interpolated linearly in the cross-section where one of the two points is zero and otherwise in
# the logarithms of both (`SIGAVE`); it extrapolates above the highest frequency from the two highest points.
function absorb(x::Precomputed, atoms::Atoms, tr::Transition, level::Level, ion::IonLevels, ν::Real)
    f, s = x.ν, x.σ
    k = bracket(x, ν)
    σ = if s[k-1] == 0 || s[k] == 0
        s[k] + (ν - f[k]) / (f[k-1] - f[k]) * (s[k-1] - s[k])
    else
        exp10((log10(ν) - log10(f[k])) / (log10(f[k-1]) - log10(f[k])) * (log10(s[k-1]) - log10(s[k])) + log10(s[k]))
    end
    store(behaviour(), MEGABARN * store(behaviour(), σ))
end

absorb(::OpacityProject, atoms::Atoms, tr::Transition, level::Level, ion::IonLevels, ν::Real) =
    throw(ArgumentError("the Opacity Project fits (ibf = 9) need the file RBF.DAT, which is not supported yet"))

absorb(xsection::XSection, atoms::Atoms, tr::Transition, level::Level, ion::IonLevels, ν::Real) =
    throw(ArgumentError("the cross-section $(typeof(xsection)) is not supported yet"))

# The lower edge of the pseudo-continuum of a hydrogen continuum, 0 where it does not decay. `SIGK` means the levels
# above the third of H I and the edge of the transition, `FR0PC(ITR)`. TLUSTY has not yet set `N0HN`, the number of the
# ground level, when it tabulates the cross-sections, so that the decay starts at the third level; and it reads `FR0PC`
# with the level number, which gives the edge of another transition.
edge(::Corrected, atoms::Atoms, tr::Transition, ion::IonLevels) = tr.lower > ion.nfirst + 2 ? tr.νcut : 0.0
edge(::Tlusty, atoms::Atoms, tr::Transition, ion::IonLevels) = tr.lower > 2 ? atoms.transitions[tr.lower].νcut : 0.0

# TLUSTY 3.02 gives a hydrogenic continuum no Gaunt factor from GAUNT_REACH times its edge on, though the fit of the
# factor holds to about 30 times; SYNSPEC 2.01 takes it at every frequency
reaches(::Behaviour, ::Type{<:Program}, ν::Real, edge::Real) = true
reaches(::Tlusty302, ::Type{Structure}, ν::Real, edge::Real) = ν < GAUNT_REACH * edge

# TLUSTY 3.02 takes the Gaunt factor of the edge twice just below it
repeated(::Behaviour, ::Type{<:Program}, g::Real) = one(g)
repeated(::Tlusty302, ::Type{Structure}, g::Real) = g

# a cross-section as the program takes it
evaluate(::Type{<:Program}, x::XSection, args...) = absorb(x, args...)
evaluate(program::Type{<:Program}, x::Hydrogenic, args...) = absorb(x, args...; program)

function absorb(xsection::Hydrogenic, atoms::Atoms, tr::Transition, level::Level, ion::IonLevels, ν::Real;
                decay::Real = level.atom == 1 ? edge(behaviour(), atoms, tr, ion) : 0.0,
                program::Type{<:Program} = Structure)
    K = constants()
    ch = Float64(ion.iz * ion.iz)
    iq = level.n
    σ = K.SIH0 / ν / ν / ν * ch * ch / iq^5
    if xsection.exact
        frd = tr.ν
        fr0l = PSEUDO_CONTINUUM_WIDTH * frd
        b = behaviour()::Union{Corrected,Tlusty302,Tlusty208}
        if ν >= frd
            reaches(b, program, ν, frd) && (σ *= correct(Gaunt(iq), ν / ch))
        elseif ν >= fr0l
            gau0 = correct(Gaunt(iq), frd / ch)
            σ *= ((ν - fr0l) / (frd - fr0l) * (gau0 - 1.0) + 1.0) * repeated(b, program, gau0)
        end
    end
    if level.atom == 1 && ν < tr.ν
        # the pseudo-continuum of the higher hydrogen levels decays to zero at its lower edge, `decay`
        frdec = min(decay * PSEUDO_CONTINUUM_DECAY, tr.ν)
        decay < ν < frdec && (σ *= (ν - decay) / (frdec - decay))
    end
    σ
end

"""
    fit(T) -> NTuple{7}

The depth-dependent coefficients of the hydrogenic free-free Gaunt factor (subroutine `GFREE0`).
"""
function fit(T::Real)
    xmini = 1 / GFREE_XMAX
    thet = 1 / max(constants().THETA / T, GFREE_THETA_MIN)
    g0 = GFREE_G0[1] + GFREE_G0[2] * thet
    g1 = (GFREE_G1[2] + GFREE_G1[3] * thet) * thet + GFREE_G1[1]
    g2 = (GFREE_G2[2] + GFREE_G2[3] * thet) * thet + GFREE_G2[1]
    g3 = (GFREE_G3[2] + GFREE_G3[3] * thet) * thet + GFREE_G3[1]
    g4 = GFREE_G4[1] + GFREE_G4[2] * thet
    g5 = GFREE_G5[1] + GFREE_G5[2] * thet
    g6 = g0 + g5 * xmini
    (g0, g1, g2, g3, g4, g5, g6)
end

"""
    correct(coefficients, x) -> g

Hydrogenic free-free Gaunt factor for `x = c Z² / ν` (c in μm/s) (function `GFREE1`), given the output of `fit(T)`.
"""
function correct(gf::NTuple{7}, x::Real)
    if x < 1
        ((gf[5] * x - gf[4]) * x + gf[3]) * x + gf[2]
    elseif x < 1 / GFREE_XMAX
        gf[1] + gf[6] * x
    else
        gf[7]
    end
end

"""
    dissolve(ν, ν0, z, ne, T; bergfc = 1.0, correlation = 0.09) -> Float64

Fraction of the photoionization cross-section of a hydrogenic level of an ion of charge `z` (edge frequency `ν0`) that
remains below the edge, `1 - w`, where `w` is the occupation probability of the level that the photon energy corresponds to
(subroutines `DWNFR0` and `DWNFR1`). Used for the pseudo-continuum, `|mode| = 5` or 15 in the transition.
`correlation` is the coefficient of the correlation parameter of the plasma, `correlation nₑ^(1/6) / √T`.
"""
function dissolve(ν::Real, ν0::Real, z::Integer, ne::Real, T::Real; bergfc::Real = 1.0, correlation::Real = HM_A)
    ν >= ν0 && return 1.0
    p1, p2, p4, p5 = HM_P[1], HM_P[2], HM_P[4], HM_P[5]
    tkn, ckn, cb0, f23 = HM_TKN, HM_CKN, HM_CB0, HM_F23
    acor = correlation * exp((1 / 6) * log(ne)) / sqrt(T)
    x = exp(p4 * log(1 + acor))
    dwc2 = p2 * x
    dwc1 = p1 * (x + p5 * (z - 1.0) * (acor * acor * acor))
    elec23 = exp(f23 * log(ne))
    xn = constants().SQRT_RYD * z / sqrt(ν0 - ν)
    xkn = xn <= tkn ? 1.0 : (xn1 = 1 / (xn + 1); ckn * xn * xn1 * xn1)
    beta = cb0 * bergfc * Float64(z)^3 * xkn / (xn * xn * xn * xn) * elec23
    beta3 = beta * beta * beta
    f = (dwc1 * beta3) / (1 + dwc2 * sqrt(beta3))
    1 - f / (1 + f)
end

"""
    merge(atoms, T, wnhint, g) -> (levels, table)

The table `SGMSUM[n, merged level]` of the sums of the photoionization cross-sections of the dissolved hydrogenic
levels that a merged level (`MergedLevel`) stands for, as `OPACF0` sets it up at each depth. The cross-section of
the merged level at frequency `ν` is `SGMSUM[ISU] / ν³` with `ISU = trunc(sqrt(Z² ν₁ / ν)) + 1`.
"""
function Base.merge(atoms::Atoms, T::Real, wnhint::AbstractVector, g::AbstractVector)
    K = constants()
    ph2, ehb = K.SIH0 * 2.0, K.EH_K_SP
    merged = [i for (i, l) in enumerate(atoms.levels) if l.mode isa MergedLevel]
    sgm = zeros(promote_type(typeof(float(T)), eltype(g)), MAXLEVEL, length(merged))
    for (m, ii) in enumerate(merged)
        ch = Float64(atoms.ions[atoms.levels[ii].ion].iz)^2
        ii0 = atoms.levels[ii-1].n + 1
        ex = ehb * ch * (1 / T)
        s = [exp(ex / (i * i)) * wnhint[i] / Float64(i)^3 for i in ii0:MAXLEVEL]
        sums = reverse(cumsum(reverse(s)))
        sgem = ph2 * ch * ch / g[ii]
        for i in 1:MAXLEVEL
            sgm[i, m] = (i < ii0 ? sums[1] : sums[i-ii0+1]) * sgem
        end
    end
    merged, sgm
end

# the populations that multiply the cross-section of each continuum of the table, in absorption and in emission
# (ABTRA and EMTRA of OPAINI)
function emitters(atoms::Atoms, table, T::Real, ne::Real, pop::AbstractVector, wop::AbstractVector,
                  g::AbstractVector, sbf::AbstractVector)
    tk1 = constants().HK / T / constants().PLANCK
    levels = atoms.levels
    R = promote_type(typeof(float(T)), typeof(float(ne)), eltype(pop), eltype(wop), eltype(g), eltype(sbf))
    abtra, emtra = zeros(R, length(table.transitions)), zeros(R, length(table.transitions))
    for (j, k) in enumerate(table.transitions)
        tr = atoms.transitions[k]
        ii, jj = tr.lower, tr.upper
        ion = atoms.ions[levels[ii].ion]
        corr = 1.0
        ion.nnext != jj && (corr = g[ion.nnext] / g[jj] * exp((levels[ion.nnext].E - levels[jj].E) * tk1))
        abtra[j] = pop[ii]
        emtra[j] = pop[jj] * ne * sbf[ii] * wop[ii] * corr
    end
    abtra, emtra
end

# the cross-section at the frequency `table.ν[ij]` of the continuum `j` of the table at one depth: that of the table,
# reduced to its dissolved fraction for a pseudo-continuum, or that of a merged level, from `dissolved = merge(...)`
function section(table, ij::Integer, j::Integer, dissolved, ne::Real, T::Real; bergfc::Real = 1.0)
    m = table.merged[j]
    if m == 0
        σ = table.σ[ij, j]
        σ > 0 && table.pseudo[j] &&
            (σ *= dissolve(table.ν[ij], table.edge[j], table.charge[j], ne, T; bergfc, table.correlation))
        return σ
    end
    ν = table.ν[ij]
    frinv = 1 / ν
    isu = trunc(Int, sqrt(constants().RYD_SP * Float64(table.charge[j])^2 * frinv)) + 1
    isu <= MAXLEVEL || throw(ArgumentError("frequency $ν is too low for a merged level"))
    last(dissolved)[isu, m] * (frinv * frinv * frinv)
end

# the Rayleigh scattering cross-section of H I (atom 1) or He I (atom 2) at the frequency ν, for the speed of light c
function scatter(atom::Integer, ν::Real, c::Real)
    if atom == 1
        x = (c / min(ν, RAYLEIGH_H_MAX))^2
        (RAYLEIGH_H[1] + (RAYLEIGH_H[2] + RAYLEIGH_H[3] / x) / x) / x / x
    else
        x = (c / min(ν, RAYLEIGH_HE_MAX))^2
        RAYLEIGH_HE[1] / x / x * (1.0 + (RAYLEIGH_HE[2] + RAYLEIGH_HE[3] / (x - RAYLEIGH_HE[4])) / x)^2
    end
end

# the same as OPADD keeps it
scatter(atom::Integer, ν::Real) = store(behaviour(), scatter(atom, ν, constants().LIGHT_SP))

# the coefficient of the correlation parameter of the pseudo-continua, which SYNSPEC 2.01 puts to zero (DWNFR0)
correlate(::Behaviour, ::Type{<:Program}) = HM_A
correlate(::Tlusty302, ::Type{<:Synthesis}) = 0.0

# the He I cross-section that a model takes, which SYNSPEC does not cut
mute(::Behaviour, ::Type{<:Program}, ν::Real, σ::Real) = σ
mute(::Tlusty302, ::Type{Structure}, ν::Real, σ::Real) = ν > RAYLEIGH_HE_CUT ? zero(σ) : σ

# The far wing of the Lyman line from the level `lower` to the level `upper` of hydrogen, outside the frequencies from
# `low` to `high` of the line itself. One of Koester's tables has no f, λ₀ or heating of its own
struct Wing
    lower::Int
    upper::Int
    ν₀::Float64                      # the frequency of the line
    f::Float64                       # the oscillator strength of the wing
    λ₀::Float64                      # the wavelength of the wing
    low::Float64
    high::Float64
    heating::Float64                 # the temperature that the microturbulence adds
    table::Union{StarkTable{Float64},LymanTable,Vector{SatelliteTable}}      # the profile of the line
end

"""
    CrossSections{T}

The bound-free cross-sections that do not depend on depth, at the frequencies `ν` (the array `BFCS` of TLUSTY):
`σ[ij, j]` in cm² is that of the continuum `atoms.transitions[transitions[j]]` at `ν[ij]`, zero below its
pseudo-continuum edge. The column of a merged level is zero, since its cross-section depends on the depth.
`rayleigh[ij, 1]`, `rayleigh[ij, 2]` and `rayleigh[ij, 3]` are the Rayleigh scattering cross-sections of H I, He I and
H₂.
For each continuum, `edge` is its edge frequency, `charge` that of its ion, `pseudo` whether it has a
pseudo-continuum and `merged` the number of its merged level, 0 if it is not one.
`correlation` is the coefficient that [`dissolve`](@ref) takes for the pseudo-continua. `wings` are the far wings of
Lyman lines that `OPADD` adds to the continuum, outside the frequencies of the lines.
[`tabulate`](@ref) computes them.
"""
struct CrossSections{T<:Real,B}
    ν::Vector{T}
    transitions::Vector{Int}
    σ::Matrix{T}
    rayleigh::Matrix{T}
    edge::Vector{T}
    charge::Vector{Int}
    pseudo::BitVector
    correlation::T
    merged::Vector{Int}
    thermal::BitVector               # continua that absorb and emit as levels in equilibrium would
    background::B                    # an opacity table at these frequencies, or nothing
    wings::Vector{Wing}
end

# the cross-sections with an opacity table as their background
shroud(x::CrossSections, background) =
    CrossSections(x.ν, x.transitions, x.σ, x.rayleigh, x.edge, x.charge, x.pseudo, x.correlation, x.merged,
                  x.thermal, background, x.wings)

# the cross-sections at some of the frequencies
Base.getindex(x::CrossSections, points::AbstractVector{<:Integer}) =
    CrossSections(x.ν[points], x.transitions, x.σ[points, :], x.rayleigh[points, :], x.edge, x.charge, x.pseudo,
                  x.correlation, x.merged, x.thermal, subset(x.background, points), x.wings)

# the cross-sections with the far wings of lines
flank(x::CrossSections, wings::Vector{Wing}) =
    CrossSections(x.ν, x.transitions, x.σ, x.rayleigh, x.edge, x.charge, x.pseudo, x.correlation, x.merged,
                  x.thermal, x.background, wings)

Base.show(io::IO, x::CrossSections) =
    print(io, "CrossSections(", length(x.transitions), " continua at ", length(x.ν), " frequencies)")

# the cross-sections of one continuum at the frequencies ν. The kind of cross-section is known here, so that evaluating
# it allocates nothing.
function evaluate!(σ::AbstractVector, xsection::X, atoms::Atoms, tr::Transition, ν::AbstractVector, mode::Integer,
                   b::B, program::Type{<:Program}) where {X<:XSection,B<:Behaviour}
    level = atoms.levels[tr.lower]
    ion = atoms.ions[level.ion]
    for (ij, fr) in enumerate(ν)
        fr < tr.νcut && continue
        s = mode == 0 && fr < tr.ν && below(xsection) ? 0.0 :
            ion.iz == 0 ? absorb(AnionBoundFree(), fr) : evaluate(program, xsection, atoms, tr, level, ion, fr)
        σ[ij] = store(b, s)
    end
    σ
end

"""
    tabulate(atoms, ν; program = Structure) -> CrossSections

The cross-sections of the continua of `atoms` at the frequencies `ν`, computed once for all depth points of a model.
They keep the physical constants and the behaviour that are in effect when they are computed.
"""
function tabulate(atoms::Atoms{R}, ν::AbstractVector; program::Type{<:Program} = Structure) where {R}
    T = promote_type(R, float(eltype(ν)))
    b = behaviour()::Union{Corrected,Tlusty302,Tlusty208}
    transitions = [k for (k, tr) in enumerate(atoms.transitions) if !isline(tr) && tr.mode != 0]
    n = length(transitions)
    σ = zeros(T, length(ν), n)
    edge, charge, pseudo, merged = zeros(T, n), zeros(Int, n), falses(n), zeros(Int, n)
    levels = [i for (i, l) in enumerate(atoms.levels) if l.mode isa MergedLevel]
    for (j, k) in enumerate(transitions)
        tr = atoms.transitions[k]
        level = atoms.levels[tr.lower]
        edge[j], charge[j], pseudo[j] = tr.ν, atoms.ions[level.ion].iz, abs(tr.mode) in (5, 15)
        if level.mode isa MergedLevel
            merged[j] = searchsortedfirst(levels, tr.lower)
            continue
        end
        xsection = tr.data.xsection
        xsection isa UserDefined && throw(ArgumentError("user-supplied cross-sections are not supported"))
        evaluate!(view(σ, :, j), xsection, atoms, tr, ν, pseudo[j] ? 1 : 0, b, program)
    end
    rayleigh = zeros(T, length(ν), 3)
    for (ij, fr) in enumerate(ν)
        helium = mute(b, program, fr, scatter(2, fr))
        rayleigh[ij, 1], rayleigh[ij, 2], rayleigh[ij, 3] = scatter(1, fr), helium, scatter(MolecularHydrogen(), fr)
    end
    CrossSections(collect(T, ν), transitions, σ, rayleigh, edge, charge, pseudo, T(correlate(b, program)), merged,
                  falses(n), nothing, Wing[])
end

"""
    Continuum{T}

Absorption `abso`, emission `emis` and scattering `scat` coefficients, per cm³, at the frequencies of one
depth point (the arrays `ABSO`, `EMIS` and `SCAT` of `OPACF0`); `abso` has the stimulated emission subtracted.
"""
struct Continuum{T<:Real}
    abso::Vector{T}
    emis::Vector{T}
    scat::Vector{T}
end

Continuum(n::Integer, ::Type{T} = Float64) where {T} = Continuum(zeros(T, n), zeros(T, n), zeros(T, n))

# The quantities of one depth that the sweep over the frequencies takes, computed once for all of them: temperature,
# electron density, level populations, the populations that absorb and emit in each continuum, the merged levels, and
# the lines that act there with their populations
struct Layer{R<:Real,V<:AbstractVector,A<:AbstractVector,D,L,P,W,N<:Real}
    T::R
    ne::R
    pop::V
    abtra::A
    emtra::A
    dissolved::D
    lines::L
    populations::P
    wings::W
    protons::N                       # their density, as the far wings of Lyα and Lyβ take it
end

function condense(atoms::Atoms, table::CrossSections, T::Real, ne::Real, pop::AbstractVector, wop::AbstractVector,
                  wnhint::AbstractVector, g::AbstractVector, sbf::AbstractVector; lines = nothing, protons = nothing)
    abtra, emtra = emitters(atoms, table, T, ne, pop, wop, g, sbf)
    T, ne = promote(float(T), float(ne))
    Layer(T, ne, pop, abtra, emtra, merge(atoms, T, wnhint, g), lines, emitters(atoms, lines, T, pop, wop, g),
          emitters(atoms, table.wings, T, pop, wop, g), protons === nothing ? proton(atoms, pop) : protons)
end

# the absorbing and emitting populations of the lines of the wings at one depth, as those of `emitters` for the lines
emitters(atoms::Atoms, wings::Vector{Wing}, T::Real, pop::AbstractVector, wop::AbstractVector, g::AbstractVector) =
    [(pop[w.lower] * wop[w.upper],
      g[w.lower] / g[w.upper] * pop[w.upper] * wop[w.lower] * exp(w.ν₀ * constants().HK / T)) for w in wings]

# the density of the protons, the level above the last one of H I
function proton(atoms::Atoms, pop::AbstractVector)
    ih = findfirst(i -> i.atom == 1 && i.iz == 1, atoms.ions)
    ih === nothing ? zero(eltype(pop)) : pop[atoms.ions[ih].nlast+1]
end

# The proton density that the far wings of Lyα and Lyβ take at the depth `id` of a model. OPADD of 3.02 passes them ANP
# of its module MODELQ, which holds that of the deepest depth from whichever routine ran last
protonate(::Behaviour, atoms::Atoms, model::Model, id::Integer) = proton(atoms, view(model.popul, :, id))
protonate(::Tlusty302, atoms::Atoms, model::Model, id::Integer) = proton(atoms, view(model.popul, :, length(model.dm)))

# add the opacity and emissivity of the far wings at one depth, of hydrogen atoms `nh` in their ground level, the
# protons `here` and molecules `nh2`
function flank!(abso::AbstractVector, emis::AbstractVector, table::CrossSections, layer::Layer,
                points::AbstractUnitRange{<:Integer}, nh::Real, here::Real, nh2::Real)
    gas = (; layer.T, layer.ne, nh, np = layer.protons, here, nh2)
    for (w, (abtra, emtra)) in zip(table.wings, layer.wings)
        skirt!(abso, emis, consult(behaviour(), w, gas), w, abtra, emtra, table.ν, points)
    end
end

# one wing of cross-section σ, outside its line
function skirt!(abso::AbstractVector, emis::AbstractVector, σ::F, w::Wing, abtra::Real, emtra::Real,
                ν::AbstractVector, points::AbstractUnitRange{<:Integer}) where {F}
    for (i, ij) in enumerate(points)
        w.low <= ν[ij] <= w.high && continue
        s = σ(ν[ij])
        abso[i] += abtra * s
        emis[i] += emtra * s
    end
end

"""
    absorb(atoms, table, T, ne, pop, wop, wnhint, g, sbf) -> Continuum
    absorb(atoms, ν, T, ne, pop, wop, wnhint, g, sbf) -> Continuum

Continuum opacity and emissivity at the frequencies of `table` = [`tabulate`](@ref)`(atoms, ν)`, or at frequencies
`ν`, which computes the table in each call, for temperature `T`, electron density `ne`, level
populations `pop` and the outputs `wop`, `wnhint`, `g` and `sbf` of [`weigh`](@ref) and [`balance`](@ref): the
bound-free (with the dissolved fraction of the pseudo-continua and the merged levels), free-free and Thomson parts
of `OPACF0`, plus the additional sources that `OPADD` switches on with `irsct` and `irsche` (Rayleigh scattering by
H I and He I, into the scattering coefficient only), `iophem` (He⁻ free-free) and `iophmi` (H⁻ bound-free and
free-free, `absorb(Anion(), …)`, below 20000 K only), `ioph2p` (H₂⁺, `absorb(MolecularIon(), …)`, below 9000 K, or 9100 K under
`Corrected()`). `ffedge = true` is `ifmoff`. `lines = view(profiles, id)` adds the opacity of the lines of
[`LineProfiles`](@ref) at the depth `id`, for a `table` of the same frequency grid.

With the `neutrals` of an equilibrium with molecules, `rayleighH2` (`irsch2`, scattering by H₂), `h2minus`, `ch`, `oh`
and the collision-induced `ciah2h2`, `ciah2he`, `ciah2h` and `ciahhe`, which need the tables `induced`, switch on the
sources of cool atmospheres. `neutrals` also gives the densities of the hydrogen and helium atoms where they have no
explicit levels. Not included: Compton scattering, dielectronic recombination, the Opacity Project and opacity-table options.
"""
absorb(atoms::Atoms, ν::AbstractVector, T::Real, ne::Real, pop::AbstractVector, wop::AbstractVector,
       wnhint::AbstractVector, g::AbstractVector, sbf::AbstractVector; kw...) =
    absorb(atoms, tabulate(atoms, ν), T, ne, pop, wop, wnhint, g, sbf; kw...)

function absorb(atoms::Atoms, table::CrossSections, T::Real, ne::Real, pop::AbstractVector, wop::AbstractVector,
                wnhint::AbstractVector, g::AbstractVector, sbf::AbstractVector; lines = nothing, kw...)
    layer = condense(atoms, table, T, ne, pop, wop, wnhint, g, sbf; lines)
    c = Continuum(length(table.ν), eltype(layer.emtra))
    sweep!(c, nothing, atoms, table, layer, eachindex(table.ν); kw...)
end

# `sweep!` adds up the contributions at each frequency and reports each one to a tally, which [`differentiate`](@ref)
# uses for the derivatives; without one, `nothing`, the reports do nothing.
tally!(::Nothing, ij, source, args...) = nothing
quench!(::Nothing, ij, args...) = nothing
stimulate!(::Nothing, ij, args...) = nothing

# The opacity and emissivity of the layer at the frequencies `points` of the table, into the first elements of `c`.
# The tally counts the frequencies from the first of `points`.
function sweep!(c::Continuum, tally, atoms::Atoms, table::CrossSections, layer::Layer,
                points::AbstractUnitRange{<:Integer}; ffedge::Bool = false, bergfc::Real = 1.0, irsct::Bool = true,
                irsche::Bool = false, iophmi::Bool = false, iophem::Bool = false, ioph2p::Bool = false,
                rayleighH2::Bool = false,
                h2minus::Bool = false, ch::Bool = false, oh::Bool = false, ciah2h2::Bool = false, ciah2he::Bool = false,
                ciah2h::Bool = false, ciahhe::Bool = false, neutrals::Neutrals = Neutrals(),
                induced::Union{Nothing,Collisions} = nothing)
    K = constants()
    hk, thomson = K.HK, K.THOMSON
    (; T, ne, pop, lines, populations) = layer
    hkt1 = hk * (1 / T)
    bn = K.BN
    gf = fit(T)
    # named, so that the calls that take it at every point of the loop below are not dispatched at run time
    b = behaviour()::Union{Corrected,Tlusty302,Tlusty208}
    (; abso, emis, scat) = c
    for i in eachindex(points)
        abso[i] = ne * thomson
        emis[i] = 0
        scat[i] = ne * thomson
    end
    # bound-free, one continuum after another, so that each column of the table is read in order
    for (j, k) in enumerate(table.transitions)
        ionize!(abso, emis, tally, atoms.transitions[k], table, layer, points, j; bergfc)
    end
    # free-free
    for ion in atoms.ions
        brake!(abso, emis, tally, ion, atoms.levels[ion.nlast].n, table, layer, points, gf; ffedge)
    end
    ih = findfirst(i -> i.atom == 1 && i.iz == 1, atoms.ions)
    ah = ih === nothing ? neutrals.hydrogen : pop[atoms.ions[ih].nfirst]      # H I ground state
    ihe = findfirst(i -> i.atom == 2, atoms.ions)
    ahe = ihe === nothing ? neutrals.helium : pop[atoms.ions[ihe].nfirst]     # He I ground state
    ahp = ih === nothing ? 0.0 : pop[atoms.ions[ih].nlast+1]    # protons: the level above the last one of H I
    flank!(abso, emis, table, layer, points, ah, ahp, neutrals.h2)
    for (i, ij) in enumerate(points)
        fr = table.ν[ij]
        xkf = exp(-hkt1 * fr)
        ab0 = 0.0                                  # additional opacity that is also emitted (AB0 of OPADD)
        iophmi && T < 20000 && (ab0 = absorb(Anion(), fr, T, ne, ah))
        ioph2p && (ab0 += absorb(MolecularIon(), fr, T, ah, ahp))
        if iophem && ahe != 0
            # He⁻ free-free, added to both absorption and emission (OPADD)
            fa, fb, fc = map(x -> x[1] + (x[2] + x[3] / fr) / fr, HEMINUS_FF)
            ab0 += (store(b, fa) * T + store(b, fb) + store(b, fc) / T) * ne * ahe
        end
        ab1 = 0.0                                  # additional absorption without the stimulated emission (AB1)
        if neutrals.molecular
            more, ab1 = cool(b, fr, T, ne, ah, ahe, neutrals, induced, h2minus, ch, oh, ciah2h2, ciah2he, ciah2h, ciahhe)
            ab0 += more
            ab1 /= 1 - xkf
        end
        a, e = emit(tally, atoms, lines, populations, ij, i, abso[i] + ab0 + ab1, emis[i] + ab0 + ab1, fr, xkf, b)
        if irsct && ah != 0
            scat[i] = ah * table.rayleigh[ij, 1] + scat[i]
        end
        if irsche && ahe != 0
            scat[i] += ahe * table.rayleigh[ij, 2]
        end
        if rayleighH2 && neutrals.molecular
            scat[i] += neutrals.h2 * table.rayleigh[ij, 3]
        end
        abso[i] = a - e * xkf
        emis[i] = e * (xkf * bn * (fr * FREQUENCY_UNIT)^3)
        stimulate!(tally, i, e, fr, xkf, bn * (fr * FREQUENCY_UNIT)^3)
    end
    c
end

# the free-free absorption of He⁻ for `ahe` helium atoms and `ne` electrons per cm³, to be corrected for the stimulated
# emission (OPADD)
struct HeliumAnion end
function absorb(::HeliumAnion, ν::Real, T::Real, ne::Real, ahe::Real)
    b = behaviour()
    fa, fb, fc = map(x -> x[1] + (x[2] + x[3] / ν) / ν, HEMINUS_FF)
    (store(b, fa) * T + store(b, fb) + store(b, fc) / T) * ne * ahe
end

# add the continuum `j` of the table, the transition `tr`, to the absorption a and the emission e
function ionize!(a::AbstractVector, e::AbstractVector, tally, tr::Transition, table::CrossSections, layer::Layer,
                 points::AbstractUnitRange{<:Integer}, j::Integer; bergfc::Real)
    (; T, ne, dissolved) = layer
    abtra = layer.abtra[j]
    emtra = table.thermal[j] ? abtra : layer.emtra[j]
    for (i, ij) in enumerate(points)
        σ = section(table, ij, j, dissolved, ne, T; bergfc)
        σ <= 0 && continue
        a[i] += σ * abtra
        e[i] += σ * emtra
        tally!(tally, i, tr, σ, σ * emtra)
    end
end

# add the free-free absorption and emission of an ion, whose highest level has the quantum number n
function brake!(a::AbstractVector, e::AbstractVector, tally, ion::IonLevels, n::Integer, table::CrossSections,
                layer::Layer, points::AbstractUnitRange{<:Integer}, gf::NTuple{7}; ffedge::Bool)
    K = constants()
    c14, sgff0 = K.LIGHT_UM, K.FF0
    (; T, ne, pop) = layer
    t1 = 1 / T
    hkt1 = K.HK * t1
    it = ion.modeff
    it == 3 && return detach!(a, e, ion, table, layer, points)
    it in (1, 2) || throw(ArgumentError("free-free mode $it is not supported yet"))
    ch2 = Float64(ion.iz * ion.iz)
    sff3 = pop[ion.nnext] * ch2 * (sgff0 / sqrt(T) * ne)
    ff = ffedge ? K.EH / K.PLANCK * ch2 / (n + 1)^2 : 0.0
    above = exp(ff * hkt1)
    for (i, ij) in enumerate(points)
        fr = table.ν[ij]
        frinv = 1 / fr
        fr3inv = frinv * frinv * frinv
        sf2 = fr < ff ? 1 / exp(-hkt1 * fr) : above
        if it == 2
            sf2 = sf2 - 1 + correct(gf, c14 * ch2 / fr)
        end
        off = sff3 * fr3inv * sf2
        a[i] += off
        e[i] += off
        # -∂ ln(off) / ∂T; the temperature dependence of the Gaunt factor is neglected
        tally!(tally, i, ion, off, ((fr < ff ? fr : ff) * hkt1 + FREE_FREE_EXPONENT) * t1)
    end
end

# the free-free absorption of an explicit H⁻ ion (free-free mode 3), by the neutral hydrogen of the level above it; its
# derivatives are left out of the linearization, as by TLUSTY
function detach!(a::AbstractVector, e::AbstractVector, ion::IonLevels, table::CrossSections, layer::Layer,
                 points::AbstractUnitRange{<:Integer})
    (; T, ne, pop) = layer
    hydrogen = pop[ion.nnext]
    for (i, ij) in enumerate(points)
        off = absorb(AnionFreeFree(), hydrogen, table.ν[ij], T) * ne
        a[i] += off
        e[i] += off
    end
end

# The extinction that the means of OPACF0 take. That of `sweep!` has no scattering but Thomson's, as TLUSTY 208 had it
extinguish!(::Behaviour, c::Continuum, ne::Real) = (c.abso .+= c.scat .- ne * constants().THOMSON; c)
extinguish!(::Tlusty208, c::Continuum, ne::Real) = c

"""
    average(ν, w, c::Continuum, T) -> (rosseland, planck)

Rosseland and Planck mean opacities per cm³ from the frequency weights `w` (subroutine `MEANOP`).
"""
function average(ν::AbstractVector, w::AbstractVector, c::Continuum, T::Real)
    K = constants()
    hkt = K.HK / T
    abr = sumdb = abp = sumb = 0.0
    for ij in eachindex(ν)
        fr = ν[ij]
        x = min(hkt * fr, MAX_EXPONENT)
        ex = exp(x)
        e1 = 1 / (ex - 1)
        plan = K.BN * (fr * FREQUENCY_UNIT)^3 * e1 * w[ij]
        dplan = plan * hkt * fr * ex * e1
        abr += dplan / c.abso[ij]
        abp += plan * (c.abso[ij] - c.scat[ij])
        sumdb += dplan
        sumb += plan
    end
    sumdb / abr, abp / sumb
end
