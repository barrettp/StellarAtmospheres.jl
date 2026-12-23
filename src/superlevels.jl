# Opacity sampling of the lines of the iron-peak ions (`ISPODF ≥ 1`): the subroutines `LEVCD`, `INKUL` and `IROSET` of TLUSTY.
#
# The levels of an ion are grouped by parity and energy into superlevels (`assign`). The lines of its list that are strong
# enough, given the populations of the model, are grouped into the transitions between superlevels and their Voigt
# profiles are summed at the points of the sampling grid (`blanket`). The cross-section of a transition is kept at a few
# depths and interpolated in the logarithm of the column mass, which is how `OPACFL` evaluates it.

const IRON_LIMITS = (                          # ionization limit of the ions of Fe, Ni and Cr by their charge + 1, in cm⁻¹ (E0FE, E0NI, E0CR)
    iron = (63480.0, 130563.0, 247220.0, 442000.0, 605000.0, 799000.0, 1008000.0, 1218380.0, 1884000.0, 2114000.0),
    nickel = (61590.0, 146560.0, 283700.0, 443000.0, 613500.0, 871000.0, 1070000.0, 1310000.0, 1560000.0, 1812000.0),
    chromium = (54576.0, 132966.0, 249700.0, 396500.0, 560200.0, 731020.0, 1291900.0, 1490000.0, 1688000.0, 1971000.0),
)
const IRON_FRACTION = 0.7                      # the second depth of the cross-sections is at this fraction of the depths
const IRON_REACH = 9.0                         # a line reaches this many Doppler widths of the sampling step from its centre
const IRON_MINIMUM_REACH = 2                   # and at least this many points
const IRON_STARK = (c = degrade(3.54), p = degrade(2 / 3), t = 1 / 6)  # Stark width: log₁₀ γ = c + p log₁₀ S + t log₁₀ T
const IRON_VELOCITY = 1e-8                     # converts the Doppler width of a line, from cm/s to the units of its cross-section
const IRON_CROSS_SECTION = 0.0149736           # strength of a line: 0.02654 / √π cm² Hz per unit gf and Doppler width (CSIG)
const IRON_FLOOR = 1e-40                       # added to a cross-section before its logarithm
const IRON_RESET = (7, 11, 15)                 # the iterations after which the cross-sections are made again if the model changes
const IRON_OVERLAP = 0.5                       # the grid point of a line is looked for again if it is farther than this fraction of a step
const IRON_UNITS = 1e8                         # Å per cm, in the conversion of energies in cm⁻¹ to temperatures
const IRON_COLLISION = degrade(8.63e-6)        # collision strength of every pair of levels, Eissner–Seaton: 8.63e-6 Γ / √Teff
const IRON_GAMMA = degrade(0.05)               # Γ of that formula, and the normalization of the strengths of the data file
const IRON_GAUNT = 0.25                        # the least Gaunt factor of the strengths from the lines

# the arithmetic of the arrays of TLUSTY, which are single precision (VDOP, AGAM, SIG0 and SIGFE)
single(::Tlusty208) = Float32
single(::Corrected) = Float64

# the ionization limit of an ion of the iron group, in cm⁻¹
function limit(atom::Integer, iz::Integer)
    table = atom == 28 ? IRON_LIMITS.nickel : atom == 24 ? IRON_LIMITS.chromium : IRON_LIMITS.iron
    1 <= iz <= length(table) || throw(ArgumentError("an ion of charge $(iz - 1) of Fe, Ni or Cr is too high for the iron superlevels"))
    table[iz]
end

# Traving's approximation to the Voigt function (VOIGTE, in the single precision of its constants)
const SMEAR_COEFFICIENTS = degrade.((-1.12470432, -0.15516677, 3.28867591, -2.34357915, 0.42139162, -4.48480194,
    9.39456063, -6.61487486, 1.98919585, -0.22041650, 0.554153432, 0.278711796, -0.188325687, 0.042991293, -0.003278278,
    0.979895023, -0.962846325, 0.532770573, -0.122727278))
const SMEAR_SQRT_PI = degrade(1.772453851)
const SMEAR_SQRT_TWO = degrade(1.414213562)
const SMEAR_LIMITS = (small = degrade(0.2), large = degrade(1.4), sum = degrade(3.2), far = 5.0, wing = degrade(2.4),
                      middle = degrade(1.3), squared = 100.0, shift = 1.5)

# the polynomial of the core of the function, by the distance v from its centre
function polynomial(v::Real, v2::Real)
    c = SMEAR_COEFFICIENTS
    quo, m = v < SMEAR_LIMITS.wing ? (1.0, v < SMEAR_LIMITS.middle ? 1 : 6) : (1 / (v2 - SMEAR_LIMITS.shift), 11)
    quo * (c[m] + v * (c[m+1] + v * (c[m+2] + v * (c[m+3] + v * c[m+4]))))
end

"""
    smear(v, a)

The Voigt function H(a, v) of the damping parameter `a` at `v` Doppler widths from the centre, by the approximation of
Traving that `VOIGTE` of TLUSTY uses for the lines of iron: accurate to a few parts in 10⁴ and a good deal cheaper than
[`convolve`](@ref).
"""
function smear(vs::Real, a::Real)
    v = abs(vs)
    v2 = v * v
    L = SMEAR_LIMITS
    a == 0 && return v2 < L.squared ? exp(-v2) : zero(v2)
    if a <= L.small
        v >= L.far && return a * (15 + 6v2 + 4v2 * v2) / (4v2 * v2 * v2 * SMEAR_SQRT_PI)
        ex = v2 < L.squared ? exp(-v2) : zero(v2)
        return polynomial(v, v2) * a + ex * (1 + a * a * (1 - 2v2))
    elseif a <= L.large && a + v <= L.sum
        c = SMEAR_COEFFICIENTS
        ex = v2 < L.squared ? exp(-v2) : zero(v2)
        h1 = polynomial(v, v2)
        pqs = 2 / SMEAR_SQRT_PI
        h1p = h1 + pqs * ex
        h2p = pqs * h1p - 2v2 * ex
        h3p = (pqs * (1 - ex * (1 - 2v2)) - 2v2 * h1p) / 3 + pqs * h2p
        h4p = (2v2 * v2 * ex - pqs * h1p) / 3 + pqs * h3p
        psi = c[16] + a * (c[17] + a * (c[18] + a * c[19]))
        return psi * (ex + a * (h1p + a * (h2p + a * (h3p + a * h4p))))
    else
        u = SMEAR_SQRT_TWO * (a * a + v2)
        u2 = 1 / (u * u)
        return SMEAR_SQRT_TWO / SMEAR_SQRT_PI * a / u * (1 + u2 * (3v2 - a * a) + u2 * u2 * (15v2 * v2 - 30v2 * a * a + 3a * a * a * a))
    end
end

"""
    Superlevels{R}

The superlevels of an iron-peak ion (`LEVCD`): the levels of each parity are grouped by their energy into the bands of the
atomic data file. `even` and `odd` have the superlevel of each level of the `.gam` file, 0 for a calculated level that the
list of observed levels leaves out; `weight` the sum of the statistical weights of each superlevel of each parity, `energy`
their mean energy in cm⁻¹, and `order` the numbers of all superlevels (the odd ones after the even ones) in the order of
increasing energy, which is that of the levels of the ion (`JEN`).
"""
struct Superlevels{R<:Real}
    even::Vector{Int}
    odd::Vector{Int}
    weight::Tuple{Vector{R},Vector{R}}
    energy::Tuple{Vector{R},Vector{R}}
    order::Vector{Int}
end

# the superlevel of the energy E in the bands with the upper limits `edges`, 0 above the last
function band(edges::AbstractVector, E::Real)
    for i in eachindex(edges)
        E <= edges[i] && (i == 1 || E > edges[i-1]) && return i
    end
    0
end

"""
    assign(data, observed) -> Superlevels

The superlevels of an iron-peak ion. With `observed` the levels that the list gives with a negative energy, those that
have not been observed, are left out.
"""
function assign(data::IronData{R}, observed::Bool) where {R}
    function bucket(levels::ParityLevels, edges)
        n = length(edges)
        which, sum, moment = zeros(Int, length(levels.E)), zeros(R, n), zeros(R, n)
        for (k, E) in enumerate(levels.E)
            observed && !levels.observed[k] && continue
            s = band(edges, E)
            s > 0 || throw(ArgumentError("a level of energy $E cm⁻¹ lies above the last energy band of its parity"))
            which[k] = s
            sum[s] += levels.g[k]
            moment[s] += levels.g[k] * E
        end
        any(iszero, sum) && throw(ArgumentError("a superlevel has no levels"))
        which, sum, moment ./ sum
    end
    even, weight₁, energy₁ = bucket(data.levels.even, data.bands[1])
    odd, weight₂, energy₂ = bucket(data.levels.odd, data.bands[2])
    Superlevels{R}(even, odd, (weight₁, weight₂), (energy₁, energy₂), arrange([energy₁; energy₂]))
end

# the parity (1 even, 2 odd) and the number within it of a superlevel by its number, the odd ones following the even ones
function branch(s::Superlevels, number::Integer)
    nev = length(s.weight[1])
    number <= nev ? (1, number) : (2, number - nev)
end

"""
    weigh(s::Superlevels, data, T) -> Matrix

The generalized occupation probabilities of the superlevels, for the temperatures `T` of the depths (`WOP` of `LEVCD` for
`IFWOP = 2`): the Boltzmann factors of the levels of a superlevel, over its statistical weight and the Boltzmann factor of
its mean energy at each depth. The rows follow the levels of the ion, in the order of the energy of the superlevels.
"""
function weigh(s::Superlevels{R}, data::IronData, T::AbstractVector) where {R}
    K = constants()
    bolcm = IRON_UNITS / K.HK / K.LIGHT
    nd = length(T)
    gwb = (zeros(length(s.weight[1]), nd), zeros(length(s.weight[2]), nd))
    gwe = (zeros(length(s.weight[1]), nd), zeros(length(s.weight[2]), nd))
    for (p, levels, which) in ((1, data.levels.even, s.even), (2, data.levels.odd, s.odd))
        for (k, E) in enumerate(levels.E)
            sl = which[k]
            sl == 0 && continue
            for id in 1:nd
                x = levels.g[k] * exp(-(E / bolcm) * (1 / T[id]))
                gwb[p][sl, id] += x
                gwe[p][sl, id] += x * E
            end
        end
    end
    wop = zeros(length(s.order), nd)
    for (i, number) in enumerate(s.order)
        p, sl = branch(s, number)
        for id in 1:nd
            esup = gwe[p][sl, id] / gwb[p][sl, id]
            wop[i, id] = exp(esup / bolcm * (1 / T[id])) / s.weight[p][sl] * gwb[p][sl, id]
        end
    end
    wop
end

"True for a line between superlevels of the iron-peak ions, with the cross-sections of opacity sampling."
isiron(t::Transition) = isline(t) && abs(t.mode) in (3, 4)

"""
    shape(iron, j, nd) -> Matrix

The cross-section (point, depth) of the `j`-th transition of `iron` at all `nd` depths of the model.
"""
function shape(f::IronSections, j::Integer, nd::Integer)
    σ = f.σ[j]
    φ = zeros(Float64, size(σ, 2), nd)
    for id in 1:nd
        a, b = f.weight[id], f.index[id]
        for p in axes(σ, 2)
            φ[p, id] = exp(a * σ[b, p] + (1 - a) * σ[b+1, p])
        end
    end
    φ
end

# the depths of the cross-sections and the interpolation to all depths (the start of IROSET)
function stratify(dm::AbstractVector, jids::Integer)
    jids == 0 || throw(ArgumentError("jids ≠ 0, the choice of the depths of the iron cross-sections, is not implemented"))
    nd = length(dm)
    depths = [1, trunc(Int, IRON_FRACTION * nd), nd]
    ln = log.(dm)
    index, weight = ones(Int, nd), ones(nd)
    for i in 1:length(depths)-1
        Δ = ln[depths[i+1]] - ln[depths[i]]
        for id in depths[i]+1:depths[i+1]
            index[id] = i
            weight[id] = (ln[depths[i+1]] - ln[id]) / Δ
        end
    end
    depths, index, weight
end

const IRON_WAVENUMBER = 1e7                    # cm⁻¹ of a wavelength of 1 nm

# the part of the collision strength between the superlevels of the levels ke (even) and ko (odd) from a line of
# oscillator strength gf that is u kT above the ground (INKUL), with the Van Regemorter formula and its Gaunt factor
function excite!(omes::AbstractMatrix, sl::Superlevels, ke::Integer, ko::Integer, nev::Integer, gf::Real, u::Real,
                 cvr::Real, gst::Real)
    k1, k2 = sl.even[ke], sl.odd[ko] + nev
    (k1 == 0 || sl.odd[ko] == 0) && return omes
    g = max(GAUNT_RATE * exp(u) * integrate(u), IRON_GAUNT)
    omes[k1, k2] += (cvr / u * gf * g - gst) * exp(-u)
    omes
end

# The lines add to the strength of the pair (even, odd) of superlevels only, the first index being the even one. TLUSTY
# takes the strength of the pair (lower, upper) in the order of energy, so that where an odd superlevel is below an even
# one it leaves them out.
reflect(::Tlusty208, omes::AbstractMatrix, i::Integer, j::Integer) = omes[i, j]
reflect(::Corrected, omes::AbstractMatrix, i::Integer, j::Integer) = omes[min(i, j), max(i, j)]

# the collision strengths of every pair of levels of the list, the same for all (LEVCD): 8.63e-6 Γ exp(-ΔE/kTeff) / √Teff,
# for the superlevels that they belong to
function connect(data::IronData, sl::Superlevels, teff::Real)
    K = constants()
    nev, nod = length(sl.weight[1]), length(sl.weight[2])
    omes = zeros(nev + nod, nev + nod)
    energy = Float64[]
    which = Int[]
    for (E, s) in zip(data.levels.even.E, sl.even)
        s > 0 && (push!(energy, E); push!(which, s))
    end
    for (E, s) in zip(data.levels.odd.E, sl.odd)
        s > 0 && (push!(energy, E); push!(which, s + nev))
    end
    tk0 = 1 / (IRON_UNITS / K.HK / K.LIGHT) / teff
    gst = IRON_COLLISION * IRON_GAMMA / sqrt(teff)
    for i in 1:length(energy)-1, j in i+1:length(energy)
        a, b = which[i], which[j]
        omes[a, b] += gst * exp(-abs(energy[i] - energy[j]) * tk0)
        omes[b, a] = omes[a, b]
    end
    omes
end

# the lines of the list that are strong enough at the temperatures and ionization of the model (the selection in INKUL)
function pick(data::IronData, ion::IonLevels, atoms::Atoms, model::Model, depths, iobs::Integer, limits::NTuple{2,Float64},
              ξ::Real, strengthmin::Real, teff::Real, sl::Superlevels, omes::AbstractMatrix)
    K = constants()
    b = behaviour()
    R = single(b)
    jidn = length(depths)
    bolcm = IRON_UNITS / K.HK / K.LIGHT
    atom = [i for i in atoms.ions if i.atom == ion.atom]
    members = first(atom).nfirst:last(atom).nnext
    xion = 0.0
    for id in depths
        xion = max(xion, sum(view(model.popul, ion.nfirst:ion.nlast, id)) / sum(view(model.popul, members, id)))
    end
    e0 = limit(ion.atom, ion.iz)
    tk35 = jidn > 3 ? 1 / bolcm / teff : 1 / bolcm / model.temp[depths[2]]
    tref = jidn > 3 ? teff : model.temp[depths[2]]
    cvr = REGEMORTER_RATE / tref / sqrt(tref)
    gst = IRON_COLLISION * IRON_GAMMA / sqrt(teff)
    nev = length(sl.weight[1])
    mass = ELEMENTS[ion.atom].weight * K.HMASS
    vt0 = [IRON_VELOCITY / sqrt(2 * K.BOLTZMANN / mass * model.temp[id] + ξ^2) for id in depths]
    gt0 = [IRON_STARK.t * log10(model.temp[id]) for id in depths]
    λmin, λmax = limits
    lines, levels = data.lines, data.levels
    wave, even, odd = Float64[], Int32[], Int32[]
    vdop, agam, sig0 = R[], R[], R[]
    for k in eachindex(lines.λ)
        λ = lines.λ[k]
        ke, ko = lines.even[k], lines.odd[k]
        gf = exp(K.LN10 * lines.loggf[k])
        # the lines outside the window of the grid do not make cross-sections, but give their share of the strengths
        if λ < λmin || λ > λmax
            excite!(omes, sl, ke, ko, nev, gf, tk35 * IRON_WAVENUMBER / λ, cvr, gst)
            continue
        end
        iobs == 0 && lines.flag[k] == 1 && continue
        eev, eod = levels.even.E[ke], levels.odd.E[ko]
        iobs == 2 && (eod > e0 || eev > e0) && continue
        e00 = eod < eev ? eod : eev
        strength = jidn > 3 ? xion * gf * exp(-e00 * 8 / e0) : xion * gf * exp(-e00 * tk35)
        strength < strengthmin && continue
        excite!(omes, sl, ke, ko, nev, gf, tk35 * IRON_WAVENUMBER / λ, cvr, gst)
        push!(wave, λ * 10)
        push!(even, ke)
        push!(odd, ko)
        γ = levels.even.A[ke] + levels.odd.A[ko]
        c4, c4p = levels.even.S[ke], levels.odd.S[ko]
        smx = max(abs(c4p - c4), min(abs(c4), abs(c4p)))
        gslog = IRON_STARK.c + IRON_STARK.p * log10(smx)
        for (i, id) in enumerate(depths)
            v = R(wave[end] * vt0[i])
            gs = exp(K.LN10 * (gslog + gt0[i]))
            push!(vdop, v)
            push!(agam, R((γ + gs * model.elec[id]) * (1 / (4 * π)) * v))
            push!(sig0, R(IRON_CROSS_SECTION * gf * v))
        end
    end
    n = length(wave)
    wave, even, odd, reshape(vdop, jidn, n), reshape(agam, jidn, n), reshape(sig0, jidn, n)
end

"""
    blanket(spec, atoms, model, freq; Δνsample = 0.75, strengthmin = 1e-10, ξ = 0, jids = 0) -> Union{Nothing,IronSections}

The cross-sections of the iron lines of `model` on the grid `freq` of opacity sampling, and the points of the grid that
each line reaches, which `blanket` sets in `freq` (`IROSET`). It returns `nothing` for a model without iron-peak ions that
are sampled. The lines are those of the `.lin` files with a strength of at least `strengthmin` (`STRLX`) at the abundance
and temperature of the model; each reaches `9/Δνsample` points (at least 2) on each side of its centre, with
`Δνsample` the keyword `ddnu`.
"""
function blanket(spec::Spec, atoms::Atoms, model::Model, freq::Frequencies{<:Real,Sampled}; Δνsample::Real = 0.75,
                strengthmin::Real = 1e-10, ξ::Real = 0.0, jids::Integer = 0, kw...)
    isempty(atoms.iron) && return nothing
    Δνsample > 0 || throw(ArgumentError("the iron lines need a sampling step Δνsample > 0"))
    size(model.popul, 1) >= length(atoms.levels) || throw(ArgumentError("the iron lines are selected with the populations of the model"))
    K = constants()
    b = behaviour()
    R = single(b)
    depths, index, weight = stratify(model.dm, jids)
    jidn = length(depths)
    jidc = 2                                            # the depth of the collision strengths
    ν = freq.ν
    n = length(ν)
    s = freq.treatment
    ijd = max(trunc(Int, IRON_REACH / Δνsample), IRON_MINIMUM_REACH)
    teff = emit(spec.object)
    λmin, λmax = K.LIGHT / s.νstart / 10, K.LIGHT / s.νcoarse / 10     # the wavelengths in nm of the lines that are selected
    xfrma = log(s.νstart)
    transitions = Int[]
    ranges = UnitRange{Int}[]
    cross = Matrix{R}[]
    oscillator, wop, count = Dict{Int,Float64}(), Dict{Int,Matrix{Float64}}(), Dict{Int,Int}()
    omega = Dict{Int,Float64}()
    vt = stir(ξ)
    for (kion, data) in sort!(collect(atoms.iron); by = first)
        ion = atoms.ions[kion]
        expected = ion.nlast - ion.nfirst + 1
        spec_ion = [i for i in spec.ions if i.ilast == 0][kion]
        iobs = abs(spec_ion.nonstd) in (1, 2) ? abs(spec_ion.nonstd) : 0
        sl = assign(data, iobs == 0)
        length(sl.order) == expected || throw(ArgumentError("the $(length(sl.order)) superlevels of $(ion.label) are not its $expected levels"))
        wop[kion] = weigh(sl, data, model.temp)
        omes = connect(data, sl, teff)
        wave, even, odd, vdop, agam, sig0 = pick(data, ion, atoms, model, depths, iobs, (λmin, λmax), vt, strengthmin, teff, sl, omes)
        count[kion] = length(wave)
        # the lines of each pair of superlevels, in the order of the list
        nev, nod = length(sl.weight[1]), length(sl.weight[2])
        pairs = [Int[] for _ in 1:nev, _ in 1:nod]
        for k in eachindex(wave)
            ke, ko = sl.even[even[k]], sl.odd[odd[k]]
            ke > 0 && ko > 0 && push!(pairs[ke, ko], k)
        end
        pair = Dict((l.lower, l.upper) => k for (k, l) in enumerate(atoms.transitions) if l.ion == kion && isline(l))
        for il in 1:expected-1, iu in il+1:expected
            k = get(pair, (ion.nfirst + il - 1, ion.nfirst + iu - 1), 0)
            k == 0 && continue
            t = atoms.transitions[k]
            iron = isiron(t)
            oscillator[k] = iron ? Float64(strengthmin) : 0.0
            lower, upper = sl.order[il], sl.order[iu]
            p0, s0 = branch(sl, lower)
            omega[k] = reflect(b, omes, lower, upper) / sl.weight[p0][s0] * t.c₀ / IRON_GAMMA
            nev_l = lower <= nev
            ke, ko = nev_l ? (lower, upper - nev) : (upper, lower - nev)
            (ke < 1 || ke > nev || ko < 1 || ko > nod) && continue
            members = pairs[ke, ko]
            isempty(members) && continue
            p, sp = branch(sl, lower)
            gsuper = sl.weight[p][sp]
            # the points of each line
            lo, hi = typemax(Int), 0
            reach = Vector{UnitRange{Int}}(undef, length(members))
            fcol = 0.0
            for (m, line) in enumerate(members)
                frl = K.LIGHT / wave[line]
                ijl = clamp(round(Int, (xfrma - log(frl)) / s.Δ, RoundNearestTiesAway) + freq.continuum, 1, n - 1)
                if abs((ν[ijl] - frl) / (ν[ijl] - ν[ijl+1])) > IRON_OVERLAP
                    while frl > ν[ijl] && ijl > 1
                        ijl -= 1
                    end
                    while frl < ν[ijl] && ijl < n
                        ijl += 1
                    end
                    ijl > 1 && frl - ν[ijl] > ν[ijl-1] - frl && (ijl -= 1)
                end
                reach[m] = max(ijl - ijd, 1):min(ijl + ijd, n)
                lo, hi = min(lo, first(reach[m])), max(hi, last(reach[m]))
                fcol += sig0[jidc, line] / vdop[jidc, line]
            end
            oscillator[k] = fcol > 0 ? fcol / gsuper / IRON_CROSS_SECTION : oscillator[k]
            iron || continue
            σ = zeros(R, jidn, hi - lo + 1)
            for (m, line) in enumerate(members)
                frl = K.LIGHT / wave[line]
                for ij in reach[m], i in 1:jidn
                    vv = (ν[ij] - frl) * vdop[i, line]
                    σ[i, ij-lo+1] += sig0[i, line] * R(smear(store(b, vv), agam[i, line]) / gsuper)
                end
            end
            push!(transitions, k)
            push!(ranges, lo:hi)
            push!(cross, R.(log.(Float64.(σ) .+ IRON_FLOOR)))
        end
    end
    perm = sortperm(transitions)
    # the points of the lines of iron in the grid
    for (k, t) in enumerate(atoms.transitions)
        isiron(t) && (freq.range[k] = freq.span[k] = 1:0)
    end
    for (j, k) in zip(perm, transitions[perm])
        freq.range[k] = freq.span[k] = ranges[j]
    end
    IronSections{R}(depths, index, weight, transitions[perm], ranges[perm], cross[perm], oscillator, wop, count, omega, teff)
end

"""
    refresh(profiles, spec, atoms, abund, model, freq; kw...) -> LineProfiles

The line profiles with the cross-sections of the iron lines made again for `model` (`blanket`): the other lines keep their
profiles, and the entries of each point of the grid follow the order of the transitions.
"""
function refresh(p::LineProfiles, spec::Spec, atoms::Atoms, abund::Abundances, model::Model, freq::Frequencies; kw...)
    iron = blanket(spec, atoms, model, freq; kw...)
    nd = size(p.σ, 2)
    kept = [(j, k) for (j, k) in enumerate(p.transitions) if !isiron(atoms.transitions[k])]
    lines = [k for (_, k) in kept]
    φ = [gather(p, freq, j, k) for (j, k) in kept]
    for (j, k) in enumerate(iron.transitions)
        push!(lines, k)
        push!(φ, shape(iron, j, nd))
    end
    order = sortperm(lines)
    overlap(freq, lines[order], φ[order], nd, iron)
end

# a grid with explicit lines has none of iron
blanket(::Spec, ::Atoms, ::Model, ::Frequencies{<:Real,<:Explicit}; kw...) = nothing
