# The lines of the hydrogenic ions, H I and He II, in a spectrum, with their Stark profiles (HYLSET, HYDLIN, HYDINI,
# STARKA, STARKIR, HE2SET, HE2LIN and HE2INI of Synspec). Literals that Synspec writes in single precision are kept so.

const SERIES_LIGHT = 2.997925e18                      # speed of light (Å/s) of the choice of the lines
const LYMAN_FREQUENCY = degrade(3.28805e15)           # of the Lyman limit of hydrogen (Hz)
const UPPER_FREQUENCY = degrade(3.289017e15)          # the same, for the upper end of the range of lines
const BALMER_FREQUENCY = degrade(8.22013e14)          # of the Balmer limit, in vacuum
const BRACKETT_SERIES = (1.4e4, 2.27e4, 3.28e4, 4.466e4)   # the wavelengths (Å) beyond which the series 4 to 7 count
const PASCHEN_END = 6.0e4                             # beyond which the series 3 is left out
const FAR_INFRARED = 7.0e4                            # beyond which the series 8 to 13 count
const HYDROGEN_GAPS = ((2000.0, 3646.0), (5600.0, 5800.0), (7200.0, 8203.0))     # without hydrogen lines (Å)
const HELIUM_LIMIT = SERIES_LIGHT / 1.315812e16       # no He II line below this wavelength (Å)
# the ranges (Å) without He II lines, for log g below 6, below 7 and above
const HELIUM_GAPS = (((310., 911.), (261., 298.), (248., 251.), (1221., 1629.), (1651., 2049.), (1090., 1209.),
                      (1030., 1079.), (997., 1020.), (3208., 3644.), (2738., 3198.), (2516., 2728.), (2390., 2506.),
                      (2311., 2380.), (2258., 2301.)),
                     ((330., 911.), (1241., 1609.), (1671., 2029.), (1110., 1189.), (3228., 3644.), (2758., 3178.),
                      (2536., 2708.), (2410., 2486.), (2331., 2360.)),
                     ((390., 911.), (1341., 1509.), (1771., 2029.)))
const HELIUM_EDGES = (degrade(1.3158153e16), degrade(3.2895381e15), degrade(1.4624854e15), degrade(8.2261878e14),
    degrade(5.2647201e14), degrade(3.6560459e14), degrade(2.6860713e14), degrade(2.0565220e14),
    degrade(1.6249055e14), degrade(1.3161730e14), degrade(1.0877460e14), degrade(9.1400851e13))   # of He II (Hz)
# the longest wavelength (Å) of the first point of a range for which He II counts the series 2 to 11 as its nearest
const HELIUM_SERIES = (2040., 3640., 5690., 8190., 11160., 14570., 18440., 22770., 27560., 32790.)

const HYDROGEN_EXCITATION = 157803.0                  # ionization energy of H over k (K)
const HELIUM_EXCITATION = 631479.0                    # and of He II
const SAHA_PAIR = degrade(4.1412e-16)                 # Saha constant of a hydrogenic level over n²
const FIELD_SIXTH = degrade(1 / 6)                    # the normal field strength goes as (ne^(1/6))⁴
const HELIUM_FIELD = degrade(3.906e-11)
const WIDTH_MASS = (1.65e8, 4.12e7)                   # thermal velocity² over T, for H and He (cm² s⁻² K⁻¹)
const LINE_STRENGTH = degrade(0.02654)                # π e²/mₑc
const INVERSE_SERIES_LIGHT = degrade(1.0f0 / 2.997925f18)
const DENSITY_EXCESS = degrade(1.01)                  # of the logarithm of the highest density of a table
const HELIUM_HEATING = degrade(2.42e-8)               # the temperature that a microturbulent velocity² adds, He II
const HELIUM_WAVELENGTH = (degrade(227.838), degrade(227.7776))     # the He II limit: in vacuum, and in air
const SYNSPEC_HELIUM = degrade(227.9384)                # what SYNSPEC 2.01 takes for the first of them

# the He II limit of the series from the level i. Synspec 54 takes the one in air for the series from 3, as it writes
# air wavelengths beyond 2000 Å; SYNSPEC 2.01 takes 227.9384 Å for all of them in vacuum wavelengths
tune(::Behaviour, i::Integer) = HELIUM_WAVELENGTH[1]
tune(::Tlusty208, i::Integer) = HELIUM_WAVELENGTH[i <= 2 ? 1 : 2]
tune(::Tlusty302, i::Integer) = SYNSPEC_HELIUM

# the He II lines that have tables, in the order of `he2prf.dat`, and their oscillator strengths
const HELIUM_TABLES = ((2, 3), (3, 5), (3, 6), (3, 7), (3, 8), (3, 9), (3, 10), (3, 4), (4, 8), (4, 9), (4, 10),
                       (4, 11), (4, 12), (4, 13), (4, 14), (4, 15), (4, 5), (4, 6), (4, 7))
const HELIUM_STRENGTH = Dict(HELIUM_TABLES .=> degrade.((6.407e-1, 1.506e-1, 5.584e-2, 2.768e-2, 1.604e-2, 1.023e-2,
    6.980e-3, 8.421e-1, 3.230e-2, 1.870e-2, 1.196e-2, 8.187e-3, 5.886e-3, 4.393e-3, 3.375e-3, 2.656e-3, 1.038,
    1.793e-1, 6.549e-2)))
# the oscillator strengths of the undisplaced components of the lines n → n + k, k up to 10, for n up to 4 (STARK0)
const STARK_CENTRAL = degrade.([0.27746 0.24869 0.23175 0.22148
                                0.0     0.0     0.0     0.0005
                                0.00773 0.00701 0.00653 0.00563
                                0.0     0.0     0.0     0.0004
                                0.00134 0.00131 0.00118 0.00108
                                0.0     0.0     0.0     0.0
                                0.000404 0.000422 0.000392 0.000362
                                0.0     0.0     0.0     0.0
                                0.000162 0.000177 0.000169 0.000159
                                0.0     0.0     0.0     0.0])
# the approximate Stark profile of Synspec (STARKA), and its part for the higher series (STARKIR)
const SYNTHESIS_WING = (core = degrade(0.07966) / 2, lower = degrade(1.52), upper = degrade(8.325),
    a = degrade(-0.5758228), b = degrade(0.4796232), c = degrade(0.07209481) / 2, factor = 1.5, exponent = -2.5,
    gauss = degrade(0.5641895))
const OSCILLATOR_FREQUENCY = degrade(0.026564)

struct Schoening end

"""
    StarkLines{Z}(spec, atoms, model; vturb = 2)

The lines of the hydrogenic ion of nuclear charge `Z` in the `model` of a star: hydrogen (`Z = 1`) or He II (`Z = 2`).
The profiles are Synspec's approximate Stark profiles, but for the lines of the tables that
`hydrogenprofile = :lemke` or `:tremblay` (for hydrogen) and `heliumprofile = :schoening` (for He II) name, which are
read from `dir/data`. `absorb!(χ, η, λ, h)` adds the lines to the extinction and the emissivity of the continuum.
With `lymanprofile = :koester`, [`synthesize`](@ref) takes [`LymanLines`](@ref) for hydrogen, and with `satellites`,
[`SatelliteLines`](@ref).

The populations of the levels that the model has explicitly are its own, and those of the higher ones are in local
thermodynamic equilibrium with the next ion.
"""
struct StarkLines{Z,R<:Real}
    population::Matrix{R}                  # of the level of principal quantum number n, by depth
    occupation::Matrix{R}                  # the occupation probability of n, by depth
    T::Vector{R}
    ne::Vector{R}
    turbulence::R                          # the microturbulent velocity², cm² s⁻²
    logg::R
    tables::Dict{Tuple{Int,Int},StarkTable{R}}
    profiles::Dict{Tuple{Int,Int},Matrix{R}}  # the logarithms of the tabulated profiles, by wavelength and depth
end

Base.show(io::IO, ::StarkLines{Z}) where {Z} = print(io, "StarkLines{", Z, "}(", Z == 1 ? "H I" : "He II", ")")

ladder(::Type{StarkLines{1}}) = 50         # the principal quantum numbers that are counted
ladder(::Type{StarkLines{2}}) = 60
excitation(::Type{StarkLines{1}}) = HYDROGEN_EXCITATION
excitation(::Type{StarkLines{2}}) = HELIUM_EXCITATION

# how many of the explicit levels of the ion give the population of their quantum number: Synspec leaves out the last
# level of hydrogen, whatever it is
resolved(::Behaviour, ::Type{<:StarkLines}, levels) = count(l -> !(l.mode isa MergedLevel), levels)
resolved(::Tlusty, ::Type{StarkLines{1}}, levels) = length(levels) - 1
resolved(::Tlusty, ::Type{StarkLines{2}}, levels) = length(levels)

# the occupation probabilities of the principal quantum numbers (WNSTOR)
occupations(::Type{StarkLines{1}}, ne::Real, T::Real; kw...) = view(occupy(ne, T; kw...)[1], 1:ladder(StarkLines{1}))
function occupations(::Type{StarkLines{2}}, ne::Real, T::Real; kw...)
    a = occupy(ne, T)[2]
    [occupy(Float64(n), a, ne, 2.0; kw...) for n in 1:ladder(StarkLines{2})]
end

# Synspec has no hydrogen lines without explicit hydrogen
present(::Behaviour, ::Type{<:StarkLines}, ion) = true
present(::Tlusty, ::Type{StarkLines{1}}, ion) = ion !== nothing

function StarkLines{Z}(spec::Spec{<:Real,<:Star}, atoms::Atoms, model::Model, tables; vturb::Real, kw...) where {Z}
    H = StarkLines{Z}
    nd, nmax = length(model.dm), ladder(H)
    composed = compose(spec; kw..., nd)
    k = findfirst(i -> i.atom == Z && i.iz == Z, atoms.ions)
    ion = k === nothing ? nothing : atoms.ions[k]
    explicit = ion === nothing ? 0 : resolved(behaviour(), H, view(atoms.levels, ion.nfirst:ion.nlast))
    population, occupation = zeros(nmax, nd), zeros(nmax, nd)
    for id in 1:nd
        T, ne = model.temp[id], model.elec[id]
        occupation[:, id] .= occupations(H, ne, T; program = Synthesis, perturbers = perturb(Synthesis, atoms, model, id))
        present(behaviour(), H, ion) || continue
        next = ion === nothing ? inventory(spec, composed, model, id)[Z][Z+1] : model.popul[ion.nlast+1, id]
        lte = SAHA_PAIR * ne * next / T / sqrt(T)
        for n in 1:nmax
            population[n, id] = n <= explicit ? model.popul[ion.nfirst+n-1, id] :
                lte * exp(excitation(H) / (n * n) / T) * (n * n) * occupation[n, id]
        end
    end
    h = StarkLines{Z,Float64}(population, occupation, collect(model.temp), collect(model.elec), (vturb * 1.0e5)^2,
                              spec.object.logg, tables, Dict{Tuple{Int,Int},Matrix{Float64}}())
    discard!(behaviour(), tabulate!(h))
end

# the tables of hydrogen lines that are used: those from the levels 1 to 4 to levels up to 22
function StarkLines{1}(spec::Spec{<:Real,<:Star}, atoms::Atoms, model::Model; vturb::Real = 2.0,
                       hydrogenprofile::Union{Nothing,Symbol} = nothing, dir::AbstractString = root(), kw...)
    profiles = KEYWORD_NAMES.hydrogenprofile
    hydrogenprofile in profiles ||
        throw(ArgumentError("hydrogenprofile is :lemke, :tremblay or nothing, not :$hydrogenprofile"))
    tables = hydrogenprofile === nothing ? Dict{Tuple{Int,Int},StarkTable{Float64}}() :
        filter(t -> t.first[1] <= 4 && t.first[2] <= 22,
               select(StarkTable, joinpath(dir, "data", string(hydrogenprofile, ".dat"))))
    StarkLines{1}(spec, atoms, model, tables; vturb, kw...)
end

function StarkLines{2}(spec::Spec{<:Real,<:Star}, atoms::Atoms, model::Model; vturb::Real = 2.0,
                       heliumprofile::Union{Nothing,Symbol} = nothing, dir::AbstractString = root(), kw...)
    heliumprofile in (nothing, :schoening) ||
        throw(ArgumentError("heliumprofile is :schoening or nothing, not :$heliumprofile"))
    tables = heliumprofile === nothing ? Dict{Tuple{Int,Int},StarkTable{Float64}}() :
        read(joinpath(dir, "data", "he2prf.dat"), StarkTable, Schoening)
    StarkLines{2}(spec, atoms, model, tables; vturb, kw...)
end

# Synspec tabulates the He II line 3 → 5 but does not use its table
discard!(::Behaviour, h::StarkLines) = h
function discard!(::Tlusty, h::StarkLines{2})
    delete!(h.tables, (3, 5))
    delete!(h.profiles, (3, 5))
    h
end

# the tables of Schoening and Butler of the lines of He II (`he2prf.dat`), as `StarkTable`s by the principal quantum
# numbers: the wavelength offsets there are in Å
function Base.read(path::AbstractString, ::Type{StarkTable}, ::Type{Schoening})
    tables = Dict{Tuple{Int,Int},StarkTable{Float64}}()
    open(path) do io
        words = SubString{String}[]
        # the next n numbers, from as many records as it takes; the letters that head some of them are passed over
        function take(n)
            empty!(words)
            while length(words) < n
                append!(words, filter(w -> tryparse(Float64, w) !== nothing, split(readline(io))))
            end
            parse.(Float64, words)
        end
        while !eof(io)
            record = readline(io)
            contains(record, "HE") || continue
            line = (parse(Int, record[15:16]), parse(Int, record[26:27]))
            readline(io)
            w = take(1)
            nλ = Int(w[1])
            length(w) < nλ + 1 && append!(w, take(nλ + 1 - length(w)))
            offsets = w[2:nλ+1]
            T = take(2)
            T = T[2:Int(T[1])+1]
            ne = take(2)
            length(ne) < ne[1] + 1 && append!(ne, take(Int(ne[1]) + 1 - length(ne)))
            ne = ne[2:Int(ne[1])+1]
            readline(io)
            P = Array{Float64,3}(undef, nλ, length(T), length(ne))
            for e in eachindex(ne), t in eachindex(T)
                readline(io)
                k = 0
                while k < nλ                     # ten fields of eight columns, which may run together
                    values = readline(io)
                    for start in 1:8:min(length(values), 80)
                        field = strip(SubString(values, start, min(start + 7, length(values))))
                        isempty(field) && break
                        P[k+=1, t, e] = parse(Float64, field)
                    end
                end
            end
            Δλ = log10.(max.(offsets, TABLE_CORE))
            λ₀ = tune(behaviour(), line[1]) / (1 / line[1]^2 - 1 / line[2]^2)
            x = P[nλ, 1, 1] + 2.5 * log10(max(offsets[nλ], TABLE_CORE)) + degrade(31.831) - ne[1] - 2 * log10(λ₀)
            K = exp(STARK_ASYMPTOTE[3] * (x - degrade(0.176)) * STARK_LN10)
            tables[line] = StarkTable(Δλ, T, ne, P, K)
        end
    end
    tables
end

# the approximate Stark profile of Synspec in β (STARKA)
function approximate(::StarkLines, β::Real, βD::Real, a::Real, crossover::Real, factor::Real)
    w = SYNTHESIS_WING
    wing() = w.factor * factor * exp(w.exponent * log(β))
    if a > STARK_DOPPLER.exponent
        x = β / βD
        return x <= crossover ? w.gauss * exp(-x * x) / βD : wing()
    end
    β <= w.lower && return w.core * factor
    β < w.upper || return wing()
    l = log(β)
    w.c * factor * exp((w.a * l + w.b) * l)
end

# the exponential integral E₁ (EXPINT)
function expint(x::Real)
    x <= 1 && return -log(x) - degrade(0.57721566) + x * @evalpoly(x, degrade(0.99999193), degrade(-0.24991055),
        degrade(0.05519968), degrade(-0.00976004), degrade(0.00107857))
    p = @evalpoly(x, degrade(0.2677734343), degrade(8.6347608925), degrade(18.059016973), degrade(8.5733287401), 1.0)
    q = @evalpoly(x, degrade(3.9584969228), degrade(21.0996530827), degrade(25.6329561486), degrade(9.5733223454), 1.0)
    exp(-x) * (p / q) / x
end

# the damping of the impact of ions in the wing of a higher line; Synspec has an undefined variable for QIMPA there
impact(::Behaviour, q::Real) = q
impact(::Tlusty208, q::Real) = 0.0

# the profile of a line of the series 5 and beyond (STARKIR), Δν from its center and β in units of the normal field
function starkir(i::Integer, j::Integer, T::Real, ne::Real, β::Real, Δν::Real)
    HK = constants().HK
    hkt = HK / T
    ii, jj = i * i, j * j
    y₁ = jj * Δν * 0.5 * hkt
    y₂ = π * π * 0.5 / OSCILLATOR_FREQUENCY / constants().LIGHT_CGS * Δν^2 / ne
    static = 1.5 + 0.5 * (y₁^2 - 1.384) / (y₁^2 + 1.384)
    impacts = 0.0
    if y₁ <= 8 && y₁ < y₂
        e = y₂ <= 8 ? expint(y₂) : 0.0
        impacts = 1.438 * sqrt(y₁ * (1 - ii / jj)) * (0.4 * exp(-y₁) + expint(y₁) - 0.5 * e)
    end
    β <= 20 && return 8 / (80 + β^3) * (static + impacts)
    d = 2 * jj * LYMAN_FREQUENCY / Δν
    shift = 2π * 1.48e-25 * d * ne * (sqrt(d) * (1.3 * static + 0.3 * impact(behaviour(), impacts)) -
                                      3.9 * LYMAN_FREQUENCY * hkt)
    1.5 / β / β / sqrt(β) * (static * min(1 + shift, 1.25) + impacts)
end

# the value at x₀ of the parabola through three points (YINT)
function interpolate(x::NTuple{3,Real}, y::NTuple{3,Real}, x₀::Real)
    a₁ = (x₀ - x[2]) * (x₀ - x[3]) * (x[3] - x[2])
    a₂ = (x₀ - x[1]) * (x[3] - x₀) * (x[3] - x[1])
    a₃ = (x₀ - x[1]) * (x₀ - x[2]) * (x[2] - x[1])
    (y[1] * a₁ + y[2] * a₂ + y[3] * a₃) / ((x[2] - x[1]) * (x[3] - x[2]) * (x[3] - x[1]))
end

# the order in which the tables are tabulated, which matters where a crossover is carried from one to the next
sequence(h::StarkLines{1}) = sort!(collect(keys(h.tables)))
sequence(h::StarkLines{2}) = filter(line -> haskey(h.tables, line), collect(HELIUM_TABLES))

# The tabulated profiles at the depths of the model. `state` is the width measure and the crossover of the asymptotic
# profile, which Synspec keeps from one call to the next
function tabulate!(h::StarkLines)
    state = (0.0, 0.0)
    for line in sequence(h)
        table = h.tables[line]
        profile = zeros(length(table.Δλ), length(h.T))
        for id in eachindex(h.T)
            state = tabulate!(view(profile, :, id), h, table, line, id, state)
        end
        h.profiles[line] = profile
    end
    h
end

# the profile of hydrogen at one depth (HYDTAB and INTHYD)
function tabulate!(out::AbstractVector, h::StarkLines{1}, s::StarkTable, (i, j), id::Integer, state)
    λ₀ = lookup(i, j, 1)[3]
    T = h.T[id] + TURBULENT_HEATING * h.turbulence
    lt, le = log10(T), log10(h.ne[id])
    dβ = λ₀ * λ₀ / SERIES_LIGHT / (TABLE_FIELD * exp(HOLTSMARK_EXPONENT * log(h.ne[id])) * s.K)
    βD = dβ * (DOPPLER_WAVELENGTH[1] / λ₀ * sqrt(DOPPLER_WAVELENGTH[2] * T))
    b = behaviour()
    outside = le < first(s.ne) * DENSITY_MARGIN || le > last(s.ne) * DENSITY_EXCESS
    hot = lt > last(s.T) * TEMPERATURE_MARGIN && βD > 10
    for k in eachindex(out)
        y = nothing
        if !outside && !hot
            t, e = segment(s.T, lt), segment(s.ne, le)
            cold, warm = view(s.P, k, t:t+1, e), view(s.P, k, t:t+1, e + 1)
            if !(any(<(MISSING_PROFILE), cold) || any(<(MISSING_PROFILE), warm))
                low = interpolate(b, s.T[t], cold[1], s.T[t+1], cold[2], lt)
                high = interpolate(b, s.T[t], warm[1], s.T[t+1], warm[2], lt)
                y = interpolate(b, s.ne[e], low, s.ne[e+1], high, le)
            end
        end
        if y === nothing
            state = switch(βD, 1, state[2])
            y = log10(approximate(h, exp(STARK_LN10 * s.Δλ[k]) / s.K, βD, state..., 2.0) * dβ)
        end
        out[k] = y
    end
    state
end

# the profile of He II at one depth (INTHE2)
function tabulate!(out::AbstractVector, h::StarkLines{2}, s::StarkTable, (i, j), id::Integer, state)
    λ₀ = tune(behaviour(), i) / (1 / i^2 - 1 / j^2)
    T = h.T[id] + HELIUM_HEATING * h.turbulence
    lt, le = log10(T), log10(h.ne[id])
    dβ = λ₀ * λ₀ / SERIES_LIGHT / (TABLE_FIELD * exp(HOLTSMARK_EXPONENT * log(h.ne[id])) * s.K)
    βD = dβ * (DOPPLER_WAVELENGTH[1] / λ₀ * sqrt(WIDTH_MASS[2] * T))
    offset(k) = exp(STARK_LN10 * s.Δλ[k]) / (TABLE_FIELD * exp(HOLTSMARK_EXPONENT * log(h.ne[id])) * s.K)
    outside = le < first(s.ne) * DENSITY_MARGIN || le > last(s.ne) * DENSITY_EXCESS
    hot = lt > last(s.T) * TEMPERATURE_MARGIN && βD > 10
    point(x, v) = clamp(segment(x, v), 1, length(x) - 2)
    for k in eachindex(out)
        if outside || hot
            outside && (state = switch(βD, 2, state[2]))
            hot && !outside && (state = reuse(behaviour(), βD, state))
            out[k] = log10(approximate(h, offset(k), βD, state..., 1.0) * dβ)
        else
            t, e = point(s.T, lt), point(s.ne, le)
            at(e) = interpolate((s.T[t], s.T[t+1], s.T[t+2]), (s.P[k, t, e], s.P[k, t+1, e], s.P[k, t+2, e]), lt)
            out[k] = interpolate((s.ne[e], s.ne[e+1], s.ne[e+2]), (at(e), at(e + 1), at(e + 2)), le)
        end
    end
    state
end

# above the temperatures of its table Synspec takes the width of He II that it had last
reuse(::Behaviour, βD::Real, state) = switch(βD, 2, state[2])
reuse(::Tlusty, βD::Real, state) = state

# whether a line at λ₀ without a table is counted between λ₁ and λ₂
reaches(λ₀::Real, λ₁::Real, λ₂::Real, above::Real, below::Real) =
    (λ₀ <= λ₂ && above * λ₀ > λ₁) || (λ₀ >= λ₁ && below * λ₀ < λ₂)

"""
    select(h::StarkLines, λ₁, λ₂; always = 1) -> Vector{Tuple{Int,Int}}

The lines of `h` that Synspec counts in a range of vacuum wavelengths from `λ₁` to `λ₂` (Å), by the principal quantum
numbers of their levels (`HYLSET` and `HE2SET`). An approximate profile reaches only so far from its line. The Lyman
lines up to the level `always` of hydrogen are counted beyond that, for the tables of them that SYNSPEC 2.01 adds apart.
"""
function select(h::StarkLines{1}, λ₁::Real, λ₂::Real; always::Integer = 1)
    lines = Tuple{Int,Int}[]
    ν₁, ν₂ = SERIES_LIGHT / λ₁, SERIES_LIGHT / λ₂
    (ν₂ >= LYMAN_FREQUENCY || any(((a, b),) -> λ₁ > a && λ₂ < b, HYDROGEN_GAPS)) && return lines
    lowest = λ₂ < 3646 ? 1 : λ₂ < 8200 ? 2 : 3
    index(x) = floor(Int, min(sqrt(x), 1000.0))
    edge = lowest == 1 ? LYMAN_FREQUENCY : BALMER_FREQUENCY
    m₁₀ = index(LYMAN_FREQUENCY / abs(edge - ν₂))
    m₂₀ = edge > ν₁ ? index((lowest == 1 ? LYMAN_FREQUENCY : UPPER_FREQUENCY) / (edge - ν₁)) : 40
    highest = max(lowest, 3 + count(<(λ₁), BRACKETT_SERIES))
    highest == 3 && (highest = lowest)
    for i in (λ₁ > PASCHEN_END ? 4 : lowest):highest
        if i >= 3
            first, last = i + 1, i + (i >= 6 ? 10 : i >= 4 ? 20 : 40)
        else
            first, last = m₁₀ - 1, m₂₀ + 3
            first = max(first, i + 1)
            if h.logg > 3
                first, last = first - 3, last + 5
                first > i + 6 && (first -= 3)
            end
        end
        first, last = max(min(first, 40), i + 1), max(min(last, 40), i + 2)
        for j in first:last
            (haskey(h.tables, (i, j)) || i == 1 && j <= always ||
             reaches(lookup(i, j, 1)[3], λ₁, λ₂, 1.25, 0.75)) && push!(lines, (i, j))
        end
    end
    if λ₂ > FAR_INFRARED
        for i in 8:13, j in i+1:i+4
            reaches(lookup(i, j, 1)[3], λ₁, λ₂, 1.5, 0.5) && push!(lines, (i, j))
        end
    end
    lines
end

function select(h::StarkLines{2}, λ₁::Real, λ₂::Real)
    lines = Tuple{Int,Int}[]
    gaps = HELIUM_GAPS[h.logg < 6 ? 1 : h.logg < 7 ? 2 : 3]
    (λ₂ <= HELIUM_LIMIT || any(((a, b),) -> λ₁ > a && λ₂ < b, gaps)) && return lines
    ν₁, ν₂ = SERIES_LIGHT / λ₁, SERIES_LIGHT / λ₂
    nearest = λ₂ < 910 ? 1 : 2 + count(<=(λ₁), HELIUM_SERIES)
    index(x) = floor(Int, min(sqrt(x), 1000.0))
    member(n, ν) = HELIUM_EDGES[n] > ν ? index(HELIUM_EDGES[n] * n * n / (HELIUM_EDGES[n] - ν)) : 60
    m₁₀, m₂₀ = member(nearest, ν₂), member(nearest, ν₁)
    for i in nearest-min(4, max(0, (nearest - 2) ÷ 2)):nearest
        first = i < nearest && HELIUM_EDGES[i] > ν₂ ? member(i, ν₂) : m₁₀
        last = first + 1
        first = max(first, i + 1)
        if !(h.logg < 6 && ((i == 2 && first <= 6) || (i == 1 && first <= 4)))
            first, last = first - 1, min(m₂₀ + 3, 60)
        end
        if h.logg > 6
            first, last = first - 3, last + 5
            first > i + 6 && (first -= 3)
        end
        for j in max(first, i + 1):min(last, 60)
            push!(lines, (i, j))
        end
    end
    lines
end

# what the levels of a line absorb and emit with: hydrogen's lowest lines are not dissolved
function transfer(h::StarkLines{1}, i::Integer, j::Integer, id::Integer)
    T = h.T[id]
    boltzmann = i * i / (j * j) * exp(HYDROGEN_EXCITATION * (1 / (i * i) - 1 / (j * j)) / T)
    lower, upper = h.population[i, id], h.population[j, id]
    wᵢ, wⱼ = h.occupation[i, id], h.occupation[j, id]
    i <= 2 && j <= i + 2 && return lower, upper * wᵢ / wⱼ * boltzmann
    lower * wⱼ, upper * wᵢ * boltzmann
end

function transfer(h::StarkLines{2}, i::Integer, j::Integer, id::Integer)
    boltzmann = i * i / (j * j) * exp(HELIUM_EXCITATION * (1 / (i * i) - 1 / (j * j)) / h.T[id])
    h.population[i, id] * h.occupation[j, id], h.population[j, id] * h.occupation[i, id] * boltzmann
end

# the factor of a tabulated profile, and the center of its line
function calibrate(h::StarkLines{1}, i::Integer, j::Integer, field::Real)
    _, strength, λ₀ = lookup(i, j, 1)
    k = j - i
    central = k <= size(STARK_CENTRAL, 1) ? STARK_CENTRAL[k, i] : 0.0
    LINE_STRENGTH * (strength + central) * λ₀^2 * INVERSE_SERIES_LIGHT / field, λ₀, field
end

function calibrate(::StarkLines{2}, i::Integer, j::Integer, field::Real)
    b = behaviour()
    λ₀ = tune(b, i) / (inverse(b, i) - inverse(b, j))
    LINE_STRENGTH * HELIUM_STRENGTH[(i, j)], λ₀, 1.0
end

# 1/n², which Synspec takes in single precision for the centers of the tabulated lines
inverse(::Behaviour, n::Integer) = 1 / (n * n)
inverse(::Tlusty208, n::Integer) = degrade(1 / (n * n))

# the approximate profiles: of hydrogen, those of the series 5 and beyond have a formula of their own
higher(::StarkLines{1}, i::Integer) = i >= 5
higher(::StarkLines{2}, i::Integer) = false

# the normal field strength over ne^(2/3)
unitfield(::StarkLines{1}) = TABLE_FIELD
unitfield(::StarkLines{2}) = HELIUM_FIELD

# Add to the absorption `a` and the emission `e` at the wavelengths λ those of the line i → j at depth id, per unit of
# what `transfer` gives. `state` is carried between the lines, as `switch` needs it
function profile!(a, e, λ::AbstractVector, h::StarkLines{Z}, (i, j), id::Integer, field::Real, state,
                  perturbed::Bool = false) where {Z}
    down, up = transfer(h, i, j, id)
    if haskey(h.profiles, (i, j))
        table, values = h.tables[(i, j)], view(h.profiles[(i, j)], :, id)
        factor, λ₀, unit = calibrate(h, i, j, field)
        perturbed && (factor *= spare(behaviour()))
        for k in eachindex(λ, a, e)
            x = log10(max(abs(λ[k] - λ₀), TABLE_CORE) / unit)
            m = segment(table.Δλ, x)
            y = (values[m] * (table.Δλ[m+1] - x) + values[m+1] * (x - table.Δλ[m])) / (table.Δλ[m+1] - table.Δλ[m])
            σ = exp(y * STARK_LN10) * factor
            a[k] += σ * down
            e[k] += σ * up
        end
        return state
    end
    shift, fij, λ₀ = lookup(i, j, Z)
    perβ = 1 / (field * shift)
    dβ = λ₀ * λ₀ * INVERSE_SERIES_LIGHT * perβ
    βD = DOPPLER_WAVELENGTH[1] * sqrt(WIDTH_MASS[Z] * h.T[id] + h.turbulence) / λ₀ * dβ
    factor = LINE_STRENGTH * fij * dβ
    wings = 3.0 - Z                                   # ions and electrons both act in the wings of hydrogen
    perturbed && (wings *= SATELLITE_SHARE)
    state = switch(βD, Z, state[2])
    for k in eachindex(λ, a, e)
        β = abs(λ[k] - λ₀) * perβ
        σ = factor * (higher(h, i) ? starkir(i, j, h.T[id], h.ne[id], β, β / dβ) :
                      approximate(h, β, βD, state..., wings))
        a[k] += σ * down
        e[k] += σ * up
    end
    state
end

# The share of a Stark table that satellites leave to a line. SYNSPEC 2.01 adds them to the whole of it
spare(::Behaviour) = SATELLITE_SHARE
spare(::Tlusty302) = 1.0

# Synspec takes the wavelength of a point from its frequency with a speed of light in single precision
stretch(::Behaviour) = 1.0
stretch(::Tlusty) = degrade(SERIES_LIGHT) / SERIES_LIGHT

# add to the extinction χ and the emissivity η at the wavelengths λ and depth id those of the lines of h. `work` holds
# three vectors as long as λ: where the profiles are taken, and their sums for absorption and emission. The lines from
# the ground level up to the level `satellites` have their satellites from elsewhere
function absorb!(χ::AbstractVector, η::AbstractVector, λ::AbstractVector, h::StarkLines, lines, id::Integer,
                 work = (similar(λ), similar(λ), similar(λ)); satellites::Integer = 1)
    points, a, e = work
    points .= stretch(behaviour()) .* λ
    fill!(a, 0)
    fill!(e, 0)
    T = h.T[id]
    sixth = exp(FIELD_SIXTH * log(h.ne[id]))
    field = unitfield(h) * sixth * sixth * sixth * sixth
    state = (0.0, 0.0)
    for line in lines
        state = profile!(a, e, points, h, line, id, field, state, first(line) == 1 && last(line) <= satellites)
    end
    radiate!(χ, η, λ, a, e, T)
end

# add the sums a and e of what the lines absorb and emit with, less the stimulated emission
function radiate!(χ::AbstractVector, η::AbstractVector, λ::AbstractVector, a::AbstractVector, e::AbstractVector, T::Real)
    K = constants()
    for (k, j) in enumerate(eachindex(χ, η))
        ν = K.LIGHT / λ[k]
        x = exp(-K.HK * ν / T)
        χ[j] += a[k] - x * e[k]
        η[j] += x * K.BN * (ν * 1.0e-15)^3 * e[k]
    end
    χ
end

"""
    LymanLines(spec, atoms, model; gas = nothing, dir, kw...)

The lines of hydrogen with Lyα and Lyβ from Koester's tables of `dir/data/dkdata` in place of their Stark profiles
(`IHYDDK` of SYNSPEC 2.01). The other keywords are those of [`StarkLines`](@ref); the H₂ molecules that broaden Lyα are
those of the `gas`.
"""
struct LymanLines{R<:Real}
    stark::StarkLines{1,R}
    tables::NTuple{2,LymanTable}            # of Lyα and Lyβ
    protons::Vector{R}
    molecules::Vector{R}                    # H₂
end

Base.show(io::IO, ::LymanLines) = print(io, "LymanLines(H I)")

function LymanLines(spec::Spec{<:Real,<:Star}, atoms::Atoms, model::Model; gas::Union{Nothing,Gas} = nothing,
                    dir::AbstractString = root(), kw...)
    nd = length(model.dm)
    composed = compose(spec; kw..., dir, nd)
    protons = proton(spec, composed, atoms, model)
    tables = ntuple(j -> select(LymanTable, joinpath(dir, "data", source(Quasimolecular())), j + 1), 2)
    LymanLines(StarkLines{1}(spec, atoms, model; dir, kw...), tables, protons,
               gas === nothing ? zeros(nd) : copy(gas.h2))
end

# the density of the protons at each depth
function proton(spec::Spec, abund::Abundances, atoms::Atoms, model::Model)
    k = findfirst(i -> i.atom == 1 && i.iz == 1, atoms.ions)
    [k === nothing ? inventory(spec, abund, model, id)[1][2] : model.popul[atoms.ions[k].nlast+1, id]
     for id in eachindex(model.dm)]
end

# The densities of the perturbers that the tables see. SYNSPEC 2.01 reads Koester's tables once it has read the Stark
# tables of IHYDPR: without those, the electrons alone broaden Lyα and Lyβ
unread(::Behaviour, h::StarkLines, gas) = gas
unread(::Tlusty302, h::StarkLines, gas) = isempty(h.tables) ? (; gas.ne, nh = 0.0, np = 0.0, nh2 = 0.0) : gas

# whether Koester's tables replace the profile of the line i → j
istabulated((i, j)) = i == 1 && j <= 3

function absorb!(χ::AbstractVector, η::AbstractVector, λ::AbstractVector, l::LymanLines, lines, id::Integer,
                 work = (similar(λ), similar(λ), similar(λ)); satellites::Integer = 1)
    h = l.stark
    absorb!(χ, η, λ, h, Iterators.filter(!istabulated, lines), id, work; satellites)
    any(istabulated, lines) || return χ
    points, a, e = work                      # the points are those that the other lines left
    fill!(a, 0)
    fill!(e, 0)
    T = h.T[id]
    gas = unread(behaviour(), h, (; ne = h.ne[id], nh = h.population[1, id], np = l.protons[id], nh2 = l.molecules[id]))
    for (i, j) in lines
        istabulated((i, j)) || continue
        down, up = transfer(h, i, j, id)
        table = l.tables[j-1]
        for k in eachindex(points, a, e)
            σ = consult(table, points[k], T, gas)
            a[k] += σ * down
            e[k] += σ * up
        end
    end
    radiate!(χ, η, λ, a, e, T)
end

"""
    SatelliteLines(spec, atoms, model, lines; satellites, dir, kw...)

The lines of hydrogen, [`StarkLines`](@ref) or [`LymanLines`](@ref), with the quasi-molecular satellites of Allard's
tables `laquasi.dat`, … of `dir/data` on the Lyman lines up to `satellites` = `:lyα`, `:lyβ` or `:lyγ`
(`NUNALP`, … of SYNSPEC 2.01). Their Stark wings are halved.
"""
struct SatelliteLines{H,R<:Real}
    lines::H
    tables::Vector{SatelliteTable}          # of Lyα, Lyβ, …
    protons::Vector{R}
end

Base.show(io::IO, l::SatelliteLines) = print(io, "SatelliteLines(H I, ", length(l.tables), " with satellites)")

function SatelliteLines(spec::Spec{<:Real,<:Star}, atoms::Atoms, model::Model, lines; satellites::Symbol,
                        dir::AbstractString = root(), kw...)
    admit(:satellites, satellites)
    composed = compose(spec; kw..., dir, nd = length(model.dm))
    tables = [select(SatelliteTable, joinpath(dir, "data"), j) for j in 2:extent(satellites)]
    SatelliteLines(lines, tables, proton(spec, composed, atoms, model))
end

# the lines of hydrogen without their satellites
stark(h::StarkLines) = h
stark(l::LymanLines) = l.stark

# whether the satellites of the line to the level j are already in its profile: Koester's tables have their own, to
# which SYNSPEC 2.01 adds Allard's
covered(::Behaviour, ::StarkLines, j::Integer) = false
covered(::Behaviour, ::LymanLines, j::Integer) = istabulated((1, j))
covered(::Tlusty302, ::LymanLines, j::Integer) = false

function absorb!(χ::AbstractVector, η::AbstractVector, λ::AbstractVector, s::SatelliteLines, counted, id::Integer,
                 work = (similar(λ), similar(λ), similar(λ)))
    absorb!(χ, η, λ, s.lines, counted.lines, id, work; satellites = length(s.tables) + 1)
    h = stark(s.lines)
    perturbed((_, j)) = !covered(behaviour(), s.lines, j)
    any(perturbed, counted.satellites) || return χ
    points, a, e = work                      # the points are those that the lines left
    fill!(a, 0)
    fill!(e, 0)
    nh, np = h.population[1, id], s.protons[id]
    for (i, j) in counted.satellites
        perturbed((i, j)) || continue
        down, up = transfer(h, i, j, id)
        table = s.tables[j-1]
        for k in eachindex(points, a, e)
            σ = consult(table, points[k], nh, np; tail = true)
            a[k] += σ * down
            e[k] += σ * up
        end
    end
    radiate!(χ, η, λ, a, e, h.T[id])
end

# the lines of hydrogen or of a hydrogenic ion
const HydrogenicLines = Union{StarkLines,LymanLines,SatelliteLines}

depths(h::StarkLines) = length(h.T)
depths(l::LymanLines) = depths(l.stark)
depths(s::SatelliteLines) = depths(s.lines)
select(l::LymanLines, λ₁::Real, λ₂::Real) = select(l.stark, λ₁, λ₂; always = 3)

# the lines, and those of them that have satellites
function select(s::SatelliteLines, λ₁::Real, λ₂::Real)
    top = length(s.tables) + 1
    satellites = [(i, j) for (i, j) in select(stark(s.lines), λ₁, λ₂; always = top) if i == 1 && j <= top]
    (; lines = select(s.lines, λ₁, λ₂), satellites)
end

function check(χ::AbstractMatrix, η::AbstractMatrix, λ::AbstractVector, h::HydrogenicLines)
    size(χ) == size(η) == (length(λ), depths(h)) ||
        throw(DimensionMismatch("χ and η must be $(length(λ)) wavelengths by $(depths(h)) depths"))
end

"""
    absorb!(χ, η, λ, h::Union{StarkLines,LymanLines,SatelliteLines})

Add the lines of `h` to the extinction `χ` and the emissivity `η`, matrices of the vacuum wavelengths `λ` (Å) by the
depths. Which lines are counted at a wavelength depends on it alone.
"""
function absorb!(χ::AbstractMatrix, η::AbstractMatrix, λ::AbstractVector{<:Real}, h::HydrogenicLines)
    check(χ, η, λ, h)
    lines = [select(h, x, x) for x in λ]
    spread(depths(h)) do id, _
        work = (zeros(1), zeros(1), zeros(1))
        for j in eachindex(λ)
            isempty(lines[j]) || absorb!(view(χ, j:j, id), view(η, j:j, id), view(λ, j:j), h, lines[j], id, work)
        end
    end
    χ, η
end

# the same for one interval of Synspec, whose ascending wavelengths λ share the lines that are counted
function blend!(χ::AbstractMatrix, η::AbstractMatrix, λ::AbstractVector{<:Real}, h::HydrogenicLines)
    check(χ, η, λ, h)
    lines = select(h, first(λ), last(λ))
    isempty(lines) && return χ, η
    spread(depths(h)) do id, _
        absorb!(view(χ, :, id), view(η, :, id), λ, h, lines, id)
    end
    χ, η
end

# the hydrogenic ions whose lines are added to a spectrum
function hydrogenic(spec::Spec, atoms::Atoms, model::Model; hydrogen::Bool = true, ionizedhelium::Bool = false,
                    lymanprofile::Union{Nothing,Symbol} = nothing, satellites::Union{Nothing,Symbol} = nothing, kw...)
    admit(:lymanprofile, lymanprofile)
    gases = HydrogenicLines[]
    if hydrogen
        lines = lymanprofile === nothing ? StarkLines{1}(spec, atoms, model; kw...) :
                                           LymanLines(spec, atoms, model; kw...)
        push!(gases, satellites === nothing ? lines : SatelliteLines(spec, atoms, model, lines; satellites, kw...))
    end
    ionizedhelium && push!(gases, StarkLines{2}(spec, atoms, model; kw...))
    gases
end
