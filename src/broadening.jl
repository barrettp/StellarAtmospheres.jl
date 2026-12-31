# The tabulated Stark broadening of the lines of hydrogen, from the tables of Lemke and of Tremblay & Bergeron (LEMINI and
# INTHYD of TLUSTY)

const STARK_LN10 = degrade(2.3025851)           # ln 10 of the tables and of their profiles
const STARK_ASYMPTOTE = (degrade(2.5), degrade(0.477121), degrade(0.6666667))  # of the asymptotic wing of a table
const DENSITY_MARGIN = degrade(0.99)            # of the logarithm of the lowest density of a table
const TEMPERATURE_MARGIN = degrade(1.01)        # of the logarithm of the highest temperature of a table
const MISSING_PROFILE = degrade(-99.0)          # a table has no profile where its value is below this

"""
    StarkTable

The profile of one line of hydrogen: `P[i, t, e]`, its common logarithm at the common logarithms `Δλ[i]` of the wavelength
offset (Å) per unit normal field strength, `T[t]` of the temperature and `ne[e]` of the electron density, and the constant
`K` of its asymptotic wing. `read(path, StarkTable)` reads the tables of a file, such as `data/tremblay.dat`, by the
principal quantum numbers of the lines.
"""
struct StarkTable{R<:Real}
    Δλ::Vector{R}
    T::Vector{R}
    ne::Vector{R}
    P::Array{R,3}
    K::R
end

Base.show(io::IO, t::StarkTable) = print(io, "StarkTable(", length(t.Δλ), " wavelengths, ", length(t.T),
    " temperatures, ", length(t.ne), " densities)")

function Base.read(path::AbstractString, ::Type{StarkTable})
    open(path) do io
        words = String[]
        # the next n values, from as many records as it takes, as a list-directed READ has them
        function take(n)
            empty!(words)
            while length(words) < n
                append!(words, split(readline(io)))
            end
            words
        end
        tables = Dict{Tuple{Int,Int},StarkTable{Float64}}()
        for _ in 1:parse(Int, take(1)[1])
            heads = map(1:parse(Int, take(1)[1])) do _
                w = take(11)
                i, j, nλ, ne, nT = parse.(Int, (w[1], w[2], w[9], w[10], w[11]))
                λ₀, e₀, t₀, dλ, de, dt = parse.(Float64, view(w, 3:8))
                (; line = (i, j), Δλ = [λ₀ + (k - 1) * dλ for k in 1:nλ], T = [t₀ + (k - 1) * dt for k in 1:nT],
                 ne = [e₀ + (k - 1) * de for k in 1:ne])
            end
            for h in heads
                readline(io)                                # the title of the line
                nλ = length(h.Δλ)
                P = Array{Float64,3}(undef, nλ, length(h.T), length(h.ne))
                for e in eachindex(h.ne), t in eachindex(h.T)
                    w = take(nλ + 1)
                    P[:, t, e] .= parse.(Float64, view(w, 2:nλ+1))
                end
                wing, shift, power = STARK_ASYMPTOTE
                K = exp(power * (P[nλ, 1, 1] + wing * h.Δλ[nλ] - shift) * STARK_LN10)
                tables[h.line] = StarkTable(h.Δλ, h.T, h.ne, P, K)
            end
        end
        tables
    end
end

const STARK_CACHE = Dict{String,Dict{Tuple{Int,Int},StarkTable{Float64}}}()

# the tables of a file, read once
select(::Type{StarkTable}, path::AbstractString) = get!(() -> read(path, StarkTable), STARK_CACHE, abspath(path))

# the first of the two points of x that v is between, or of the two at the end that it is beyond
segment(x::AbstractVector, v::Real) = min(searchsortedfirst(view(x, 2:length(x)), v), length(x) - 1)

# The value at x from those at x₁ and x₂. INTHYD fits a parabola through three points but sets two: the third is zero in
# x and in y, which interpolates y/x linearly in place of y
interpolate(::Corrected, x₁::Real, y₁::Real, x₂::Real, y₂::Real, x::Real) = y₁ + (y₂ - y₁) * (x - x₁) / (x₂ - x₁)
interpolate(::Tlusty, x₁::Real, y₁::Real, x₂::Real, y₂::Real, x::Real) =
    x * (y₁ / x₁ * (x₂ - x) + y₂ / x₂ * (x - x₁)) / (x₂ - x₁)

# the logarithm of the profile at the wavelength i of the table, for the logarithms lt of the temperature and le of the
# electron density; nothing where the profile is that of the asymptotic formula
function evaluate(b::Behaviour, s::StarkTable, i::Integer, lt::Real, le::Real)
    (le < first(s.ne) * DENSITY_MARGIN || lt > last(s.T) * TEMPERATURE_MARGIN) && return nothing
    t, e = segment(s.T, lt), segment(s.ne, le)
    cold, hot = view(s.P, i, t:t+1, e), view(s.P, i, t:t+1, e + 1)
    (any(<(MISSING_PROFILE), cold) || any(<(MISSING_PROFILE), hot)) && return nothing
    low = interpolate(b, s.T[t], cold[1], s.T[t+1], cold[2], lt)
    high = interpolate(b, s.T[t], hot[1], s.T[t+1], hot[2], lt)
    interpolate(b, s.ne[e], low, s.ne[e+1], high, le)
end

# Koester's tables of the broadening of Lyα and Lyβ (DKINI, DKPROF, LALPDK and LBETDK of TLUSTY 3.02)
const LYMAN_FIELD = (degrade(1.254e-9), degrade(0.666667))  # factor and power of ne of the field of the electrons
const LYMAN_SLOPE = degrade(5.7565)                         # of their wing, in the natural logarithm of the offset
const LYMAN_MOLECULES = degrade(1e-10)                      # H₂ per H atom below which H₂ broadens nothing
const LYMAN_MISSING = degrade(1e-40)                        # the cross-section beyond the wavelengths of a table
const LYMAN_NORMALIZATION = 18                              # the decades between a table and its cross-section
# by the upper level: the wavelength (Å), 8.853e-29 λ² f, the least offset over the field and the factor and the
# logarithm of the wing of the electrons, and the files of the perturbers H, H⁺ and H₂
const LYMAN_LINES = (
    (λ₀ = degrade(1215.67), strength = Float64(1215.67f0^2 * 88.53f0 * 0.4162f0 * 1.0f-30),
     floor = degrade(1.04194e-3), electrons = (Float64(1.34896f0 / 3), Float64(2.3025851f0 * 3.0039f0)),
     files = ("ly_alpha_hh.tab", "ly_alpha_hp2026.tab", "ly_alpha_h2.tab")),
    (λ₀ = degrade(1025.73), strength = Float64(1025.73f0^2 * 88.53f0 * 0.0791f0 * 1.0f-30),
     floor = degrade(1.5258e-3), electrons = (1.0, Float64(2.3025851f0 * 3.25358f0)),
     files = ("ly_beta_hh2026.tab", "ly_beta_hp2026.tab")))

"""
    PerturberTable

One of Koester's tables of a Lyman line and a kind of perturber: at the density `10^density[d]` cm⁻³, `P[d][i, t]` is
the common logarithm of the profile at the wavelength `λ[d][i]` (Å) and the temperature `T[d][t]`.
`read(path, PerturberTable)` reads a file such as `data/dkdata/ly_alpha_hh.tab`.
"""
struct PerturberTable
    density::Vector{Float64}
    λ::Vector{Vector{Float64}}
    T::Vector{Vector{Float64}}
    P::Vector{Matrix{Float64}}
end

Base.show(io::IO, t::PerturberTable) = print(io, "PerturberTable(", length(t.density), " densities)")

function Base.read(path::AbstractString, ::Type{PerturberTable})
    open(path) do io
        while !eof(io) && !occursin(r"^END|^....---", readline(io))
        end
        # the values of the next record, of n at least
        function record(n)
            words = split(readline(io))
            while length(words) < n
                append!(words, split(readline(io)))
            end
            words
        end
        table = PerturberTable(Float64[], Vector{Float64}[], Vector{Float64}[], Matrix{Float64}[])
        for _ in 1:parse(Int, record(1)[1])
            head = record(3)
            nλ, nT = parse(Int, head[2]), parse(Int, head[3])
            while length(head) < 3 + nT
                append!(head, split(readline(io)))
            end
            λ, P = zeros(nλ), zeros(nλ, nT)
            for i in 1:nλ
                w = record(nT + 1)
                λ[i] = parse(Float64, w[1])
                P[i, :] .= parse.(Float64, view(w, 2:nT+1))
            end
            push!(table.density, parse(Float64, head[1]))
            push!(table.λ, λ)
            push!(table.T, parse.(Float64, view(head, 4:3+nT)))
            push!(table.P, P)
        end
        table
    end
end

# the first of the two points of x that v is between, and the share of the second, held at the ends of x. The bisection
# is that of LOCAT, which picks its own interval where the points are out of order
function clasp(x::AbstractVector, v::Real)
    n = length(x)
    v <= first(x) && return 1, 0.0
    v >= last(x) && return n - 1, 1.0
    l, u = 0, n + 1
    while u - l > 1
        m = (l + u) >> 1
        (last(x) > first(x)) == (v >= x[m]) ? (l = m) : (u = m)
    end
    l, (v - x[l]) / (x[l+1] - x[l])
end

# the logarithm at the density d, linear in wavelength and temperature
function evaluate(t::PerturberTable, d::Integer, λ::Real, T::Real)
    i, a = clasp(t.λ[d], λ)
    j, b = clasp(t.T[d], T)
    P = t.P[d]
    (1 - b) * ((1 - a) * P[i, j] + a * P[i+1, j]) + b * ((1 - a) * P[i, j+1] + a * P[i+1, j+1])
end

# the profile at the wavelength λ for the temperature T and the density n of the perturbers, linear in the logarithm
# between the densities of the table and proportional to n beyond them (DKPROF)
function consult(t::PerturberTable, λ::Real, T::Real, n::Real)
    x = log10(n)
    d, b = clasp(t.density, x)
    first(t.λ[d]) <= λ <= last(t.λ[d]) || return LYMAN_MISSING
    exp10((1 - b) * evaluate(t, d, λ, T) + b * evaluate(t, d + 1, λ, T) + x - LYMAN_NORMALIZATION)
end

"""
    LymanTable

The broadening of Lyα or Lyβ by Koester's tables: by neutral hydrogen, by protons, for Lyα by H₂, and by the
electrons with a wing of their own.
"""
struct LymanTable
    upper::Int
    neutral::PerturberTable
    proton::PerturberTable
    molecule::Union{Nothing,PerturberTable}
end

Base.show(io::IO, t::LymanTable) = print(io, "LymanTable(1→", t.upper, ")")

# the densities of ly_alpha_hp2026.tab are out of order, which DKPROF takes as they are
collate(::Behaviour, t::PerturberTable) = (p = sortperm(t.density); PerturberTable(t.density[p], t.λ[p], t.T[p], t.P[p]))
collate(::Tlusty, t::PerturberTable) = t

const PERTURBER_CACHE = Dict{String,PerturberTable}()

select(::Type{PerturberTable}, path::AbstractString) =
    get!(() -> read(path, PerturberTable), PERTURBER_CACHE, abspath(path))

# the tables of the line to the level `upper`, 2 or 3, from the files of a folder
function select(::Type{LymanTable}, folder::AbstractString, upper::Integer)
    files = LYMAN_LINES[upper-1].files
    part(i) = collate(behaviour(), select(PerturberTable, joinpath(folder, files[i])))
    LymanTable(upper, part(1), part(2), length(files) > 2 ? part(3) : nothing)
end

# the cross-section at the wavelength λ (Å) for the temperature T and the densities of `gas`: of the electrons `ne`,
# the hydrogen atoms in their ground level `nh`, the protons `np` and the molecules `nh2`
function consult(l::LymanTable, λ::Real, T::Real, gas)
    line = LYMAN_LINES[l.upper-1]
    σ = consult(l.neutral, λ, T, gas.nh) + consult(l.proton, λ, T, gas.np)
    l.molecule !== nothing && gas.nh2 > LYMAN_MOLECULES * gas.nh && (σ += consult(l.molecule, λ, T, gas.nh2))
    field = LYMAN_FIELD[1] * gas.ne^LYMAN_FIELD[2]
    α = log10(max(abs(λ - line.λ₀) / field, line.floor))
    scale, offset = line.electrons
    (σ + scale * exp(offset - LYMAN_SLOPE * α) / field) * line.strength
end

# Allard's tables of the quasi-molecular satellites of Lyα, Lyβ and Lyγ: their files, and the single-precision
# wavelengths (Å) and oscillator strengths that normalize them
const SATELLITE_LINES = (
    (file = "laquasi.dat", strength = Float64(8.8528f-29 * 1215.6f0 * 1215.6f0 * 0.41618f0)),
    (file = "lbquasi.dat", strength = Float64(8.8528f-29 * 1025.73f0 * 1025.7f0 * 0.0791f0)),
    (file = "lgquasi.dat", strength = Float64(8.8528f-29 * 972.53f0 * 972.53f0 * 0.0290f0)))
const SATELLITE_POWER = 2.5                  # of the wing of Lyα beyond its table
const SATELLITE_CENTER = 1215.67             # from which that wing falls off (Å)

# the Lyman lines that `satellites` names, by the level that the last of them reaches
const SATELLITES = (lyα = 2, lyβ = 3, lyγ = 4)
const SATELLITE_SHARE = 0.5                  # of the Stark wings that they leave to a line

const SATELLITE_WINDOW = (911.0, 1727.0)    # outside which TLUSTY has no satellites (Å)

extent(::Nothing) = 1
extent(satellites::Symbol) = SATELLITES[satellites]

"""
    SatelliteTable

The quasi-molecular satellites of one Lyman line by Allard's tables, expanded to second order in the densities of the
hydrogen atoms and protons over the reference densities of the table.
"""
struct SatelliteTable
    upper::Int
    λ::Vector{Float64}               # Å, ascending
    c::Matrix{Float64}               # of n, n², p, p² and np, at each wavelength
    density::NTuple{2,Float64}       # the reference densities of atoms and protons
    volume::NTuple{2,Float64}        # their interaction volumes
end

Base.show(io::IO, t::SatelliteTable) = print(io, "SatelliteTable(1→", t.upper, ", ", length(t.λ), " wavelengths)")

function Base.read(path::AbstractString, ::Type{SatelliteTable}; upper::Integer)
    words = split(replace(read(path, String), 'D' => 'E'))
    value(i) = parse(Float64, words[i])
    n = parse(Int, words[1])
    λ = [value(6k) for k in 1:n]
    c = [value(6k + j) for j in 1:5, k in 1:n]
    SatelliteTable(upper, λ, c, (exp10(value(2)), exp10(value(3))), (value(4), value(5)))
end

const SATELLITE_CACHE = Dict{String,SatelliteTable}()

# the table of the line to the level `upper`, 2 to 4, from the files of a folder
function select(::Type{SatelliteTable}, folder::AbstractString, upper::Integer)
    path = abspath(joinpath(folder, SATELLITE_LINES[upper-1].file))
    get!(() -> read(path, SatelliteTable; upper), SATELLITE_CACHE, path)
end

# the cross-section at the wavelength λ (Å) per atom in the ground level, for `nh` such atoms
# and `np` protons per cm³. With `tail`, Lyα goes on beyond its table
function consult(t::SatelliteTable, λ::Real, nh::Real, np::Real; tail::Bool = false)
    beyond = λ > last(t.λ)
    (λ < first(t.λ) || beyond && !(tail && t.upper == 2)) && return 0.0
    n, p = nh / t.density[1], np / t.density[2]
    v = n * t.volume[1] + p * t.volume[2]
    k = clamp(searchsortedlast(t.λ, λ), 1, length(t.λ) - 1)
    a = beyond ? 1.0 : (λ - t.λ[k]) / (t.λ[k+1] - t.λ[k])
    at(j) = (1 - a) * t.c[j, k] + a * t.c[j, k+1]
    σ = (n * at(1) + p * at(3) + n^2 * at(2) + p^2 * at(4) + n * p * at(5)) / (1 + v + v^2 / 2) *
        SATELLITE_LINES[t.upper-1].strength
    beyond ? σ / ((λ - SATELLITE_CENTER) / (last(t.λ) - SATELLITE_CENTER))^SATELLITE_POWER : σ
end
