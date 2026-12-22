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
interpolate(::Tlusty208, x₁::Real, y₁::Real, x₂::Real, y₂::Real, x::Real) =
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
