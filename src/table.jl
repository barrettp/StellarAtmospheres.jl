# The opacity tables of TLUSTY: the logarithm of the opacity per gram on a grid of temperature, density and frequency
# (TABINI), its interpolation to other frequencies (TABINT) and to a temperature and density (OPCTAB).

const TABLE_FREQUENCY_LIMIT = 3.2880        # frtlim: no larger frequency of a table is read, 10¹⁵ Hz
const TABLE_FREQUENCY_UNIT = 1.0e15
const TABLE_FREQUENCY_SCALED = 1.0e6        # a smaller limit is in units of TABLE_FREQUENCY_UNIT
const TABLE_MARGIN = (degrade(0.99), degrade(1.01))  # a frequency this far outside those of a table has no opacity
const NO_OPACITY = -1.0e4                    # a logarithm of an opacity whose exponential is 0

"""
    OpacityTable

A table of the opacity per gram (cm²/g) of a gas: `lnκ[t, r, ij]`, its logarithm at the logarithms `lnT[t]` of the
temperature and `lnρ[r]` of the density and at the frequency `ν[ij]` (Hz, decreasing). `read(path, OpacityTable)` reads a
table of TLUSTY in its text form, without the frequencies of `frtlim` and more (in units of 10¹⁵ Hz below 10⁶).
[`interpolate`](@ref) brings it to other frequencies and [`absorb!`](@ref) evaluates it.
"""
struct OpacityTable{R<:Real}
    lnT::Vector{Float64}
    lnρ::Vector{Float64}
    ν::Vector{Float64}
    lnκ::Array{R,3}
end

Base.show(io::IO, t::OpacityTable) = print(io, "OpacityTable(", length(t.lnT), " temperatures, ", length(t.lnρ),
    " densities, ", length(t.ν), " frequencies)")

# the next line of `lines` and its state
function pull(lines, state...)
    next = iterate(lines, state...)
    next === nothing && throw(ArgumentError("the opacity table ends too soon"))
    next
end

# fill `x` with the numbers that begin on the next line, which may take several lines, as a list-directed READ does
function gather!(x::AbstractArray, lines, state)
    n = 0
    while n < length(x)
        line, state = pull(lines, state)
        for word in eachsplit(line)
            n < length(x) || break
            x[n+=1] = parse(eltype(x), word)
        end
    end
    state
end

function Base.read(path::AbstractString, ::Type{OpacityTable}; frtlim::Real = TABLE_FREQUENCY_LIMIT)
    νlimit = frtlim < TABLE_FREQUENCY_SCALED ? frtlim * TABLE_FREQUENCY_UNIT : Float64(frtlim)
    lines = eachsplit(read(path, String), '\n')
    line, state = pull(lines)
    while !startswith(line, "number of frequencies")    # after the abundances and the other sources of the table
        line, state = pull(lines, state)
    end
    counts = zeros(Int, 3)
    state = gather!(counts, lines, state)
    nν, nT, nρ = counts
    nρ > 0 || throw(ArgumentError("opacity tables with densities that depend on the temperature are not read yet"))
    lnT, lnρ = zeros(nT), zeros(nρ)
    _, state = pull(lines, state)
    state = gather!(lnT, lines, state)
    _, state = pull(lines, state)
    state = gather!(lnρ, lines, state)
    _, state = pull(lines, state)
    state = gather!(zeros(nT * nρ), lines, state)         # the electron densities of the table's equation of state
    ν = zeros(nν)
    lnκ = Array{Float32,3}(undef, nT, nρ, nν)           # TLUSTY reads the opacities in single precision
    n = 0
    frequency = zeros(1)
    for _ in 1:nν
        _, state = pull(lines, state)                # an empty line and the number of the frequency
        _, state = pull(lines, state)
        state = gather!(frequency, lines, state)
        for r in 1:nρ
            state = gather!(view(lnκ, :, r, n + 1), lines, state)
        end
        frequency[1] < νlimit && (ν[n+=1] = frequency[1])
    end
    OpacityTable(lnT, lnρ, ν[1:n], lnκ[:, :, 1:n])
end

# the logarithm of the opacity at a frequency outside the table. TLUSTY puts the logarithm, not the opacity, to zero.
missingopacity(::Corrected) = NO_OPACITY      # not -Inf, whose differences are not numbers
missingopacity(::Tlusty208) = 0.0

"""
    sample(table::OpacityTable; nfreqtable = 0) -> (; ν, w)

The frequencies of a model with the opacities of `table`, and their weights of the trapezoidal rule: `nfreqtable`
frequencies spaced evenly in logarithm over those of the table, or those of the table if `nfreqtable` is 0.
"""
function sample(table::OpacityTable; nfreqtable::Integer = 0)
    nfreqtable == 0 || nfreqtable > 1 ||
        throw(ArgumentError("the number of frequencies of a table is 0 or more than 1, not $nfreqtable"))
    ν = if nfreqtable == 0
        copy(table.ν)
    else
        low, high = log(table.ν[end]), log(table.ν[1])
        [exp(low + (high - low) * (k - 1) / (nfreqtable - 1)) for k in nfreqtable:-1:1]
    end
    n = length(ν)
    w = [0.5 * (ν[max(ij - 1, 1)] - ν[min(ij + 1, n)]) for ij in 1:n]
    (; ν, w)
end

"""
    interpolate(table::OpacityTable, ν) -> OpacityTable

The table at the frequencies `ν`, with the logarithm of the opacity linear in that of the frequency (`TABINT`). Beyond
its frequencies by more than 1% there is no opacity; with [`Tlusty208`](@ref) it is 1 cm²/g there.
"""
function interpolate(table::OpacityTable, ν::AbstractVector{<:Real})
    n = length(table.ν)
    n > 1 || throw(ArgumentError("an opacity table needs two frequencies to be interpolated"))
    low, high = TABLE_MARGIN[1] * table.ν[end], TABLE_MARGIN[2] * table.ν[1]
    absent = missingopacity(behaviour())
    lnκ = Array{Float64,3}(undef, length(table.lnT), length(table.lnρ), length(ν))
    κ = reshape(table.lnκ, :, n)
    out = reshape(lnκ, size(κ, 1), length(ν))
    for (ij, f) in enumerate(ν)
        if f < low || f > high
            view(out, :, ij) .= absent
            continue
        end
        j = clamp(searchsortedlast(table.ν, f; rev = true), 1, n - 1)
        x = log(f / table.ν[j]) / log(table.ν[j+1] / table.ν[j])
        @inbounds @simd for k in axes(out, 1)
            out[k, ij] = κ[k, j] + (Float64(κ[k, j+1]) - κ[k, j]) * x
        end
    end
    OpacityTable(table.lnT, table.lnρ, Vector{Float64}(ν), lnκ)
end

# the interval of the grid `x` that holds `v`, and the place of `v` in it: below the grid the table is taken at its
# first point, and above it the last interval is extrapolated
function place(x::AbstractVector{<:Real}, v::Real)
    length(x) == 1 && return 1, 1, 0.0
    j = clamp(searchsortedlast(x, v), 1, length(x) - 1)
    j, j + 1, v < x[1] ? 0.0 : (v - x[j]) / (x[j+1] - x[j])
end

# the logarithm of the opacity at a frequency, between the four points of the grid about a temperature and density
@inline function blend(lnκ::AbstractArray{<:Real,3}, (t₁, t₂, t), (r₁, r₂, r), ij::Integer)
    cold = lnκ[t₁, r₁, ij] + r * (Float64(lnκ[t₁, r₂, ij]) - lnκ[t₁, r₁, ij])
    hot = lnκ[t₂, r₁, ij] + r * (Float64(lnκ[t₂, r₂, ij]) - lnκ[t₂, r₁, ij])
    cold + (hot - cold) * t
end

"""
    absorb(table::OpacityTable, ij, T, ρ) -> κ
    absorb!(κ, table::OpacityTable, T, ρ) -> κ

The opacity per gram (cm²/g) of `table` at its frequency `ij`, or at all its frequencies, for the temperature `T` and
density `ρ`, with its logarithm linear in those of `T` and `ρ` (`OPCTAB`). Below the temperatures or densities of the
table it has its value at the lowest, and above them it is extrapolated. It does not include the scattering.
"""
absorb(table::OpacityTable, ij::Integer, T::Real, ρ::Real) =
    exp(blend(table.lnκ, place(table.lnT, log(T)), place(table.lnρ, log(ρ)), ij))

function absorb!(κ::AbstractVector, table::OpacityTable, T::Real, ρ::Real)
    axes(κ, 1) == axes(table.lnκ, 3) || throw(DimensionMismatch("one opacity for each frequency of the table"))
    t, r = place(table.lnT, log(T)), place(table.lnρ, log(ρ))
    @inbounds for ij in eachindex(κ)
        κ[ij] = exp(blend(table.lnκ, t, r, ij))
    end
    κ
end
