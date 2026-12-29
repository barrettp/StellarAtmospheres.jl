# The opacity tables of TLUSTY: the logarithm of the opacity per gram on a grid of temperature, density and frequency
# (TABINI), its interpolation to other frequencies (TABINT) and to a temperature and density, and the scattering that is
# added to it (RAYLEIGH and OPCTAB).

const TABLE_FREQUENCY_LIMIT = 3.2880        # frtlim: no larger frequency of a table is read, 10¹⁵ Hz
const TABLE_FREQUENCY_UNIT = 1.0e15
const TABLE_FREQUENCY_SCALED = 1.0e6        # a smaller limit is in units of TABLE_FREQUENCY_UNIT
const TABLE_MARGIN = (degrade(0.99), degrade(1.01))  # a frequency this far outside those of a table has no opacity
const NO_OPACITY = -1.0e4                    # a logarithm of an opacity whose exponential is 0

# the keywords of the sources of opacity that a table says whether it has, in the order of its header
const TABLE_SOURCES = (:iophmi, :ioph2p, :iophem, :ch, :oh, :h2minus, :ciah2h2, :ciah2he, :ciah2h, :ciahhe)

"""
    OpacityTable

A table of the opacity per gram (cm²/g) of a gas: `lnκ[t, r, ij]`, its logarithm at the logarithms `lnT[t]` of the
temperature and `lnρ[r]` of the density and at the frequency `ν[ij]` (Hz, decreasing). `read(path, OpacityTable)` reads a
table of TLUSTY in its text form, without the frequencies of `frtlim` and more (in units of 10¹⁵ Hz below 10⁶).
`included` holds the keywords of the sources of opacity, such as `:iophmi` (H⁻), that the header of the table says it has.
[`interpolate`](@ref) brings it to other frequencies and [`absorb!`](@ref) evaluates it.
"""
struct OpacityTable{R<:Real}
    lnT::Vector{Float64}
    lnρ::Vector{Float64}
    ν::Vector{Float64}
    lnκ::Array{R,3}
    included::Vector{Symbol}
end

OpacityTable(lnT, lnρ, ν, lnκ) = OpacityTable(lnT, lnρ, ν, lnκ, Symbol[])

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
    included = Symbol[]
    while !startswith(line, "number of frequencies")    # after the abundances and the other sources of the table
        if startswith(line, "additional opacities")
            _, state = pull(lines, state)
            flags = zeros(Int, length(TABLE_SOURCES))
            state = gather!(flags, lines, state)
            append!(included, source for (source, flag) in zip(TABLE_SOURCES, flags) if flag > 0)
        end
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
    OpacityTable(lnT, lnρ, ν[1:n], lnκ[:, :, 1:n], included)
end

# the logarithm of the opacity at a frequency outside the table. TLUSTY puts the logarithm, not the opacity, to zero.
missingopacity(::Corrected) = NO_OPACITY      # not -Inf, whose differences are not numbers
missingopacity(::Tlusty) = 0.0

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
    (; ν, w = trapezoid(ν))
end

# the weights of the trapezoidal rule over the decreasing frequencies `ν`
trapezoid(ν::AbstractVector{<:Real}) = [0.5 * (ν[max(ij - 1, 1)] - ν[min(ij + 1, length(ν))]) for ij in eachindex(ν)]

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
    OpacityTable(table.lnT, table.lnρ, Vector{Float64}(ν), lnκ, table.included)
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
table it has its value at the lowest, and above them it is extrapolated. It does not include the scattering, which
[`TableSections`](@ref) adds.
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

# TLUSTY takes the frequency of He and H₂ from a variable that it never sets (RAYLEIGH), which leaves them without
# Rayleigh scattering
mute(::Behaviour, density) = density
mute(::Tlusty208, density) = zero(density)

"""
    TableSections

An opacity table at the frequencies of a model, with those frequencies `ν`, their weights `w` of the trapezoidal rule and
the Rayleigh scattering cross-sections there: `rayleigh[ij, 1]`, `rayleigh[ij, 2]` and `rayleigh[ij, 3]` are those of H I, He I and
H₂ (cm²). `limit` is the highest frequency of the table that they were interpolated from. [`tabulate`](@ref) computes
it.
"""
struct TableSections{R<:Real}
    table::OpacityTable{R}
    ν::Vector{Float64}
    w::Vector{Float64}
    rayleigh::Matrix{Float64}
    limit::Float64
end

Base.show(io::IO, s::TableSections) = print(io, "TableSections(", s.table, ")")

# That of H I beside an opacity table, for which RAYLEIGH of 3.02 has a coefficient and single precision of its own
const RAYLEIGH_TABLE = (degrade(5.799e-13), degrade(1.422e-6), degrade(2.78))

scatter(::Behaviour, ::Type{OpacityTable}, ν::Real, c::Real) = scatter(1, ν, c)
function scatter(::Tlusty302, ::Type{OpacityTable}, ν::Real, c::Real)
    x = (constants().LIGHT_SP / min(ν, degrade(RAYLEIGH_H_MAX)))^2
    a = RAYLEIGH_TABLE
    (a[1] + (a[2] + a[3] / x) / x) / x / x
end

"""
    tabulate(table::OpacityTable, ν = table.ν) -> TableSections

The `table` at the frequencies `ν`, [`interpolate`](@ref)d to them if they are not its own, and the scattering
cross-sections there.
"""
function tabulate(table::OpacityTable, ν::AbstractVector{<:Real} = table.ν)
    at = ν === table.ν ? table : interpolate(table, ν)
    c = constants().LIGHT
    b = behaviour()::Union{Corrected,Tlusty302,Tlusty208}
    rayleigh = zeros(length(at.ν), 3)
    for (ij, f) in enumerate(at.ν)
        rayleigh[ij, 1], rayleigh[ij, 2], rayleigh[ij, 3] =
            scatter(b, OpacityTable, f, c), scatter(2, f, c), scatter(MolecularHydrogen(), f, c)
    end
    TableSections(at, at.ν, trapezoid(at.ν), rayleigh, maximum(table.ν))
end

"""
    absorb(sections::TableSections, T, ρ, ne, neutrals; rayleigh = :analytic, rayleighHe = true,
        rayleighH2 = true) -> Continuum
    absorb!(c::Continuum, sections::TableSections, T, ρ, ne, neutrals; ...) -> c

The absorption, emission and scattering coefficients (cm⁻¹) of an opacity table for a gas of temperature `T`, density
`ρ` (g cm⁻³), electron density `ne` and the `neutrals` of its equation of state, in LTE (`OPCTAB` for the full table,
`IOPTAB < 0`). The scattering is that by electrons and, with `rayleigh = :analytic` (`IFRAYL`), Rayleigh scattering by
H I and,
with `rayleighHe` (`IRSCHE`) and `rayleighH2` (`IRSCH2`), by He I and H₂. The absorption includes the scattering. With
[`Tlusty208`](@ref) He I and H₂ do not scatter.
"""
absorb(s::TableSections, T::Real, ρ::Real, ne::Real, neutrals::Neutrals; kw...) =
    absorb!(Continuum(length(s.table.ν)), s, T, ρ, ne, neutrals; kw...)

function absorb!(c::Continuum, s::TableSections, T::Real, ρ::Real, ne::Real, neutrals::Neutrals;
                 rayleigh::Union{Nothing,Symbol} = :analytic, rayleighHe::Bool = true, rayleighH2::Bool = true)
    admit(:rayleigh, rayleigh) !== :table ||
        throw(ArgumentError("a table of Rayleigh scattering (rayleigh = :table) is not read yet"))
    (; table) = s
    n = length(table.ν)
    length(c.abso) == length(c.emis) == length(c.scat) == n ||
        throw(DimensionMismatch("one coefficient for each frequency of the table"))
    K = constants()
    b = behaviour()::Union{Corrected,Tlusty302,Tlusty208}
    hydrogen = rayleigh === :analytic ? neutrals.hydrogen : 0.0
    helium = rayleigh === :analytic && rayleighHe ? mute(b, neutrals.helium) : 0.0
    h2 = rayleigh === :analytic && rayleighH2 ? mute(b, neutrals.h2) : 0.0
    electrons = ne * K.THOMSON
    hkt, bn = K.HK / T, K.BN
    t, r = place(table.lnT, log(T)), place(table.lnρ, log(ρ))
    σ = s.rayleigh
    @inbounds for ij in 1:n
        ν = table.ν[ij]
        xkf = exp(-hkt * ν)
        κ = exp(blend(table.lnκ, t, r, ij)) * ρ
        scat = hydrogen * σ[ij, 1] + helium * σ[ij, 2] + h2 * σ[ij, 3] + electrons
        c.scat[ij] = scat
        c.abso[ij] = κ + scat
        c.emis[ij] = κ * (xkf / (1 - xkf)) * (bn * (ν * FREQUENCY_UNIT)^3)
    end
    c
end

# the opacity per gram of a table that is the background of explicit levels (ioptab > 0): its absorption and emission are
# added to theirs, and their own sources give the scattering (OPACT1)
shroud!(χ::AbstractMatrix, η::AbstractMatrix, ::Nothing, model) = nothing

function shroud!(χ::AbstractMatrix, η::AbstractMatrix, s::TableSections, model)
    (; table) = s
    axes(χ, 1) == axes(η, 1) == axes(table.lnκ, 3) ||
        throw(DimensionMismatch("one coefficient for each frequency of the table"))
    K = constants()
    spread(length(model.dm)) do id, _
        T, ρ = model.temp[id], model.dens[id]
        hkt, bn = K.HK / T, K.BN
        t, r = place(table.lnT, log(T)), place(table.lnρ, log(ρ))
        @inbounds for ij in eachindex(table.ν)
            ν = table.ν[ij]
            xkf = exp(-hkt * ν)
            κ = exp(blend(table.lnκ, t, r, ij)) * ρ
            χ[ij, id] += κ
            η[ij, id] += κ * (xkf / (1 - xkf)) * (bn * (ν * FREQUENCY_UNIT)^3)
        end
    end
end

# TLUSTY's complete linearization (OPACFD) adds the Rayleigh scattering of a table's gas (OPCTAB) to the scattering
# coefficient and not to the extinction, below the highest frequency of the table. Its formal solutions, and the
# iterations that reuse a matrix (OPACF1), add neither.
stray!(σ::AbstractMatrix, ::Behaviour, background, neutrals, model; kw...) = σ

function stray!(σ::AbstractMatrix, ::Tlusty, s::TableSections, neutrals::AbstractVector{Neutrals}, model;
                rayleigh::Union{Nothing,Symbol} = :analytic)
    admit(:rayleigh, rayleigh) === :analytic || return σ
    for id in eachindex(model.dm), ij in eachindex(s.ν)
        s.ν[ij] < s.limit && (σ[ij, id] += neutrals[id].hydrogen * s.rayleigh[ij, 1])
    end
    σ
end

# the sources of opacity besides the table, without those that the table has (CHCTAB)
withhold(::Nothing, sources) = sources
withhold(s::TableSections, sources) = merge(NamedTuple(sources),
    NamedTuple(source => false for source in s.table.included))

# a table at some of its frequencies
subset(::Nothing, points) = nothing
subset(s::TableSections, points) = TableSections(OpacityTable(s.table.lnT, s.table.lnρ, s.ν[points],
                                                              s.table.lnκ[:, :, points], s.table.included),
                                                 s.ν[points], s.w[points], s.rayleigh[points, :],
                                                 s.limit)
