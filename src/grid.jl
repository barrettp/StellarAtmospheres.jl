# The wavelengths of a spectrum with lines, after `INISET` of Synspec: points at the centers of the lines and between
# them, no farther apart than a given spacing. Synspec computes a spectrum in intervals of a few points at a time.

"""
    SpectralGrid

The wavelengths of a spectrum with lines that [`sample`](@ref) sets, ascending, in Å. It is a vector of these
wavelengths that also keeps the lines it was made for and the intervals that are computed one at a time. Adjacent
intervals share their end points.

- `λ`: vacuum wavelengths
- `intervals`: the points of each interval
- `members`: the lines of each interval, as indices into `lines`
- `lines`: the [`SelectedLine`](@ref)s
- `spacing`: the spacing that the points were set with, Å
"""
struct SpectralGrid{T<:Real} <: AbstractVector{T}
    λ::Vector{T}
    intervals::Vector{UnitRange{Int}}
    members::Vector{Vector{Int}}
    lines::Vector{SelectedLine{T}}
    spacing::T
end

Base.size(g::SpectralGrid) = size(g.λ)
Base.getindex(g::SpectralGrid, i::Int) = g.λ[i]
Base.IndexStyle(::Type{<:SpectralGrid}) = IndexLinear()

function Base.show(io::IO, g::SpectralGrid)
    print(io, "SpectralGrid(", length(g), " wavelengths, ", length(g.lines), " lines)")
end
Base.show(io::IO, ::MIME"text/plain", g::SpectralGrid) = show(io, g)

const WIDTH_SPACING = 4.3e-8                        # spacing over wavelength and the square root of the temperature
const INTERVAL_SPACING = degrade(3.0e16)            # Å⁻¹ of spacing into Hz, as INISET has it
const NEAREST_CENTER = degrade(0.14)                # of the spacing, the least distance between two points
const NEAREST_WIDTH = degrade(0.15)                 # the same in Doppler widths, after the first line of an interval
const ANGSTROM_NM = degrade(0.1)                    # nm in an Å, as INIBL0 takes the spacing

# the thermal velocity of an atom of mass 12 with the turbulent velocity vturb (km/s), cm/s
thermal(T::Real, vturb::Real) = sqrt(THERMAL_SPEED2 * T + (vturb * 1.0e5)^2)

# the spacing (nm) of the points of an interval from the wavelength `start`, in a spectrum of the middle wavelength
# `middle` (both nm): Synspec takes `spacing` (Å) to be that of the middle and scales it with the wavelength, which
# SYNSPEC 2.01 no longer does for the atomic lines (INISET), though it does for those of molecules (MOLSET)
dilate(::Behaviour, spacing::Real, start::Real, middle::Real) = spacing / 10 * start / middle
dilate(::Tlusty, spacing::Real, start::Real, middle::Real) = spacing * ANGSTROM_NM * start / middle
dilate(::Tlusty302, spacing::Real, start::Real, middle::Real) = spacing * ANGSTROM_NM

# a spacing `space` (nm) as a frequency at the wavelength `start` (nm), by which `INISET` widens the reach of a line
margin(space::Real, start::Real) = INTERVAL_SPACING / start^2 * space

"""
    sample(lines, model, (first, last); spacing, cutoff = 10, depth, vturb = 2, nfreqs = 120) -> SpectralGrid

The wavelengths (Å) from `first` to `last` for a spectrum with the `lines` that [`select`](@ref) chose for the `model`:
the centers of the lines and points between them that are no farther apart than `spacing` (Å). The default spacing
follows the thermal width of the lines at the standard `depth`.

With [`Tlusty208`](@ref) the points are set as Synspec sets them: in intervals of at most `nfreqs` points, without
points where no line reaches, and with the lines within `cutoff` (Å) of an interval. `depth`, `cutoff` and `vturb`
should be those of [`select`](@ref). Other keywords are ignored. [`Tlusty302`](@ref) sets them as SYNSPEC 2.01, which
keeps the same spacing at all wavelengths, where Synspec 54 scales it with them.
"""
function sample(lines::AbstractVector{SelectedLine{R}}, model::Model, λ::Tuple{Real,Real};
                spacing::Union{Nothing,Real} = nothing, cutoff::Real = 10.0, depth::Integer = 2 * length(model.dm) ÷ 3,
                vturb::Real = 2.0, nfreqs::Integer = 120, kw...) where {R}
    first, last = λ
    0 < first < last || throw(ArgumentError("the wavelengths must be positive and ascending"))
    1 <= depth <= length(model.dm) || throw(ArgumentError("the standard depth must be a depth point of the model"))
    nfreqs >= 5 || throw(ArgumentError("an interval needs at least five points"))
    T = model.temp[depth]
    Δλ = spacing === nothing ? WIDTH_SPACING * sqrt(T) * (first + last) / 2 : float(spacing)
    Δλ > 0 || throw(ArgumentError("the spacing must be positive"))
    tile(behaviour(), lines, float(R(first)), float(R(last)); spacing = R(Δλ), cutoff, speed = thermal(T, vturb),
          nfreqs)
end

# append the n points that divide the way from the last point of λ to the wavelength to
function subdivide!(λ::Vector, to::Real, spacing::Real)
    from = λ[end]
    n = max(floor(Int, (to - from) / spacing) + 1, 2)
    for k in 1:n-1
        push!(λ, from + (to - from) * k / n)
    end
    push!(λ, to)
end

# one interval with all the lines, and points between all their centers
function tile(::Behaviour, lines::AbstractVector{SelectedLine{R}}, first::R, last::R; spacing::R, kw...) where {R}
    λ = [first]
    for line in lines
        center = line.line.λ
        first < center < last && center - λ[end] >= NEAREST_CENTER * spacing && subdivide!(λ, center, spacing)
    end
    last - λ[end] >= NEAREST_CENTER * spacing || length(λ) == 1 ? subdivide!(λ, last, spacing) : (λ[end] = last)
    SpectralGrid{R}(λ, [eachindex(λ)], [collect(eachindex(lines))], lines, spacing)
end

# `INISET`, in its units: wavelengths in nm and frequencies in Hz. An interval starts with the lines of the one before
# that are at its start or beyond.
function tile(::Tlusty, lines::AbstractVector{SelectedLine{R}}, first::R, last::R; spacing::R, cutoff::Real,
               speed::Real, nfreqs::Integer) where {R}
    cnm = constants().LIGHT / 10
    start, stop = first / 10, last / 10
    middle = (start + stop) / 2
    least = cnm / stop                                       # the frequency at the end of the spectrum
    cut = cutoff / 10

    λ = R[first]
    intervals, members = UnitRange{Int}[], Vector{Int}[]
    before = Int[]
    ν = R[]                                                  # the frequencies of the interval
    done = false
    while !done
        begins = cnm / start
        empty!(ν)
        push!(ν, begins)
        space = dilate(behaviour(), spacing, start, middle)
        doppler = 1.0e7 / start * speed
        spaced = margin(space, start)
        apart = NEAREST_CENTER * spaced
        center = begins                                      # of the line before
        reached = begins                                     # the lowest frequency a line reaches
        chosen = Int[]
        full = exhausted = false
        again = !isempty(before)
        k = il = 0
        while true
            if again
                k += 1
                if k > length(before)
                    again, il = false, before[end] + 1
                else
                    il = before[k]
                    lines[il].ν < begins && ((again, il) = (false, k == 1 ? 1 : before[k-1] + 1))
                end
            else
                il += 1
            end
            il > length(lines) && (exhausted = true; break)
            ν₀ = lines[il].ν
            at = cnm / ν₀
            at < start - cut && continue
            full && at > cnm / ν[end] + cut && break
            extent = degrade(lines[il].reach)
            limit = reached
            reached = min(ν₀ - extent - spaced, limit)
            at < start && ν₀ - begins > extent + spaced && continue
            full && ν[end] - ν₀ > extent + spaced && continue
            push!(chosen, il)
            (full || ν₀ > begins || abs(center - ν₀) < apart) && continue

            distance = cnm * (1 / ν₀ - 1 / center)
            n = max(floor(Int, distance / space) + 1, 2)
            step = distance / n
            center = ν₀
            fraction = ν[end]
            at = cnm / fraction
            for _ in 1:n
                fraction -= step                             # a wavelength taken from a frequency: nearly nothing
                at += step
                n != 2 && fraction < limit && fraction > ν₀ + extent + spaced && continue
                if length(ν) + 2 >= nfreqs
                    full = true
                    break
                end
                push!(ν, cnm / at)
            end
            full || (apart = NEAREST_WIDTH * doppler)
        end

        # the end of the spectrum, or that of the lines
        done = ν[end] <= least || (exhausted && !full)
        if ν[end] < least
            while !isempty(ν) && ν[end] < least
                pop!(ν)
            end
            push!(ν, least)
        end
        from = length(λ)
        for i in 2:length(ν)
            push!(λ, constants().LIGHT / ν[i])
        end
        # the lines are exhausted before the end; in frequency, which is exact where the grid reaches the end
        done && ν[end] > least && subdivide!(λ, last, spacing)
        push!(intervals, from:length(λ))
        push!(members, chosen)
        before = chosen
        start = cnm / ν[end]
    end
    λ[end] = last
    SpectralGrid{R}(λ, intervals, members, lines, spacing)
end
