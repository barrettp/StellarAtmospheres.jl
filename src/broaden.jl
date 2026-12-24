# The broadening of a spectrum by the rotation of a star, by its macroturbulence and by an instrument, after `rotin` of
# Synspec: a convolution with the kernel of each, by the trapezoidal rule, of the spectrum taken as linear between its
# points and as constant beyond them.

const ROTIN_LIGHT = degrade(2.997925e5)     # speed of light, km/s
const ROUGH_LIGHT = 3.0e5                   # as rotin takes it for the steps and the points of the kernels
const QUARTER_TURN = degrade(1.5707964)     # π/2
const GAUSSIAN_WIDTH = degrade(0.60056)     # d of exp(-(x/d)²) over its full width at half maximum
const GAUSSIAN_REACH = 3.0                  # full widths at half maximum to which the Gaussian is taken
const KERNEL_SPAN = 10.0                    # Å over which one kernel serves
const LEAST_POINTS = 10                     # from the center of a kernel to its end
const MACRO_POINTS = 20
const INSTRUMENT_POINTS = 1.8e6             # bounds the points of the instrument's kernel of a rotating star
const FINEST_ROTATION = 20.0                # widths of the instrument per rotational width that rotin takes at least
# the radial-tangential macroturbulence of Gray, at equal steps up to twice its velocity
const MACRO_PROFILE = degrade.((1.128, 0.939, 0.773, 0.628, 0.504, 0.399, 0.312, 0.240, 0.182, 0.133, 0.101, 0.070,
                                0.052, 0.037, 0.024, 0.017, 0.012, 0.010, 0.009, 0.007, 0.006))

# A broadening kernel, symmetric about its center; its length is the number of intervals from the center to its end
abstract type Kernel end

struct Rotation{R<:Real} <: Kernel
    vsini::R                    # km/s
    limb::R                     # coefficient of the linear limb darkening
    points::Int
end

struct Macroturbulence{R<:Real} <: Kernel
    vmac::R                     # km/s
end

struct Instrument{R<:Real} <: Kernel
    fwhm::R                     # Å
    points::Int
end

Base.length(k::Union{Rotation,Instrument}) = k.points
Base.length(::Macroturbulence) = MACRO_POINTS

# how far, in Å, the kernel at the wavelength λ reaches from its center
reach(k::Rotation, λ::Real) = λ * k.vsini / ROTIN_LIGHT
reach(k::Macroturbulence, λ::Real) = 2 * λ * k.vmac / ROTIN_LIGHT
reach(k::Instrument, λ::Real) = GAUSSIAN_REACH * k.fwhm

# the kernel, not normalized, at its point j, the distance x from the center of a kernel that reaches w
function weigh(k::Rotation, x::Real, w::Real, j::Integer)
    t = abs(1 - (x / w)^2)
    2 * (1 - k.limb) * sqrt(t) + QUARTER_TURN * k.limb * t
end
weigh(k::Macroturbulence, x::Real, w::Real, j::Integer) = MACRO_PROFILE[j]
weigh(k::Instrument, x::Real, w::Real, j::Integer) = exp(-(x / (GAUSSIAN_WIDTH * k.fwhm))^2)

# the reach that rotin takes at the far end of a wide spectrum, whose first is w
extend(k::Kernel, w::Real, λ::Real) = w
extend(k::Rotation, w::Real, λ::Real) = reach(k, λ)

# the weights of the trapezoidal rule for the kernel at the wavelength λ, from its center outwards, into G; returns the
# step between them
function weigh!(G::AbstractVector, k::Kernel, λ::Real)
    n, w = length(k), reach(k, λ)
    Δ = w / n
    for j in 1:n+1
        G[j] = weigh(k, (j - 1) * Δ, w, j)
    end
    G ./= 2 * sum(view(G, 2:n)) + G[1] + G[n+1]
    G[1] /= 2
    G[n+1] /= 2
    Δ
end

# the points of `at` that are convolved; the others take the value at the end that they are beyond
limit(::Behaviour, at, low::Real, high::Real, far::Integer) = eachindex(at)
# rotin leaves the first point, and the last unless another is within the kernel's reach of the end
function limit(::Tlusty208, at, low::Real, high::Real, far::Integer)
    beyond = searchsortedfirst(at, high)
    searchsortedlast(at, low)+1:(far < beyond ? beyond : beyond - 1)
end

# The spectrum `H` at the wavelengths `λ` convolved with the kernel, at the ascending wavelengths `at`. A spectrum wider
# than `KERNEL_SPAN` takes a new kernel every so many points, but not within the kernel's reach of its ends.
function convolve(kernel::Kernel, λ::AbstractVector{<:Real}, H::AbstractVector{<:Real}, at::AbstractVector{<:Real})
    n = length(kernel)
    G = Vector{Float64}(undef, n + 1)
    low, high = first(λ), last(λ)
    span = last(at) - first(at)
    wide = span > KERNEL_SPAN
    start = wide ? first(at) : (first(at) + last(at)) / 2
    Δ = weigh!(G, kernel, start)
    w = reach(kernel, start)
    parts = wide ? floor(Int, span / KERNEL_SPAN) + 1 : 0
    every = wide ? length(at) ÷ parts : 0
    near = max(searchsortedlast(at, low + w), 1)
    far = searchsortedfirst(at, high - (wide ? extend(kernel, w, last(at)) : w))
    inner = limit(behaviour(), at, low, high, far)
    out = Vector{float(eltype(H))}(undef, length(at))
    for (i, y) in enumerate(at)
        if i ∉ inner
            out[i] = y <= low ? first(H) : last(H)
            continue
        end
        if near < i < far && every > 0 && (i - 1) % every == 0 && 1 <= (i - 1) ÷ every <= parts
            Δ = weigh!(G, kernel, y)
        end
        total = 0.0
        for j in 1:n+1
            a = (j - 1) * Δ
            total += G[j] * (interpolate(clamp(y + a, low, high), λ, H) + interpolate(clamp(y - a, low, high), λ, H))
        end
        out[i] = total
    end
    out
end

# the wavelengths of a convolution: those from `limits` in steps of `spacing`, by default of `step`, or those of the
# input
space(::Nothing, step::Real, limits, λ) = space(step, step, limits, λ)
function space(spacing::Real, step::Real, (first, last), λ)
    spacing > 0 || throw(ArgumentError("the spacing must be positive"))
    [first + spacing * (i - 1) for i in 1:floor(Int, (last - first) / spacing)+1]
end
function space(spacing::Symbol, step::Real, limits, λ)
    spacing === :input || throw(ArgumentError("the spacing is a width in Å or :input, not :$spacing"))
    λ
end

# the rotation that is computed for `vsini`: rotin takes at least the width that the instrument hardly resolves
raise(::Behaviour, vsini::Real, fwhm::Real, λ::Real) = vsini
raise(::Tlusty208, vsini::Real, fwhm::Real, λ::Real) = max(vsini, fwhm / FINEST_ROTATION * ROUGH_LIGHT / λ)

"""
    broaden(spectrum; vsini = 0, vmac = 0, fwhm = 0, continuum = nothing) -> Spectrum

The `spectrum` broadened by the rotation of the star with the projected velocity `vsini` (km/s), by radial-tangential
macroturbulence of `vmac` km/s and by an instrument with a Gaussian profile of full width at half maximum `fwhm` (Å), in
that order, as `rotin` of Synspec does. With the `continuum` spectrum, the result is relative to it.

The keywords `limb` (coefficient of the linear limb darkening, 0.6), `detail` (the distance in Å over which the input
varies, 0.01, which sets the number of points of the kernels), `limits` (the wavelengths between which the spectrum is
taken, by default all of it) and `spacing` set the rest. The wavelengths of the result are `spacing` Å apart from the
first of `limits`, by default a fifth of the rotational width or a tenth of `fwhm`, but not closer than `detail`; with
`spacing = :input` they are those of the input. With [`Tlusty208`](@ref) the rotation is at least a twentieth of
`fwhm`, and points at the ends of the spectrum may keep its value there, as with `rotin`.
"""
function broaden(s::Spectrum; vsini::Real = 0, vmac::Real = 0, fwhm::Real = 0,
                 limb::Real = store(behaviour(), 0.6), detail::Real = 0.01,
                 spacing::Union{Nothing,Real,Symbol} = nothing, limits::Tuple{Real,Real} = (first(s.λ), last(s.λ)),
                 continuum::Union{Nothing,Spectrum} = nothing)
    min(vsini, vmac, fwhm) >= 0 || throw(ArgumentError("velocities and widths must not be negative"))
    detail > 0 || throw(ArgumentError("the detail of the spectrum must be positive"))
    inside = findall(λ -> limits[1] <= λ <= limits[2], s.λ)
    isempty(inside) && throw(ArgumentError("no wavelength of the spectrum is within the limits"))
    λ = s.λ[inside]
    H = s.H[inside]
    continuum === nothing || (H = H ./ [interpolate(x, continuum.λ, continuum.H) for x in λ])

    middle = (limits[1] + limits[2]) / 2
    vrot = raise(behaviour(), vsini, fwhm, middle)
    step = max(middle * vrot / ROUGH_LIGHT / 5, detail)
    center = (first(λ) + last(λ)) / 2
    if vrot > 0
        points = max(floor(Int, center * vrot / ROUGH_LIGHT / detail), LEAST_POINTS)
        at = space(spacing, step, limits, λ)
        λ, H = at, convolve(Rotation(float(vrot), float(limb), points), λ, H, at)
    end
    vmac > 0 && (H = convolve(Macroturbulence(float(vmac)), λ, H, λ))
    if fwhm > 0
        fine = 6 * fwhm / detail
        vrot > 0 && (fine = min(INSTRUMENT_POINTS * fwhm / vrot / center, fine))
        at = space(spacing, max(fwhm / 10, detail, step), limits, λ)
        λ, H = at, convolve(Instrument(float(fwhm), max(floor(Int, fine), LEAST_POINTS)), λ, H, at)
    end
    T = promote_type(eltype(λ), eltype(H))
    Spectrum(convert(Vector{T}, λ), convert(Vector{T}, H))
end
