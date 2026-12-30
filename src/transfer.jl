# The radiative transfer equation at one frequency for a known thermal source and scattering fraction, after RTEFR1 of
# TLUSTY with its default settings: the Feautrier method (`isplin = 0`), the derivative of the Planck function at the
# lower boundary (`ibc = 3`), and the diagonal approximate lambda operator of Rybicki and Hummer (`jali = 1`).

const GAUSS_TOLERANCE = 1e-14        # change of a Gauss-Legendre node at which its Newton iteration stops

"""
    Angles(n = 3)

The angle points of the transfer equation: the `n` Gauss-Legendre points `μ` of the cosine of the polar angle on
(0, 1), in increasing order, and their weights `w`, which add up to 1 (subroutine `RTEANG` without irradiation).
Both are static vectors, so that the transfer equation is solved without allocating.
"""
struct Angles{N,T<:Real}
    μ::SVector{N,T}
    w::SVector{N,T}
end

Angles(n::Integer = 3) = Angles(Val(Int(n)))

function Angles(::Val{N}) where {N}
    N >= 1 || throw(ArgumentError("the number of angle points must be positive"))
    μ, w = MVector{N,Float64}(undef), MVector{N,Float64}(undef)
    for i in 1:N
        x = cos(π * (i - 0.25) / (N + 0.5))         # first guess of the node i of the Legendre polynomial on (-1, 1)
        slope = 0.0
        while true
            p, q = x, 1.0                           # the Legendre polynomials of degrees k and k - 1
            for k in 2:N
                p, q = ((2k - 1) * x * p - (k - 1) * q) / k, p
            end
            slope = N * (x * p - q) / (x * x - 1)
            step = p / slope
            x -= step
            abs(step) <= GAUSS_TOLERANCE && break
        end
        μ[i] = (1 - x) / 2
        w[i] = 1 / ((1 - x * x) * slope^2)
    end
    Angles(SVector(μ), SVector(w))
end

Base.length(::Angles{N}) where {N} = N

"""
    FormalSolver

The method that solves the transfer equation: [`Feautrier`](@ref).
"""
abstract type FormalSolver end

"""
    Feautrier()

The second-order Feautrier method (`isplin = 0` of TLUSTY, its default).
"""
struct Feautrier <: FormalSolver end

"""
    Radiation

The radiation field of the transfer equation. For one frequency `J`, `fK` and `Λ` are vectors over the depth points
and `fH`, `fHlower` and `H` numbers; for a frequency grid the first are matrices (frequency, depth) and the others
vectors.

- `J`: mean intensity (`RAD1`), erg cm⁻² s⁻¹ Hz⁻¹ sr⁻¹
- `fK`: Eddington factor K/J (`FAK1`)
- `Λ`: diagonal of the approximate lambda operator, the change of `J` with the source function of the same depth
  (`ALI1`)
- `fH`, `fHlower`: the factors H/J at the surface and at the lower boundary (`FH`, `FHD`)
- `H`: Eddington flux at the surface (`FLUX`)
- `q₀`: flux weight of the radiation that leaves above the first point, H = fH J₁ - q₀ S₁ (`Q0`)
- `u₀`: the change of `q₀` with the optical depth above the first point (`U0`)
"""
struct Radiation{A<:AbstractArray,B}
    J::A
    fK::A
    Λ::A
    fH::B
    fHlower::B
    H::B
    q₀::B
    u₀::B
end

Base.show(io::IO, r::Radiation{<:AbstractVector}) = print(io, "Radiation(", length(r.J), " depths)")
Base.show(io::IO, r::Radiation{<:AbstractMatrix}) =
    print(io, "Radiation(", size(r.J, 1), " frequencies at ", size(r.J, 2), " depths)")

# the Planck function at frequency ν (Hz) and temperature T, as the lower boundary condition has it
function planck(ν::Real, T::Real)
    K = constants()
    ν15 = ν * FREQUENCY_UNIT
    K.BN * ν15 * ν15 * ν15 / (exp(K.HK * ν / T) - 1)
end

# the derivative of the Planck function with respect to the temperature
function differentiate(::typeof(planck), ν::Real, T::Real)
    K = constants()
    planck(ν, T) / (1 - exp(-K.HK * ν / T)) * K.HK * ν / T^2
end

"""
What closes the transfer equation at the two ends of the depth grid: [`Semiinfinite`](@ref) for a stellar atmosphere,
[`Midplane`](@ref) for a disk.
"""
abstract type Boundary end

"""
    Semiinfinite(overlayer = true)

A stellar atmosphere: at the last point the intensity is that of the diffusion approximation. With `overlayer` the
optical depth above the first point is that of the column above it, and without it nothing lies above, as TLUSTY 3.02
has it.
"""
struct Semiinfinite <: Boundary
    overlayer::Bool
end
Semiinfinite() = Semiinfinite(true)

"""
    Midplane()

One side of a disk, from its surface to its central plane: nothing lies above the first point, and the radiation field is
symmetric about the last one.
"""
struct Midplane <: Boundary end

# the boundary of the model of an object
bound(::Star; overlayer::Bool = overlays(behaviour()), kw...) = Semiinfinite(overlayer)

# 3.02 takes its new default IUBC = -1, which leaves out what lies above the first point
overlays(::Behaviour) = true
overlays(::Tlusty302) = false

# Whether the second solution keeps the scattering in its matrix, as in 3.02 whatever `ILMCOR` = 3 says, so that the
# approximate lambda operator includes it and the source derivatives are those of the whole source function
couples(::Behaviour) = false
couples(::Tlusty302) = true

function bound(::Disk; zsymmetry::Integer = 9, kw...)
    zsymmetry >= 0 || throw(ArgumentError("disks without symmetry about the central plane (ifz0 < 0) are not implemented"))
    Midplane()
end

# whether there is matter above the first point
covered(boundary::Semiinfinite) = boundary.overlayer
covered(::Midplane) = false

# the optical depth above the first point, in the vertical direction
overlying(boundary::Boundary, κ, m) = covered(boundary) ? κ * m / 2 : zero(κ * m)

# The last equations of the Feautrier system, B u = v, for the intensities u at the angles, coupled to the depth above,
# where u[i] = v[i] + D[i] u[i+1] with a = μ/Δτ
function terminate(::Semiinfinite, angles::Angles, D::SMatrix, u::SVector, S, ε, Δτ, Bν, ∂B)
    a = angles.μ ./ Δτ                              # the diffusion approximation
    b = 1 ./ (2 .* a)
    B = (-ε .* angles.w') .* b .- a .* D
    B + Diagonal(a .+ b .+ 1), b .* S .+ Bν .+ angles.μ .* ∂B .+ a .* u
end

function terminate(::Midplane, angles::Angles, D::SMatrix, u::SVector, S, ε, Δτ, Bν, ∂B)
    a = angles.μ ./ Δτ                              # no flux through the central plane, to second order in Δτ
    b = 1 ./ (2 .* a)
    B = (-ε .* angles.w') .* b .- a .* D
    B + Diagonal(a .+ b), b .* S .+ a .* u
end

# the last row of the system for the mean intensity, (a, b, s), with h = 1/Δτ and the Eddington factors
function terminate(::Semiinfinite, h, fKabove, fK, fH, s, Bν, ∂B)
    2h^2 * fKabove, 1 + 2h * fH + 2h^2 * fK, s + h * (Bν + 2 * ∂B / 3)
end

terminate(::Midplane, h, fKabove, fK, fH, s, Bν, ∂B) = 2h^2 * fKabove, 1 + 2h^2 * fK, s

"""
    solve(Feautrier(), angles, ν, m, T, ρ, χ, η, σ; boundary = Semiinfinite()) -> Radiation

The radiation field at frequency `ν` (subroutine `RTEFR1`) of an atmosphere with column masses `m`, temperatures `T`
and densities `ρ` at its depth points, from the surface down, with the extinction `χ` (absorption less stimulated
emission plus scattering), the thermal emissivity `η` and the scattering coefficient `σ`, per cm³. No radiation falls
on the surface. With `boundary = Semiinfinite()` the intensity at the bottom is that of the diffusion approximation;
with [`Midplane`](@ref) the last point is the central plane of a disk.

A first solution for the intensities at each of the `angles` gives the Eddington factors. A second one, for the mean
intensity with these factors, has the scattered part of the first mean intensity in its source function (`λcorrection =
:scattering`),
and gives the approximate lambda operator. With [`Tlusty302`](@ref) the second solution keeps the scattering in its
matrix instead.
"""
function solve(::Feautrier, angles::Angles, ν::Real, m::AbstractVector, T::AbstractVector, ρ::AbstractVector,
               χ::AbstractVector, η::AbstractVector, σ::AbstractVector; boundary::Boundary = Semiinfinite())
    nd = length(m)
    nd >= 3 || throw(ArgumentError("the transfer equation needs at least three depth points"))
    all(v -> length(v) == nd, (T, ρ, χ, η, σ)) || throw(DimensionMismatch("all depth columns must have $nd points"))
    R = float(promote_type(eltype(χ), eltype(η), eltype(σ), eltype(m), eltype(T), eltype(ρ)))
    r = march(Val(nd), R, angles, ν, m, T, ρ, χ, η, σ, boundary)
    Radiation(Vector(r.J), Vector(r.fK), Vector(r.Λ), r.fH, r.fHlower, r.H, r.q₀, r.u₀)
end

# the depth columns as static vectors, whose length the compiler then knows
function march(::Val{ND}, ::Type{R}, angles::Angles, ν, m, T, ρ, χ, η, σ, boundary::Boundary) where {ND,R}
    column(x) = SVector{ND,R}(x)
    march(angles, ν, column(m), column(T), column(ρ), column(χ), column(η), column(σ), boundary)
end

# The solution at one frequency, without allocating: J, fK and Λ, static vectors over the depths, and fH, fHlower, H,
# q₀ and u₀
function march(angles::Angles{N}, ν::Real, m::SVector{ND,R}, T::SVector{ND,R}, ρ::SVector{ND,R}, χ::SVector{ND,R},
               η::SVector{ND,R}, σ::SVector{ND,R}, boundary::Boundary) where {N,ND,R}
    μ, w = angles.μ, angles.w
    S = η ./ χ                                                        # thermal source function
    ε = σ ./ χ                                                        # scattering fraction
    κ = χ ./ ρ                                                        # extinction per gram
    Δτ = MVector{ND,R}(undef)                                         # to the depth below; the last is not used
    for i in 1:ND-1
        Δτ[i] = (m[i+1] - m[i]) / 2 * (κ[i+1] + κ[i])
    end
    τ₀ = overlying(boundary, κ[1], m[1])                              # optical depth above the first point
    Bν = planck(ν, T[ND])
    ∂B = (Bν - planck(ν, T[ND-1])) / Δτ[ND-1]

    # first solution: the Feautrier intensities u of all angles, by block elimination from the surface down
    unit = one(SMatrix{N,N,R})
    D = MVector{ND,typeof(unit)}(undef)         # u[i] = v[i] + D[i] u[i+1]
    u = MVector{ND,SVector{N,R}}(undef)         # v, and u after the back substitution
    half = Δτ[1] / 2
    P = 1 .- exp.(-τ₀ ./ μ)
    q₀ = sum(P .* μ .* w)                       # flux weight of the radiation that leaves above the first point
    u₀ = covered(boundary) ? sum((1 .- P) .* w) : zero(q₀)      # TLUSTY's U0 is 0 with nothing above
    c = half ./ μ .+ P
    B = (-ε[1] .* w') .* c .+ zero(unit) + Diagonal(μ ./ Δτ[1] .+ 1 .+ half ./ μ)
    F = lu(B)
    D[1] = F \ ((μ ./ Δτ[1]) .* unit)
    u[1] = F \ (c .* S[1])
    for id in 2:ND-1
        Δ = 2 / (Δτ[id-1] + Δτ[id])
        α, γ = Δ / Δτ[id-1], Δ / Δτ[id]
        μα = μ .^ 2 .* α
        B = (-ε[id] .* w') .- μα .* D[id-1] + Diagonal(μ .^ 2 .* (α + γ) .+ 1)
        F = lu(B)
        D[id] = F \ ((μ .^ 2 .* γ) .* unit)
        u[id] = F \ (S[id] .+ μα .* u[id-1])
    end
    B, v = terminate(boundary, angles, D[ND-1], u[ND-1], S[ND], ε[ND], Δτ[ND-1], Bν, ∂B)
    u[ND] = lu(B) \ v
    for id in ND-1:-1:1
        u[id] += D[id] * u[id+1]
    end

    J̃, fK = MVector{ND,R}(undef), MVector{ND,R}(undef)
    for id in 1:ND
        J̃[id] = sum(w .* u[id])
        fK[id] = sum(w .* μ .^ 2 .* u[id]) / J̃[id]
    end
    fH = sum(w .* μ .* u[1]) / J̃[1]
    fHlower = sum(w .* μ .* u[ND]) / J̃[ND]

    # second solution: the mean intensity with these Eddington factors, a tridiagonal system
    # -a[i] J[i-1] + b[i] J[i] - c[i] J[i+1] = s[i]
    coupled = couples(behaviour())
    source = coupled ? S : S .+ ε .* SVector(J̃)
    a, b, c′, s = MVector{ND,R}(undef), MVector{ND,R}(undef), MVector{ND,R}(undef), MVector{ND,R}(source)
    a[1] = 0
    c′[ND] = 0
    norm = 1 / (half + q₀)
    b[1] = (fK[1] / Δτ[1] + fH + half) * norm
    c′[1] = fK[2] / Δτ[1] * norm
    for id in 2:ND-1
        Δ = 2 / (Δτ[id] + Δτ[id-1])
        α, γ = Δ / Δτ[id-1], Δ / Δτ[id]
        a[id] = α * fK[id-1]
        c′[id] = γ * fK[id+1]
        b[id] = (α + γ) * fK[id] + 1
    end
    a[ND], b[ND], s[ND] = terminate(boundary, 1 / Δτ[ND-1], fK[ND-1], fK[ND], fHlower, s[ND], Bν, ∂B)
    if coupled
        for id in 1:ND
            b[id] -= ε[id]
        end
    end

    d, J, z = MVector{ND,R}(undef), MVector{ND,R}(undef), MVector{ND,R}(undef)   # J[i] = J′[i] + d[i] J[i+1]
    z[1] = 1 / b[1]                             # z the inverse pivots
    d[1] = c′[1] * z[1]
    J[1] = s[1] * z[1]
    for id in 2:ND
        z[id] = 1 / (b[id] - a[id] * d[id-1])
        d[id] = c′[id] * z[id]
        J[id] = (s[id] + a[id] * J[id-1]) * z[id]
    end
    # back substitution, and the diagonal of the inverse from the elimination from the bottom up, e
    Λ = MVector{ND,R}(undef)
    e = a[ND] / b[ND]
    Λ[ND] = coupled ? 1 / (1 - e * d[ND-1]) : z[ND]   # 3.02 leaves out 1/b[ND]
    for id in ND-1:-1:1
        J[id] += d[id] * J[id+1]
        Λ[id] = z[id] / (1 - d[id] * e)
        e = a[id] / (b[id] - c′[id] * e)
    end
    H = fH * J[1] - (coupled ? S[1] + ε[1] * J[1] : source[1]) * q₀
    (; J = SVector(J), fK = SVector(fK), Λ = SVector(Λ), fH, fHlower, H, q₀, u₀)
end

"""
    solve(Feautrier(), angles, ν::AbstractVector, m, T, ρ, χ, η, σ) -> Radiation

The radiation field at the frequencies `ν`, for matrices (frequency, depth) `χ`, `η` and `σ`.
"""
function solve(::Feautrier, angles::Angles, ν::AbstractVector, m::AbstractVector, T::AbstractVector,
               ρ::AbstractVector, χ::AbstractMatrix, η::AbstractMatrix, σ::AbstractMatrix;
               boundary::Boundary = Semiinfinite())
    nν, nd = length(ν), length(m)
    nd >= 3 || throw(ArgumentError("the transfer equation needs at least three depth points"))
    length(T) == length(ρ) == nd || throw(DimensionMismatch("all depth columns must have $nd points"))
    size(χ) == size(η) == size(σ) == (nν, nd) || throw(DimensionMismatch("expected $nν frequencies at $nd depths"))
    J, fK, Λ = zeros(nν, nd), zeros(nν, nd), zeros(nν, nd)
    r = Radiation(J, fK, Λ, zeros(nν), zeros(nν), zeros(nν), zeros(nν), zeros(nν))
    R = float(promote_type(eltype(χ), eltype(η), eltype(σ), eltype(m), eltype(T), eltype(ρ)))
    march!(r, Val(nd), R, angles, ν, m, T, ρ, χ, η, σ, boundary)
end

const STRIDE = 64                   # number of frequencies that a task solves at a time

# fill the radiation field at all frequencies
function march!(r::Radiation, ::Val{ND}, ::Type{R}, angles::Angles, ν, m, T, ρ, χ, η, σ,
                boundary::Boundary) where {ND,R}
    mₛ, Tₛ, ρₛ = SVector{ND,R}(m), SVector{ND,R}(T), SVector{ND,R}(ρ)
    strides = collect(Iterators.partition(eachindex(ν), STRIDE))
    spread(length(strides)) do k, _
        march!(r, strides[k], angles, ν, mₛ, Tₛ, ρₛ, χ, η, σ, boundary)
    end
    r
end

# fill the radiation field at the frequencies `points`
function march!(r::Radiation, points::AbstractUnitRange{<:Integer}, angles::Angles, ν, m::SVector{ND,R},
                T::SVector{ND,R}, ρ::SVector{ND,R}, χ, η, σ, boundary::Boundary) where {ND,R}
    row(x, ij) = SVector(ntuple(id -> R(x[ij, id]), Val(ND)))
    for ij in points
        f = march(angles, ν[ij], m, T, ρ, row(χ, ij), row(η, ij), row(σ, ij), boundary)
        for id in 1:ND
            r.J[ij, id], r.fK[ij, id], r.Λ[ij, id] = f.J[id], f.fK[id], f.Λ[id]
        end
        r.fH[ij], r.fHlower[ij], r.H[ij], r.q₀[ij], r.u₀[ij] = f.fH, f.fHlower, f.H, f.q₀, f.u₀
    end
    r
end

# the settings of the formal solution for which only one value is implemented
function restrict(spec::Spec; scheme, lowerbc, λcorrection, ali, Trad)
    scheme === :feautrier || throw(ArgumentError("only the Feautrier method (scheme = :feautrier) is implemented"))
    lowerbc in (:firstorder, :secondorder, :exact) ||
        throw(ArgumentError("lower boundary condition lowerbc = :$lowerbc is not implemented"))
    λcorrection === :scattering || throw(ArgumentError("Λ* correction λcorrection = :$λcorrection is not implemented"))
    ali === :diagonal || throw(ArgumentError("only the diagonal approximate lambda operator (ali = :diagonal) is implemented"))
    Trad == 0 || throw(ArgumentError("external irradiation (trad ≠ 0) is not implemented"))
end

# the keywords of `absorb` for the model of `spec`
function choose(spec::Spec; bergfc, ifmoff, hminus, heminus, rayleighH, rayleighHe, h2plus)
    hasanion(spec) && (hminus = false)             # an explicit H⁻ ion switches off the additional H⁻ opacity (INITIA)
    (; ffedge = ifmoff, bergfc, irsct = rayleighH, irsche = rayleighHe, iophmi = hminus, iophem = heminus,
     ioph2p = foresee(behaviour(), spec.object) <= 15000 && h2plus)
end

"""
    solve(Feautrier(), spec, atoms, model, freq) -> Radiation

The radiation field of the `model` at all the frequencies of `freq`, from the continuum and line opacity of its populations.
The line profiles are computed from the model unless `profiles`, a [`LineProfiles`](@ref), gives them.
The matrices `J`, `fK` and `Λ` have a row for each frequency and a column for each depth point.

The keywords are those of `NSTPAR`, by their Julia names ([`KEYWORDS`](@ref)): `nμ`, `scheme`, `lowerbc`,
`λcorrection`, `ali`, `Trad`, `bergfc`, `ifmoff`, `hminus`, `heminus`, `rayleighH`, `rayleighHe`, `h2plus`, `bfinterp` and
those of [`tabulate`](@ref) for the line profiles. Other keywords are ignored. Only the values of TLUSTY's formal
solution by default are implemented: `scheme = :feautrier`,
`lowerbc` `:firstorder`, `:secondorder` or `:exact`, `λcorrection = :scattering`, a diagonal operator (`ali =
:diagonal`) and no external radiation (`Trad = 0`).
"""
function solve(method::Feautrier, spec::Spec, atoms::Atoms, model::Model, freq::Frequencies; bfinterp::Bool = true,
               profiles::Union{Nothing,LineProfiles} = nothing, kw...)
    profiles = supply(profiles, spec, atoms, model, freq; kw...)
    first(trace(method, spec, atoms, tabulate(atoms, freq; bfinterp, ξ = get(kw, :ξ, 0.0)), model; profiles, kw...))
end

# the line profiles that a solution needs: those given, or else those of the model if the grid has lines
supply(profiles::LineProfiles, spec::Spec, atoms::Atoms, model::Model, freq::Frequencies; kw...) = profiles

supply(::Nothing, spec::Spec, atoms::Atoms, model::Model, ::TableSections; kw...) = nothing

function supply(::Nothing, spec::Spec, atoms::Atoms, model::Model, freq::Frequencies;
                abund::Union{Nothing,Abundances} = nothing, kw...)
    any(!isempty, freq.span) || return nothing
    composed = abund === nothing ? compose(spec; kw..., nd = length(model.dm)) : abund
    tabulate(spec, atoms, composed, model, freq; kw...)
end

# The sources of the opacity of a model, with those of cool gas if its `abund`ances have molecules, and the neutrals that
# these take at each depth (nothing without molecules).
supplement(::Nothing, spec::Spec, atoms::Atoms, model::Model, sources; rybicki::Union{Nothing,Symbol} = nothing,
    kw...) = sources, nothing

function supplement(abund::Abundances, spec::Spec, atoms::Atoms, model::Model,
    sources; rybicki::Union{Nothing,Symbol} = nothing, kw...)
    abund.molecules || return sources, nothing
    composition = react!(Composition(abund; conserve = conserves(behaviour(), rybicki)), atoms, model)
    supplement(composition, spec, atoms, model, sources; kw...)
end

# a composition that is held is taken as it is, whatever the model
function supplement(c::Composition, spec::Spec, atoms::Atoms, model::Model,
    sources; rybicki::Union{Nothing,Symbol} = nothing, kw...)
    c.abund.molecules || return sources, nothing
    (; sources..., enable(spec.object; kw..., induced = c.abund.induced)...), c.neutrals
end

# The extinction, emission and scattering of a model at the frequencies of `table`, per cm, with the sources of the
# keywords.
function opacify(spec::Spec, atoms::Atoms, table::CrossSections, model::Model; scheme::Symbol = :feautrier,
                 lowerbc::Symbol = :exact, λcorrection::Union{Nothing,Symbol} = :scattering,
                 ali::Union{Nothing,Symbol} = :diagonal, Trad::Real = 0.0,
                 bergfc::Real = 1.0, ifmoff::Bool = false, hminus::Bool = true, heminus::Bool = true,
                 rayleighH::Bool = true, rayleighHe::Bool = true, h2plus::Bool = true,
                 profiles::Union{Nothing,LineProfiles} = nothing, abund::Union{Nothing,Abundances} = nothing,
                 rybicki::Union{Nothing,Symbol} = nothing, composition::Union{Nothing,Composition} = nothing, kw...)
    restrict(spec; scheme, lowerbc, λcorrection, ali, Trad)
    sources = choose(spec; bergfc, ifmoff, hminus, heminus, rayleighH, rayleighHe, h2plus)
    gas = composition === nothing ? abund : composition
    sources, neutrals = supplement(gas, spec, atoms, model, sources; rybicki, kw...)

    iron = spec.lte || profiles === nothing ? nothing : profiles.iron
    opacify(atoms, table, model; profiles, iron, neutrals, sources...)
end

# the radiation field of a model at the frequencies of `table`, and the extinction that it was solved with
function trace(method::Feautrier, spec::Spec, atoms::Atoms, table::CrossSections, model::Model; nμ::Integer = 3, kw...)
    χ, η, σ = opacify(spec, atoms, table, model; kw...)
    boundary = bound(spec.object; kw...)
    solve(method, Angles(nμ), table.ν, model.dm, model.temp, model.dens, χ, η, σ; boundary), χ
end

# the extinction, thermal emissivity and scattering coefficient of a model, matrices (frequency, depth)
function opacify(atoms::Atoms, table::CrossSections, model::Model; bergfc::Real = 1.0,
                 profiles::Union{Nothing,LineProfiles} = nothing, iron = nothing,
                 neutrals::Union{Nothing,AbstractVector{Neutrals}} = nothing, program::Type{<:Program} = Structure,
                 protons::Union{Nothing,Real} = nothing, sources...)
    nν, nd = length(table.ν), length(model.dm)
    χ, η, σ = zeros(nν, nd), zeros(nν, nd), zeros(nν, nd)
    thomson = constants().THOMSON
    buffers = [Continuum(nν) for _ in 1:recruit(nd)]
    spread(nd, length(buffers)) do id, worker
        c = buffers[worker]
        ne = model.elec[id]
        layer = condense(atoms, table, model, id; bergfc, profiles, iron, program, protons)
        sweep!(c, nothing, atoms, table, layer, 1:nν; bergfc,
               neutrals = neutrals === nothing ? Neutrals() : neutrals[id], withhold(table.background, sources)...)
        # OPACF0 has only Thomson scattering in the extinction; the transfer equation needs all scattering (OPACF1)
        χ[:, id] .= c.abso .+ (c.scat .- ne * thomson)
        η[:, id] .= c.emis
        σ[:, id] .= c.scat
    end
    shroud!(χ, η, table.background, model)
    χ, η, σ
end

# what the sweep over the frequencies takes at the depth `id` of a model, whose levels are occupied as in LTE
function condense(atoms::Atoms, table::CrossSections, model::Model, id::Integer; bergfc::Real = 1.0,
                  program::Type{<:Program} = Structure,
                  profiles::Union{Nothing,LineProfiles} = nothing, iron = nothing, protons = nothing)
    T, ne = model.temp[id], model.elec[id]
    wop, wn = weigh(atoms, ne, T; bergfc, iron, depth = id, program, perturbers = perturb(program, atoms, model, id))
    sbf, _, g = balance(atoms, ne, T, wn)
    condense(atoms, table, T, ne, view(model.popul, :, id), wop, wn, g, sbf;
             lines = profiles === nothing ? nothing : view(profiles, id),
             protons = protons === nothing ? protonate(behaviour(), atoms, model, id) : protons)
end
