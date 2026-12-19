# The radiative transfer equation at one frequency for a known thermal source and scattering fraction, after RTEFR1 of
# TLUSTY with its default settings: the Feautrier method (`isplin = 0`), the derivative of the Planck function at the
# lower boundary (`ibc = 3`), and the diagonal approximate lambda operator of Rybicki and Hummer (`jali = 1`).

const GAUSS_TOLERANCE = 1e-14        # change of a Gauss-Legendre node at which its Newton iteration stops

"""
    Angles(n = 3)

The angle points of the transfer equation: the `n` Gauss-Legendre points `μ` of the cosine of the polar angle on
(0, 1), in increasing order, and their weights `w`, which add up to 1 (subroutine `RTEANG` without irradiation).
"""
struct Angles{T<:Real}
    μ::Vector{T}
    w::Vector{T}
end

function Angles(n::Integer = 3)
    n >= 1 || throw(ArgumentError("the number of angle points must be positive"))
    μ, w = zeros(n), zeros(n)
    for i in 1:n
        x = cos(π * (i - 0.25) / (n + 0.5))         # first guess of the node i of the Legendre polynomial on (-1, 1)
        slope = 0.0
        while true
            p, q = x, 1.0                           # the Legendre polynomials of degrees k and k - 1
            for k in 2:n
                p, q = ((2k - 1) * x * p - (k - 1) * q) / k, p
            end
            slope = n * (x * p - q) / (x * x - 1)
            step = p / slope
            x -= step
            abs(step) <= GAUSS_TOLERANCE && break
        end
        μ[i] = (1 - x) / 2
        w[i] = 1 / ((1 - x * x) * slope^2)
    end
    Angles(μ, w)
end

Base.length(a::Angles) = length(a.μ)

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
"""
struct Radiation{A<:AbstractArray,B}
    J::A
    fK::A
    Λ::A
    fH::B
    fHlower::B
    H::B
    q₀::B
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
    Semiinfinite()

A stellar atmosphere: the optical depth above the first point is that of the column above it, and at the last point the
intensity is that of the diffusion approximation.
"""
struct Semiinfinite <: Boundary end

"""
    Midplane()

One side of a disk, from its surface to its central plane: nothing lies above the first point, and the radiation field is
symmetric about the last one.
"""
struct Midplane <: Boundary end

# the boundary of the model of an object
bound(::Star; kw...) = Semiinfinite()

function bound(::Disk; zsymmetry::Integer = 9, kw...)
    zsymmetry >= 0 || throw(ArgumentError("disks without symmetry about the central plane (ifz0 < 0) are not implemented"))
    Midplane()
end

# the optical depth above the first point, in the vertical direction
overlying(::Semiinfinite, κ, m) = κ * m / 2
overlying(::Midplane, κ, m) = zero(κ * m)

# the last row of the Feautrier system for the intensities u, coupled to the row above by a = μ/Δτ
function terminate!(::Semiinfinite, B, u, D, S, ε, angles, Δτ, Bν, ∂B)
    μ, w, n = angles.μ, angles.w, length(angles)
    nd = size(u, 2)
    for i in 1:n                                 # the diffusion approximation
        a = μ[i] / Δτ
        b = 1 / (2a)
        for j in 1:n
            B[i, j] = -ε * w[j] * b - a * D[i, j, nd-1]
        end
        B[i, i] += a + b + 1
        u[i, nd] = b * S + Bν + μ[i] * ∂B + a * u[i, nd-1]
    end
end

function terminate!(::Midplane, B, u, D, S, ε, angles, Δτ, Bν, ∂B)
    μ, w, n = angles.μ, angles.w, length(angles)
    nd = size(u, 2)
    for i in 1:n                                 # no flux through the central plane, to second order in Δτ
        a = μ[i] / Δτ
        b = 1 / (2a)
        for j in 1:n
            B[i, j] = -ε * w[j] * b - a * D[i, j, nd-1]
        end
        B[i, i] += a + b
        u[i, nd] = b * S + a * u[i, nd-1]
    end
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
intensity with these factors, has the scattered part of the first mean intensity in its source function (`ilmcor = 3`),
and gives the approximate lambda operator.
"""
function solve(::Feautrier, angles::Angles, ν::Real, m::AbstractVector, T::AbstractVector, ρ::AbstractVector,
               χ::AbstractVector, η::AbstractVector, σ::AbstractVector; boundary::Boundary = Semiinfinite())
    nd = length(m)
    nd >= 3 || throw(ArgumentError("the transfer equation needs at least three depth points"))
    all(v -> length(v) == nd, (T, ρ, χ, η, σ)) || throw(DimensionMismatch("all depth columns must have $nd points"))
    μ, w, n = angles.μ, angles.w, length(angles)
    R = float(promote_type(eltype(χ), eltype(η), eltype(σ), eltype(m), eltype(T), eltype(ρ)))
    S = R[η[i] / χ[i] for i in 1:nd]                                   # thermal source function
    ε = R[σ[i] / χ[i] for i in 1:nd]                                   # scattering fraction
    κ = R[χ[i] / ρ[i] for i in 1:nd]                                   # extinction per gram
    Δτ = R[(m[i+1] - m[i]) / 2 * (κ[i+1] + κ[i]) for i in 1:nd-1]
    τ₀ = overlying(boundary, κ[1], m[1])                               # optical depth above the first point
    Bν = planck(ν, T[nd])
    ∂B = (Bν - planck(ν, T[nd-1])) / Δτ[nd-1]

    # first solution: the Feautrier intensities u of all angles, by block elimination from the surface down
    D = zeros(R, n, n, nd - 1)                  # u[i] = v[i] + D[i] u[i+1]
    u = zeros(R, n, nd)                         # v, and u after the back substitution
    B = zeros(R, n, n)
    q₀ = zero(R)                                # flux weight of the radiation that leaves above the first point
    b = Δτ[1] / 2
    for i in 1:n
        P = 1 - exp(-τ₀ / μ[i])
        q₀ += P * μ[i] * w[i]
        for j in 1:n
            B[i, j] = -ε[1] * w[j] * (b / μ[i] + P)
        end
        B[i, i] += μ[i] / Δτ[1] + 1 + b / μ[i]
        u[i, 1] = (b / μ[i] + P) * S[1]
    end
    F = lu!(B)
    for i in 1:n
        D[i, i, 1] = μ[i] / Δτ[1]
    end
    ldiv!(F, view(D, :, :, 1))
    ldiv!(F, view(u, :, 1))
    for id in 2:nd-1
        Δ = 2 / (Δτ[id-1] + Δτ[id])
        α, γ = Δ / Δτ[id-1], Δ / Δτ[id]
        for i in 1:n
            a = μ[i]^2 * α
            for j in 1:n
                B[i, j] = -ε[id] * w[j] - a * D[i, j, id-1]
            end
            B[i, i] += μ[i]^2 * (α + γ) + 1
            u[i, id] = S[id] + a * u[i, id-1]
        end
        F = lu!(B)
        for i in 1:n
            D[i, i, id] = μ[i]^2 * γ
        end
        ldiv!(F, view(D, :, :, id))
        ldiv!(F, view(u, :, id))
    end
    terminate!(boundary, B, u, D, S[nd], ε[nd], angles, Δτ[nd-1], Bν, ∂B)
    ldiv!(lu!(B), view(u, :, nd))
    for id in nd-1:-1:1
        mul!(view(u, :, id), view(D, :, :, id), view(u, :, id + 1), true, true)
    end

    J̃ = [sum(w[i] * u[i, id] for i in 1:n) for id in 1:nd]
    fK = [sum(w[i] * μ[i]^2 * u[i, id] for i in 1:n) / J̃[id] for id in 1:nd]
    fH = sum(w[i] * μ[i] * u[i, 1] for i in 1:n) / J̃[1]
    fHlower = sum(w[i] * μ[i] * u[i, nd] for i in 1:n) / J̃[nd]

    # second solution: the mean intensity with these Eddington factors, a tridiagonal system
    # -a[i] J[i-1] + b[i] J[i] - c[i] J[i+1] = s[i]
    source = R[S[i] + ε[i] * J̃[i] for i in 1:nd]
    a, b, c, s = zeros(R, nd), zeros(R, nd), zeros(R, nd), copy(source)
    half = Δτ[1] / 2
    norm = 1 / (half + q₀)
    b[1] = (fK[1] / Δτ[1] + fH + half) * norm
    c[1] = fK[2] / Δτ[1] * norm
    for id in 2:nd-1
        Δ = 2 / (Δτ[id] + Δτ[id-1])
        α, γ = Δ / Δτ[id-1], Δ / Δτ[id]
        a[id] = α * fK[id-1]
        c[id] = γ * fK[id+1]
        b[id] = (α + γ) * fK[id] + 1
    end
    a[nd], b[nd], s[nd] = terminate(boundary, 1 / Δτ[nd-1], fK[nd-1], fK[nd], fHlower, s[nd], Bν, ∂B)

    d, J, z = zeros(R, nd), zeros(R, nd), zeros(R, nd)      # J[i] = J′[i] + d[i] J[i+1], z the inverse pivots
    z[1] = 1 / b[1]
    d[1] = c[1] * z[1]
    J[1] = s[1] * z[1]
    for id in 2:nd
        z[id] = 1 / (b[id] - a[id] * d[id-1])
        d[id] = c[id] * z[id]
        J[id] = (s[id] + a[id] * J[id-1]) * z[id]
    end
    # back substitution, and the diagonal of the inverse from the elimination from the bottom up, e
    Λ = zeros(R, nd)
    Λ[nd] = z[nd]
    e = a[nd] / b[nd]
    for id in nd-1:-1:1
        J[id] += d[id] * J[id+1]
        Λ[id] = z[id] / (1 - d[id] * e)
        e = a[id] / (b[id] - c[id] * e)
    end
    H = fH * J[1] - source[1] * q₀
    Radiation(J, fK, Λ, fH, fHlower, H, q₀)
end

"""
    solve(Feautrier(), angles, ν::AbstractVector, m, T, ρ, χ, η, σ) -> Radiation

The radiation field at the frequencies `ν`, for matrices (frequency, depth) `χ`, `η` and `σ`.
"""
function solve(method::Feautrier, angles::Angles, ν::AbstractVector, m::AbstractVector, T::AbstractVector,
               ρ::AbstractVector, χ::AbstractMatrix, η::AbstractMatrix, σ::AbstractMatrix;
               boundary::Boundary = Semiinfinite())
    nν, nd = length(ν), length(m)
    size(χ) == size(η) == size(σ) == (nν, nd) || throw(DimensionMismatch("expected $nν frequencies at $nd depths"))
    J, fK, Λ = zeros(nν, nd), zeros(nν, nd), zeros(nν, nd)
    fH, fHlower, H, q₀ = zeros(nν), zeros(nν), zeros(nν), zeros(nν)
    for ij in 1:nν
        r = solve(method, angles, ν[ij], m, T, ρ, view(χ, ij, :), view(η, ij, :), view(σ, ij, :); boundary)
        J[ij, :], fK[ij, :], Λ[ij, :] = r.J, r.fK, r.Λ
        fH[ij], fHlower[ij], H[ij], q₀[ij] = r.fH, r.fHlower, r.H, r.q₀
    end
    Radiation(J, fK, Λ, fH, fHlower, H, q₀)
end

# the settings of the formal solution for which only one value is implemented
function restrict(spec::Spec; scheme, lowerbc, λcorrection, ali, Trad)
    scheme == 0 || throw(ArgumentError("only the Feautrier method (isplin = 0) is implemented"))
    0 < lowerbc < 4 || throw(ArgumentError("lower boundary condition ibc = $lowerbc is not implemented"))
    λcorrection == 3 || throw(ArgumentError("Λ* correction ilmcor = $λcorrection is not implemented"))
    ali <= 5 || throw(ArgumentError("the tridiagonal approximate lambda operator (ifali ≥ 6) is not implemented"))
    Trad == 0 || throw(ArgumentError("external irradiation (trad ≠ 0) is not implemented"))
end

# the keywords of `absorb` for the model of `spec`
function choose(spec::Spec; bergfc, ifmoff, hminus, heminus, rayleighH, rayleighHe, h2plus)
    hasanion(spec) && (hminus = 0)             # an explicit H⁻ ion switches off the additional H⁻ opacity (INITIA)
    (; ffedge = ifmoff > 0, bergfc, irsct = rayleighH, irsche = rayleighHe, iophmi = hminus, iophem = heminus,
     ioph2p = foresee(behaviour(), spec.object) > 15000 ? 0 : h2plus)
end

"""
    solve(Feautrier(), spec, atoms, model, freq) -> Radiation

The radiation field of the `model` at all the frequencies of `freq`, from the continuum and line opacity of its populations.
The line profiles are computed from the model unless `profiles`, a [`LineProfiles`](@ref), gives them.
The matrices `J`, `fK` and `Λ` have a row for each frequency and a column for each depth point.

The keywords are those of `NSTPAR`, by their Julia names ([`KEYWORDS`](@ref)): `nμ`, `scheme`, `lowerbc`,
`λcorrection`, `ali`, `Trad`, `bergfc`, `ifmoff`, `hminus`, `heminus`, `rayleighH`, `rayleighHe`, `h2plus`, `bfinterp` and
those of [`tabulate`](@ref) for the line profiles. Other keywords are ignored. Only the values of TLUSTY's formal solution by default are implemented: `scheme = 0`,
`lowerbc` 1, 2 or 3, `λcorrection = 3`, a diagonal operator (`ali ≤ 5`) and no external radiation (`Trad = 0`).
"""
function solve(method::Feautrier, spec::Spec, atoms::Atoms, model::Model, freq::Frequencies; bfinterp::Integer = 1,
               profiles::Union{Nothing,LineProfiles} = nothing, kw...)
    profiles = supply(profiles, spec, atoms, model, freq; kw...)
    first(trace(method, spec, atoms, tabulate(atoms, freq; bfinterp), model; profiles, kw...))
end

# the line profiles that a solution needs: those given, or else those of the model if the grid has lines
supply(profiles::LineProfiles, spec::Spec, atoms::Atoms, model::Model, freq::Frequencies; kw...) = profiles

function supply(::Nothing, spec::Spec, atoms::Atoms, model::Model, freq::Frequencies;
                abund::Union{Nothing,Abundances} = nothing, kw...)
    any(!isempty, freq.span) || return nothing
    composed = abund === nothing ? compose(spec; kw..., nd = length(model.dm)) : abund
    tabulate(spec, atoms, composed, model, freq; kw...)
end

# the radiation field of a model at the frequencies of `table`, and the extinction that it was solved with
function trace(method::Feautrier, spec::Spec, atoms::Atoms, table::CrossSections, model::Model; nμ::Integer = 3,
               scheme::Integer = 0, lowerbc::Integer = 3, λcorrection::Integer = 3, ali::Integer = 5, Trad::Real = 0.0,
               bergfc::Real = 1.0, ifmoff::Integer = 0, hminus::Integer = 1, heminus::Integer = 1,
               rayleighH::Integer = 1, rayleighHe::Integer = 1, h2plus::Integer = 1,
               profiles::Union{Nothing,LineProfiles} = nothing, kw...)
    restrict(spec; scheme, lowerbc, λcorrection, ali, Trad)
    sources = choose(spec; bergfc, ifmoff, hminus, heminus, rayleighH, rayleighHe, h2plus)

    χ, η, σ = opacify(atoms, table, model; profiles, sources...)
    boundary = bound(spec.object; kw...)
    solve(method, Angles(nμ), table.ν, model.dm, model.temp, model.dens, χ, η, σ; boundary), χ
end

# the extinction, thermal emissivity and scattering coefficient of a model, matrices (frequency, depth)
function opacify(atoms::Atoms, table::CrossSections, model::Model; bergfc::Real = 1.0,
                 profiles::Union{Nothing,LineProfiles} = nothing, sources...)
    nν, nd = length(table.ν), length(model.dm)
    χ, η, σ = zeros(nν, nd), zeros(nν, nd), zeros(nν, nd)
    thomson = constants().THOMSON
    for id in 1:nd
        T, ne = model.temp[id], model.elec[id]
        wop, wn = weigh(atoms, ne, T; bergfc)
        sbf, _, g = balance(atoms, ne, T, wn)
        c = absorb(atoms, table, T, ne, view(model.popul, :, id), wop, wn, g, sbf; bergfc,
                   lines = profiles === nothing ? nothing : view(profiles, id), sources...)
        # OPACF0 has only Thomson scattering in the extinction; the transfer equation needs all scattering (OPACF1)
        χ[:, id] .= c.abso .+ (c.scat .- ne * thomson)
        η[:, id] .= c.emis
        σ[:, id] .= c.scat
    end
    χ, η, σ
end
