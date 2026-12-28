# The LTE-grey model of one annulus of an accretion disk (TLUSTY's LTEGRD): the vertical structure from the central plane
# to the surface, with the energy that viscosity releases at each depth. The pieces are ZMRHO (the first density
# structure), HESOLV (hydrostatic equilibrium in the pressure and the height), TEMPER and TLOCAL (the temperature of one
# depth and the state of the gas there), RADTOT (the moments of the radiation field) and the temperature correction.

const SQRT_PI = 1.77245385090551
const SQRT_PI_SURFACE = 1.772453851              # the rounding that HESOLV uses
const ERFC_COEFFICIENTS = (0.254829592, -0.284496736, 1.421413741, -1.453152027, 1.061405429)
const ERFC_P = 0.3275911
const ERFC_LIMIT = 13.0                          # erfc is taken as 0 above this
const ERFCINV_COEFFICIENTS = (0.88623, 7.4871471e-3, -1.7726701e-4)
const THICKNESS_SWITCH = degrade(0.88)           # which first guess of the thickness to take
const PENULTIMATE_MASS = 0.99                    # the last but one point of the grid, in units of the column mass
const SURFACE_SWITCH = 3.0                       # z/H above which the asymptotic form of erfc is used at the surface
const HYDROSTATIC_TOLERANCE = 1e-4               # relative change that ends the hydrostatic iteration
const HYDROSTATIC_ITERATIONS = 10
const HYDROSTATIC_BOUNDS = (-0.9, 9.0)           # limits on the relative change of the pressure
const SLAB_TEMPERATURE_TOLERANCE = 1e-3
const SLAB_TEMPERATURE_ITERATIONS = 5
const ISOTROPIC_EDDINGTON = 1 / 3                # K/J of an isotropic radiation field (FAK0)

# The Eddington factor H/J at the surface enters the temperature as 1/√3 of a ratio γH. TLUSTY has 0.57735 for 1/√3 in
# the radiation pressure and the temperature, and 0.57753, a misprint, where it computes γH from the flux.
project(::Tlusty208) = (; pressure = 0.57735, temperature = degrade(0.57735), flux = 0.57753)
project(::Behaviour) = (; pressure = 1 / sqrt(3), temperature = 1 / sqrt(3), flux = 1 / sqrt(3))

# whether a given disk temperature holds, leaving no temperature correction: TLUSTY corrects the temperatures anyway,
# which ends in not-a-numbers
hold(::Behaviour, Tdisk::Real) = Tdisk > 0
hold(::Tlusty208, Tdisk::Real) = false

# the complementary error function, by the rational approximation of TLUSTY's ERFCX
function erfc(x::Real)
    x > ERFC_LIMIT && return 0.0
    t = 1 / (1 + ERFC_P * x)
    a = ERFC_COEFFICIENTS
    t * (a[1] + t * (a[2] + t * (a[3] + t * (a[4] + t * a[5])))) * exp(-x * x)
end

# its inverse, by Newton's method (ERFCIN)
function erfcinv(x::Real)
    xl = -log(x)
    c = ERFCINV_COEFFICIENTS
    e = sqrt(-log(x * (2 - x))) * (c[1] + xl * (c[2] + xl * c[3]))
    for it in 1:10
        Δ = (erfc(e) - x) * (SQRT_PI / 2) * exp(e * e)
        err = abs(Δ / e)
        e += Δ
        err > 1e-6 || break
    end
    e
end

# the height of an isothermal disk in units of its radiation-pressure scale height, which is r gas-pressure scale
# heights (BETAH)
function thickness(r::Real)
    β = r < THICKNESS_SWITCH ? SQRT_PI / 2 / r : 1 + 1 / 3 / r / r
    for it in 1:11
        b = β - 1
        rb = r * b
        s = sqrt(β * b)
        erf1, erf2 = erfc(r * s), erfc(rb)
        rhs = s / b * (1 - erf1) + exp(-r * rb) * erf2
        slope = r / SQRT_PI * (2 - exp(-r * β * rb)) + (1 - erf1) / 2 / b / s + r * r * exp(-r * rb) * erf2
        Δ = (rhs - 2 / SQRT_PI * β * r) / slope
        rel = Δ / β
        β += Δ
        abs(rel) > 1e-5 || break
    end
    β
end

# the first density structure: column masses spaced logarithmically from dm1, and the density and height of an isothermal
# disk with a radiation-pressure scale height r times its gas-pressure scale height H (ZMRHO)
function stratify(mass::Real, dm1::Real, nd::Integer, r::Real, H::Real)
    Δ = log(PENULTIMATE_MASS * mass / dm1) / (nd - 2)
    dm = [id < nd ? exp(log(dm1) + (id - 1) * Δ) : mass for id in 1:nd]
    hh = thickness(r) * r                               # the height in gas-pressure scale heights
    mh = SQRT_PI / 2 * exp(-r * (hh - r)) * erfc(hh - r) / hh
    ρ0 = mass / hh / H
    dens, zd = zeros(nd), zeros(nd)
    for id in 1:nd
        m = dm[id] / mass
        x, ρ = if m <= mh
            x = r + erfcinv(m * 2 / SQRT_PI * hh * exp(r * (hh - r)))
            x, exp(-(x - r) * (x - r) - (hh - r) * r)
        elseif m < 1
            s = sqrt(hh * (hh - r))
            x = erfcinv(2 / SQRT_PI * s * (m - mh) + erfc(s)) * hh / s
            x, exp(-x * x * (1 - r / hh))
        else
            0.0, 1.0
        end
        dens[id] = ρ0 * ρ
        zd[id] = x * H
    end
    dm, dens, zd
end

# the structure that the grey model iterates on
mutable struct Slab
    const dm::Vector{Float64}
    const temp::Vector{Float64}
    const elec::Vector{Float64}
    const dens::Vector{Float64}
    const zd::Vector{Float64}
    const ptotal::Vector{Float64}
    const pgs::Vector{Float64}
    const θ::Vector{Float64}         # fraction of the viscous energy released above the depth
    const viscd::Vector{Float64}     # its derivative with respect to the column mass in units of the total
    const τross::Vector{Float64}     # Rosseland depth
    const τflux::Vector{Float64}     # flux-mean depth
    const τtherm::Vector{Float64}    # flux-mean depth weighted with θ
    const κR::Vector{Float64}        # Rosseland opacity per gram
    const κP::Vector{Float64}        # Planck opacity per gram
    const γJ::Vector{Float64}        # correction of the mean intensity
    const popul::Matrix{Float64}
    anerel::Float64                  # ne / N of the last depth solved
    γH::Float64                      # correction of the surface Eddington factor
    height::Float64                  # gas-pressure scale height at the surface
    ratio::Float64                   # radiation-pressure scale height over that
end

function Slab(dm, dens, zd, nlevel::Integer, anerel::Real)
    nd = length(dm)
    z() = zeros(nd)
    Slab(dm, z(), z(), dens, zd, z(), z(), z(), z(), z(), z(), z(), z(), z(), ones(nd), zeros(nlevel, nd), anerel, 1.0, 0.0, 0.0)
end

# what the state of the gas at one depth needs
struct Medium{A<:Atoms,B<:Abundances,C<:CrossSections,S<:NamedTuple}
    atoms::A
    abund::B
    table::C
    weights::Vector{Float64}
    sources::S
    popzero::Float64
end

function populate!(s::Slab, gas::Medium, id::Integer)
    s.popul[:, id] = populate(gas.atoms, gas.abund, id, s.elec[id], s.temp[id], s.dens[id] / gas.abund.wmm[id];
                              bergfc = gas.sources.bergfc, popzer = gas.popzero,
                              perturbers = perturb(Structure, gas.atoms, view(s.popul, :, id)))
end

# the Rosseland and Planck opacities per gram of one depth from its populations (OPACF0 and MEANOP)
function average(gas::Medium, s::Slab, id::Integer)
    T, ne = s.temp[id], s.elec[id]
    wop, wn = weigh(gas.atoms, ne, T; bergfc = gas.sources.bergfc,
                    perturbers = perturb(Structure, gas.atoms, view(s.popul, :, id)))
    sbf, _, g = balance(gas.atoms, ne, T, wn)
    c = absorb(gas.atoms, gas.table, T, ne, view(s.popul, :, id), wop, wn, g, sbf; gas.sources...)
    extinguish!(behaviour(), c, ne)
    κR, κP = average(gas.table.ν, gas.weights, c, T)
    κR / s.dens[id], κP / s.dens[id]
end

# the temperature of a depth from the flux-mean optical depth τ, the energy released and the mean opacities (TLOCAL)
function locate(s::Slab, a::Annulus, id::Integer, τ::Real, Tdisk::Real)
    Tdisk > 0 && return Float64(Tdisk)
    viscous = s.viscd[id] / (3 * s.dm[end])
    g = (τ - s.τtherm[id]) * a.fractv + s.γH * project(behaviour()).temperature
    (0.75 * a.teff^4 * (s.γJ[id] * g + viscous / s.κP[id]))^0.25
end

# the temperature of depth id, the state of the gas there and its optical depths (TEMPER). In the first two passes the
# temperature is iterated together with the opacities; later it is the one of the last temperature correction
function temper!(s::Slab, a::Annulus, gas::Medium, id::Integer, τ::Real, pass::Integer; ntemp, Tdisk, κPmin, vturb)
    K = constants()
    T4 = a.teff^4
    Δm = id == 1 ? s.dm[1] / 2 : s.dm[id] - s.dm[id-1]
    T = pass > 1 && ntemp > 0 ? s.temp[id] : locate(s, a, id, τ, Tdisk)
    τR = change = 0.0
    it = 0
    while true
        it += 1
        s.temp[id] = T
        prad = K.RADCON_DISK * T4 * (s.γH * project(behaviour()).pressure + τ - s.τtherm[id])
        s.ptotal[id] = s.pgs[id] + prad + 0.5 * s.dens[id] * vturb * vturb
        an = s.pgs[id] / T / K.BOLTZMANN
        ne, s.anerel, = neutralize(gas.abund, id, T, an, s.anerel)
        s.elec[id] = ne
        s.dens[id] = gas.abund.wmm[id] * (an - ne)
        populate!(s, gas, id)
        pass > 1 && return s
        κR, κP = average(gas, s, id)
        κP < κPmin && (κP = Float64(κPmin))
        s.κP[id], s.κR[id] = κP, κR
        it > 1 && change < SLAB_TEMPERATURE_TOLERANCE && break
        if id == 1
            τR = s.dm[1] * κR
            s.τtherm[1] = s.dm[1] * κR * s.θ[1] / (a.ζ₁ + 2)
        else
            above = s.κR[id-1]
            τR = s.τross[id-1] + Δm / 2 * (above + κR)
            ζ = s.dm[id] <= a.dmvisc * s.dm[end] ? a.ζ₁ : a.ζ₀
            c0 = (above * s.dm[id] - κR * s.dm[id-1]) / Δm / (ζ + 2)
            c1 = (κR - above) / Δm / (ζ + 3)
            s.τtherm[id] = s.τtherm[id-1] + c0 * (s.θ[id] * s.dm[id] - s.θ[id-1] * s.dm[id-1]) +
                           c1 * (s.θ[id] * s.dm[id]^2 - s.θ[id-1] * s.dm[id-1]^2)
        end
        τ = τR
        T = locate(s, a, id, τ, Tdisk)
        change = abs(T - s.temp[id]) / s.temp[id]
        it <= SLAB_TEMPERATURE_ITERATIONS || break
    end
    s.temp[id] = T
    s.τross[id] = τR
    s.τflux[id] = τ
    if id == 1
        dprad = K.RADCON_DISK * T4 * (τ - s.τtherm[1])
        s.height = sqrt(2 * s.pgs[1] / s.dens[1] / a.gravity)
        s.ratio = dprad / s.dm[1] / a.gravity / s.height
    end
    s
end

# the pressure and height of hydrostatic equilibrium with the present sound speeds, by Newton's method on the two-point
# difference equations (HESOLV), and then, unless `h2pluscons = false`, the electron density at fixed density
function settle!(s::Slab, a::Annulus, gas::Medium; h2pluscons::Bool)
    nd = length(s.dm)
    Q, dm, zd = a.gravity, s.dm, s.zd
    P = copy(s.ptotal)
    vs = P ./ s.dens                                   # square of the sound speed
    D = [zeros(2, 2) for _ in 1:nd]
    v = zeros(2, nd)
    for it in 1:HYDROSTATIC_ITERATIONS
        x = zd[1] / s.height - s.ratio
        f = if x < SURFACE_SWITCH
            x < 0 && (x = 0.0)
            SQRT_PI_SURFACE * exp(x * x) * erfc(x)
        else
            (1 - 0.5 / x / x) / x
        end
        β = 0.5 / s.dens[1] / P[1]
        βp = 0.5 / s.dens[2] / P[2]
        γ = 1 / (dm[2] - dm[1])
        B = [f 2*(x*f-1)*P[1]/s.height; β γ]
        C = [0.0 0.0; -βp γ]
        D[1] = B \ C
        v[:, 1] = B \ [dm[1] * 2 * vs[1] / s.height - P[1] * f, β * P[1] + βp * P[2] - γ * (zd[1] - zd[2])]
        for id in 2:nd-1
            β = βp
            βp = 0.5 / s.dens[id+1] / P[id+1]
            γ = 1 / (dm[id+1] - dm[id])
            half = 0.5 * (dm[id+1] - dm[id-1])
            α = 1 / (dm[id] - dm[id-1]) / half
            c = γ / half
            b = α + c
            q = Q / P[id] / s.dens[id]
            B = [b+q-α*D[id-1][1, 1] -α*D[id-1][1, 2]; β γ]
            C = [c 0.0; -βp γ]
            r = [α * P[id-1] + c * P[id+1] - (b - q) * P[id] + α * v[1, id-1],
                 β * P[id] + βp * P[id+1] - γ * (zd[id] - zd[id+1])]
            D[id] = B \ C
            v[:, id] = B \ r
        end
        α = 2 / (dm[nd] - dm[nd-1])^2                  # the central plane, where z = 0
        q = Q / P[nd] / s.dens[nd]
        B = [α+q-α*D[nd-1][1, 1] -α*D[nd-1][1, 2]; 0.0 1.0]
        v[:, nd] = B \ [Q / s.dens[nd] + α * (P[nd-1] - P[nd] + v[1, nd-1]), 0.0]
        P[nd] += v[1, nd]
        zd[nd] = 0
        largest = abs(v[1, nd] / P[nd])
        for id in nd-1:-1:1
            v[:, id] += D[id] * v[:, id+1]
            δP = v[1, id] / P[id]
            largest = max(largest, abs(δP), abs(v[2, id] / zd[id]))
            P[id] *= 1 + clamp(δP, HYDROSTATIC_BOUNDS...)
        end
        s.dens .= P ./ vs
        zd[nd] = 0
        for id in nd-1:-1:1
            zd[id] = zd[id+1] + 0.5 * (dm[id+1] - dm[id]) * (1 / s.dens[id] + 1 / s.dens[id+1])
        end
        largest > HYDROSTATIC_TOLERANCE || break
    end
    s.pgs .= s.pgs ./ s.ptotal .* P
    s.ptotal .= P
    if h2pluscons
        s.anerel = s.elec[1] / (s.dens[1] / gas.abund.wmm[1] + s.elec[1])
        for id in 1:nd
            _, s.elec[id], s.anerel = neutralize(gas.abund, id, s.temp[id], Density(s.dens[id]), s.anerel)
            populate!(s, gas, id)
        end
    end
    s
end

# the moments of the radiation field of the slab integrated over frequency, per cm³ (RADTOT): J, H (at the midpoints,
# stored at the deeper point), K and the integral of the absorption times J. Also sets the mean opacities and the
# Rosseland depth
function survey!(s::Slab, gas::Medium, angles::Angles, boundary::Boundary)
    nd = length(s.dm)
    model = Model(s.dm, s.temp, s.elec, s.dens; popul = s.popul)
    χ, η, σ = opacify(gas.atoms, gas.table, model; gas.sources...)
    J, H, K, E = zeros(nd), zeros(nd), zeros(nd), zeros(nd)
    ross, dross, plan, splan = zeros(nd), zeros(nd), zeros(nd), zeros(nd)
    for (ij, ν) in enumerate(gas.table.ν)
        w = gas.weights[ij]
        r = solve(Feautrier(), angles, ν, s.dm, s.temp, s.dens, view(χ, ij, :), view(η, ij, :), view(σ, ij, :); boundary)
        for id in 1:nd
            B = planck(ν, s.temp[id]) * w
            ∂B = differentiate(planck, ν, s.temp[id]) * w
            κ = χ[ij, id] - σ[ij, id]                   # true absorption
            ross[id] += ∂B / χ[ij, id]
            dross[id] += ∂B
            plan[id] += B * κ
            splan[id] += B
            E[id] += w * r.J[id] * κ
            J[id] += w * r.J[id]
            K[id] += w * r.J[id] * r.fK[id]
            if id < nd
                Δτ = (s.dm[id+1] - s.dm[id]) / 2 * (χ[ij, id+1] / s.dens[id+1] + χ[ij, id] / s.dens[id])
                H[id+1] += w * (r.J[id+1] * r.fK[id+1] - r.J[id] * r.fK[id]) / Δτ
            end
        end
        H[1] += w * r.fH * r.J[1]
    end
    κR = dross ./ ross
    κP = plan ./ splan
    s.τross[1] = 0.5 * (s.dm[1] / s.dens[1]) * κR[1]
    for id in 2:nd
        s.τross[id] = s.τross[id-1] + 0.5 * (s.dm[id] - s.dm[id-1]) * (κR[id] / s.dens[id] + κR[id-1] / s.dens[id-1])
    end
    s.κR .= κR ./ s.dens
    s.κP .= κP ./ s.dens
    (; J, H, K, E)
end

# the temperature correction from the imbalance of the radiative energy and of the flux (the loop after RADTOT), and the
# new flux-mean depths and Eddington-factor corrections
function correct!(s::Slab, a::Annulus, m::NamedTuple; ntemp::Integer)
    nd = length(s.dm)
    K = constants()
    total = K.SIG4P * a.teff^4                         # the flux at the surface
    H = copy(m.H)
    for id in 2:nd-1                                   # from the midpoints to the depth points
        d = s.dm[id+1] - s.dm[id-1]
        H[id] = (s.dm[id] - s.dm[id-1]) / d * H[id+1] + (s.dm[id+1] - s.dm[id]) / d * H[id]
    end
    H[nd] = 0
    ∫ = ∂B = previous = δ = 0.0                        # the integral of the flux error, and the values one depth up
    for id in 1:nd
        excess = H[id] - total * (1 - s.θ[id])         # the flux error
        fK = m.K[id] / m.J[id]
        κJ = m.E[id] / s.dens[id] / m.J[id]            # the mean opacity weighted with J
        s.γJ[id] = κJ / s.κP[id] / fK * ISOTROPIC_EDDINGTON
        κF = s.κR[id]                                  # the flux-mean opacity is taken as the Rosseland mean
        if id == 1
            fH = H[1] / m.J[1]
            s.γH = fK / fH / project(behaviour()).flux
            s.τflux[1] = κF * s.dm[1]
            s.τtherm[1] = s.τflux[1] * s.θ[1] / (a.ζ₁ + 2)
            ∫ = s.τflux[1] * excess
            ∂B = fK / fH * excess
        else
            ζ = s.dm[id] <= a.dmvisc * s.dm[end] ? a.ζ₁ : a.ζ₀
            Δm = s.dm[id] - s.dm[id-1]
            c0 = (previous * s.dm[id] - κF * s.dm[id-1]) / Δm / (ζ + 2)
            c1 = (κF - previous) / Δm / (ζ + 3)
            s.τflux[id] = s.τflux[id-1] + Δm * 0.5 * (previous + κF)
            s.τtherm[id] = s.τtherm[id-1] + c0 * (s.θ[id] * s.dm[id] - s.θ[id-1] * s.dm[id-1]) +
                           c1 * (s.θ[id] * s.dm[id]^2 - s.θ[id-1] * s.dm[id-1]^2)
            ∫ += Δm * 0.5 * (previous * δ + κF * excess)
        end
        previous, δ = κF, excess
        if ntemp >= 0
            B = 4 * K.SIG4P * s.temp[id]^4
            viscous = total * s.viscd[id] / s.κP[id] / s.dm[end]
            ΔB = κJ / s.κP[id] * m.J[id] - B + viscous - 3 * s.γJ[id] * (∂B + ∫)
            s.temp[id] = sqrt(sqrt((B + ΔB) / 4 / K.SIG4P))
        end
    end
    s
end

"""
    solve(spec::Spec{<:Real,<:Disk}, atoms, abund, freq) -> Model

The LTE-grey model of an annulus of an accretion disk (`LTEGRD`), which starts the computation of a disk: the structure
from the surface (the first column mass `dm1`) to the central plane (the column mass of [`accrete`](@ref)), in
hydrostatic equilibrium with the gravity `Q z`, at the temperature where the radiation carries the energy that viscosity
releases. The first temperatures follow from grey estimates with the Rosseland opacity; they are then corrected `ntemp`
times with the radiation field of the model. The model carries the heights `zd` and the LTE populations. A given
`Tdisk > 0` makes the model isothermal (TLUSTY corrects its temperatures anyway, which fails).

The keywords are those of `NSTPAR`, by their Julia names ([`KEYWORDS`](@ref)): those of [`accrete`](@ref), `nd`,
`greynd`, `dm1`, `κR₀`, `κP₀`, `κPmin`, `ionization0`, `ntemp`, `Tdisk`, `h2pluscons`, `ξ`, `turbpressure`, `nμ`,
`zsymmetry`, `popzero` and those of the opacity sources. Other keywords are ignored.

Not implemented: convection, `dmfix = :surface`, `nnewd ≠ 0`, `nconv < 0`, depth scales other than `depthmode =
:rosseland`,
`dm1 ≤ 0`, external radiation and opacity tables. Line opacity does not enter the grey model.
"""
function solve(spec::Spec{T,<:Disk}, atoms::Atoms, abund::Abundances, freq::Frequencies; nd::Integer = 70,
               greynd::Integer = 0, depthmode::Symbol = :rosseland, dm1::Real = 1e-3, κR₀::Real = 0.4, κP₀::Real = 0.3,
               κPmin::Real = 1e-5, ionization0::Real = 1.0, dmfix::Symbol = :effective, ntemp::Integer = 10,
               nnewd::Integer = 0,
               nconv::Integer = 0, hmix::Real = -1.0, Tdisk::Real = 0.0, Wdil::Real = 0.0, h2pluscons::Bool = true,
               ξ::Real = 0.0, turbpressure::Bool = true, table::Union{Nothing,Symbol} = nothing, Trad::Real = 0.0,
               nμ::Integer = 3,
               popzero::Real = 1e-20, bergfc::Real = 1.0, ifmoff::Bool = false, hminus::Bool = true,
               heminus::Bool = true, rayleighH::Bool = true, rayleighHe::Bool = true, h2plus::Bool = true,
               kw...) where {T}
    !abund.molecules || throw(ArgumentError("molecules are implemented in the LTE-grey model of a star only"))
    table === nothing || throw(ArgumentError("opacity tables (`table`) are not implemented"))
    Trad == 0 && Wdil == 0 || throw(ArgumentError("external irradiation of a disk is not implemented"))
    depthmode === :rosseland || throw(ArgumentError("only the depth scale of depthmode = :rosseland is implemented for disks"))
    dmfix === :effective || throw(ArgumentError("only dmfix = :effective, a given effective temperature,
        is implemented for disks"))
    dm1 > 0 || throw(ArgumentError("dm1 ≤ 0 is not implemented"))
    nnewd == 0 || throw(ArgumentError("nnewd ≠ 0 is not implemented"))
    nconv >= 0 || throw(ArgumentError("nconv < 0 is not implemented"))
    hmix <= 0 || throw(ArgumentError("convection in disks is not implemented"))
    nd = greynd == 0 ? nd : greynd
    nd <= length(abund.wmm) || throw(ArgumentError("the grey model has more depth points than the abundance tables"))
    nd >= 3 || throw(ArgumentError("the grey model needs at least three depth points"))

    K = constants()
    a = accrete(spec.object; kw...)
    sources = choose(spec; bergfc, ifmoff, hminus, heminus, rayleighH, rayleighHe, h2plus)
    boundary = bound(spec.object; kw...)
    gas = Medium(atoms, abund, tabulate(atoms, freq.ν), freq.w, sources, Float64(popzero))
    hold(behaviour(), Tdisk) && (ntemp = 0)

    velocity = stir(ξ)
    vturb = stir(ξ, turbpressure)
    total = K.SIG4P * a.teff^4
    mass = total / a.dissipation
    sound = 2 * K.BOLTZMANN_DISK * a.teff / abund.wmm[1] * ionization0 + velocity^2
    H = sqrt(2 * sound / a.gravity)                                       # gas-pressure scale height
    Hrad = K.PCK * total * (K.THOMSON / abund.wmm[1]) / a.gravity         # radiation-pressure scale height
    dm, dens, zd = stratify(mass, dm1, nd, Hrad / H, H)
    s = Slab(dm, dens, zd, length(atoms.levels), max((ionization0 - 0.5) / ionization0, GREY_ANEREL_MIN))

    step = (; ntemp, Tdisk, κPmin, vturb)
    for id in 1:nd
        s.pgs[id] = s.dens[id] * sound
        s.θ[id], s.viscd[id] = dissipate(a, s.dm[id] / s.dm[nd], s.dm[id] <= a.dmvisc * s.dm[nd])
        if id == 1
            τ = s.dm[1] * κR₀
            s.τtherm[1] = τ * s.θ[1] / (a.ζ₁ + 2)
            s.κR[1], s.κP[1] = κR₀, κP₀
        else
            Δm = s.dm[id] - s.dm[id-1]
            τ = s.τross[id-1] + Δm * s.κR[id-1]
            s.τtherm[id] = s.τtherm[id-1] + Δm * s.κR[id-1] * s.θ[id]
            s.κR[id], s.κP[id] = s.κR[id-1], s.κP[id-1]
        end
        temper!(s, a, gas, id, τ, -1; step...)
    end
    nconv >= 0 && settle!(s, a, gas; h2pluscons)

    angles = Angles(nμ)
    pass = -1
    while true
        pass += 1
        s.anerel = s.elec[1] / (s.dens[1] / abund.wmm[1] + s.elec[1])
        for id in 1:nd
            temper!(s, a, gas, id, pass > 1 ? s.τflux[id] : s.τross[id], pass; step...)
        end
        settle!(s, a, gas; h2pluscons)
        ntemp == 0 && break
        pass == 0 && (pass = 1)
        correct!(s, a, survey!(s, gas, angles, boundary); ntemp)
        pass <= abs(ntemp) || break
    end

    for id in 1:nd
        an = s.dens[id] / abund.wmm[id] + s.elec[id]
        ne, s.anerel, = neutralize(abund, id, s.temp[id], an, s.elec[id] / an)
        s.elec[id] = ne
        s.dens[id] = abund.wmm[id] * (an - ne)
        populate!(s, gas, id)
    end
    totn = s.dens ./ abund.wmm[1:nd] .+ s.elec
    Model(s.dm, s.temp, s.elec, s.dens; totn, zd = s.zd, popul = s.popul)
end
