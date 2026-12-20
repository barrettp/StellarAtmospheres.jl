# The sums over the frequencies that the approximate lambda operator treats: the radiative equilibrium in its integral
# and differential forms, the radiative force of the hydrostatic equilibrium, and their derivatives, after ALIFR1 and
# ALIST2 of TLUSTY with the default settings (`ifali = 5`, `ilmcor = 3`, `irder = 3`). The sums of the rate equations of a
# non-LTE model are in kinetics.jl.

const EMISSIVITY_FLOOR = degrade(1e-35)   # ALIFR1 keeps the emissivity above this value

"""
    Linearized

A sum over the frequencies at every depth point, `value`, and its derivatives with respect to the linearization
variables (see [`Gradient`](@ref)) at the same depth, `B`, and at the depth above, `A`, both matrices (variable,
depth). The names are those of the blocks of the linearized equations.
"""
struct Linearized{T<:Real}
    value::Vector{T}
    B::Matrix{T}
    A::Matrix{T}
end

Linearized(nx::Integer, nd::Integer) = Linearized(zeros(nd), zeros(nx, nd), zeros(nx, nd))

"""
    Equilibrium

What [`integrate`](@ref) gives for a model, summed over the frequencies that the approximate lambda operator treats.

- `integral`: the net cooling ∫(η - χₐJ) dν (`FCOOLI`; χₐ is the extinction less the Thomson scattering) and its
  derivatives (`REIT`, `REIN`, `REIP`)
- `differential`: the Eddington flux ∫d(fK J)/dτ dν (`FLFIX`; at the surface ∫fH J dν) and its derivatives (`REDT`,
  `REDN`, `REDP` and, for the depth above, `REDTM`, `REDNM`, `REDPM`)
- `hydrostatic`: the radiative force (`FPRD`, which times 4π/c is a force per cm²) and its derivatives (`HEIT`,
  `HEIN`, `HEIP`, `HEITM`, `HEINM`, `HEIPM`)
- `density`: the derivatives of the differential form that come from the density, at the same depth and at the one
  above (rows 1 and 2; `REDX`, `REDXM`)
- `τ`: the Rosseland optical depth
- `reint`, `redif`: the weights of the two forms of the radiative equilibrium at each depth
- `levels`, `points`: the linearized levels of an LTE model or level groups of a non-LTE one ([`linearize`](@ref),
  [`lump`](@ref)) and the linearized frequency points
- `kinetics`: the [`Kinetics`](@ref), the sums of the rate equations of a non-LTE model, or `nothing` for an LTE one
- `radiation`: the [`Radiation`](@ref) field at all frequencies

The sums of a form of the radiative equilibrium are zero at the depths where its weight is zero.
"""
struct Equilibrium{T<:Real,R<:Radiation,L<:AbstractVector,K}
    integral::Linearized{T}
    differential::Linearized{T}
    hydrostatic::Linearized{T}
    density::Matrix{T}
    τ::Vector{T}
    reint::Vector{T}
    redif::Vector{T}
    levels::L
    points::Vector{Int}
    radiation::R
    kinetics::K
end

Base.show(io::IO, e::Equilibrium) =
    print(io, "Equilibrium(", length(e.τ), " depths, ", length(e.levels), " linearized levels, ",
          length(e.points), " linearized frequencies)")

# The derivatives dS (variable, depth) of the source function at one frequency, with the corrections of the improved
# boundary conditions, and at the lower boundary those with respect to the depth above, which `dS₋` receives.
function derive!(dS, dS₋, boundary::Boundary, ν, lowerbc, m, T, ρ, wmm, χ, η, σ, Λ, q₀, dχ, dη)
    nd = length(m)
    for id in 1:nd
        S = η[id] / χ[id]
        correction = 1 / (1 - Λ[id] * σ[id] / χ[id])
        a = b = S                                       # factors of the emissivity and the population derivatives
        if id == 1
            Δτ = (χ[1] / ρ[1] + χ[2] / ρ[2]) * (m[2] - m[1]) / 2
            a = S * (1 + 2 / Δτ * q₀)
            b = S * (1 + 4 / Δτ * q₀)                   # ALIFR1 uses another factor for the populations
        end
        for x in axes(dS, 1)
            dS[x, id] = correction * (a * dη[x, id] / η[id] - (x > FIXED_ROWS ? b : a) * dχ[x, id] / χ[id])
        end
    end

    fill!(dS₋, 0)
    improve!(dS, dS₋, boundary, ν, lowerbc, m, T, ρ, wmm, χ, dχ)
end

# the corrections of the derivatives at the lower boundary of a stellar atmosphere, from the diffusion approximation;
# the central plane of a disk needs none
improve!(dS, dS₋, ::Midplane, ν, lowerbc, m, T, ρ, wmm, χ, dχ) = dS

function improve!(dS, dS₋, ::Semiinfinite, ν, lowerbc, m, T, ρ, wmm, χ, dχ)
    nd = length(m)
    h = 1 / ((m[nd] - m[nd-1]) / 2 * (χ[nd] / ρ[nd] + χ[nd-1] / ρ[nd-1]))
    ∂B = differentiate(planck, ν, T[nd]) * h
    if lowerbc == 1
        dS[TEMPERATURE_ROW, nd] += ∂B
        return dS
    end
    Bν, Bν₋ = planck(ν, T[nd]), planck(ν, T[nd-1])
    D = (Bν * (1 + 4 / 3 * h) - 4 / 3 * Bν₋ * h) * h * h
    column(id) = (m[nd] - m[nd-1]) / 2 / ρ[id]
    E = D * column(nd)
    for x in axes(dS, 1)
        dS[x, nd] -= E * dχ[x, nd]
    end
    dS[TEMPERATURE_ROW, nd] += ∂B * (1 + 2 / 3 * h)
    dS[ELECTRON_ROW, nd] -= E * χ[nd] * wmm[nd] / ρ[nd]
    if lowerbc >= 3
        E = D * column(nd - 1)
        for x in axes(dS₋, 1)
            dS₋[x] = -E * dχ[x, nd-1]
        end
        dS₋[TEMPERATURE_ROW] -= differentiate(planck, ν, T[nd-1]) * h * h * 2 / 3
        dS₋[ELECTRON_ROW] -= E * χ[nd-1] * wmm[nd-1] / ρ[nd-1]
    end
    dS
end

# the opacities of a model at all frequencies and depths, matrices (frequency, depth), and their derivatives with
# respect to the linearization variables, arrays (variable, depth, frequency)
struct Opacities{T<:Real}
    χ::Matrix{T}                    # extinction
    η::Matrix{T}                    # thermal emissivity
    σ::Matrix{T}                    # scattering coefficient
    dχ::Array{T,3}
    dη::Array{T,3}
    σₑ::Vector{T}                   # electron scattering cross-section at each frequency
end

function differentiate(atoms::Atoms, freq::Frequencies, model::Model; bergfc::Real = 1.0,
                       levels::AbstractVector = linearize(atoms), scattering::Behaviour = behaviour(),
                       bfinterp::Integer = 1, profiles::Union{Nothing,LineProfiles} = nothing, kw...)
    nν, nd, nx = length(freq), length(model.dm), FIXED_ROWS + length(levels)
    table = tabulate(atoms, freq; bfinterp)
    σₑ = [scatter(scattering, ν) for ν in freq.ν]
    χ, η, σ = zeros(nν, nd), zeros(nν, nd), zeros(nν, nd)
    dχ, dη = zeros(nx, nd, nν), zeros(nx, nd, nν)
    for id in 1:nd
        T, ne = model.temp[id], model.elec[id]
        wop, wn = weigh(atoms, ne, T; bergfc)
        sbf, _, g = balance(atoms, ne, T, wn)
        c, gradient = differentiate(atoms, table, T, ne, view(model.popul, :, id), wop, wn, g, sbf; levels, scattering,
                                  lines = profiles === nothing ? nothing : view(profiles, id), kw...)
        χ[:, id] .= c.abso .+ (c.scat .- ne .* σₑ)
        η[:, id] .= c.emis
        σ[:, id] .= c.scat
        for ij in 1:nν, x in 1:nx
            dχ[x, id, ij] = gradient.χ[x, ij]
            dη[x, id, ij] = gradient.η[x, ij]
        end
    end
    Opacities(χ, η, σ, dχ, dη, σₑ)
end

# add the frequency with weight w, at which the electron scattering cross-section is σₑ, to the sums
function add!(e::Equilibrium, w, σₑ, dS, dS₋, lowerbc, m, ρ, χ, η, J, fK, Λ, fH, dχ, dη, ne)
    nd = length(m)
    I, D, H = e.integral, e.differential, e.hydrostatic
    xs = axes(dS, 1)

    # the surface
    H.value[1] += w * fH * χ[1] * J[1]
    for x in xs
        H.B[x, 1] += w * fH * χ[1] * Λ[1] * dS[x, 1] + w * fH * J[1] * dχ[x, 1]
    end
    D.value[1] += w * fH * J[1]
    if e.redif[1] > 0
        for x in xs
            D.B[x, 1] += w * fH * Λ[1] * dS[x, 1]
        end
    end

    for id in 2:nd
        # the hydrostatic equilibrium
        d, a = w * fK[id], w * fK[id-1]
        H.value[id] += d * J[id] - a * J[id-1]
        for x in xs
            H.B[x, id] += d * Λ[id] * dS[x, id]
            H.A[x, id] -= a * Λ[id-1] * dS[x, id-1]
        end
        # the differential form of the radiative equilibrium
        ddt = 1 / (χ[id] / ρ[id] + χ[id-1] / ρ[id-1])
        inverse = ddt / ((m[id] - m[id-1]) / 2)          # 1 / Δτ
        flux = (J[id] * fK[id] - J[id-1] * fK[id-1]) * inverse
        D.value[id] += w * flux
        e.redif[id] > 0 || continue
        here, above = w * fK[id] * inverse * Λ[id], -w * fK[id-1] * inverse * Λ[id-1]
        E = w * flux * ddt
        e.density[1, id] += E * χ[id]
        e.density[2, id] += E * χ[id-1]
        for x in xs
            D.B[x, id] += here * dS[x, id] - E / ρ[id] * dχ[x, id]
            D.A[x, id] += above * dS[x, id-1] - E / ρ[id-1] * dχ[x, id-1]
        end
    end

    # the dependence of the lower boundary condition on the depth above
    if lowerbc >= 3
        d = w * fK[nd] * Λ[nd]
        inverse = 1 / ((m[nd] - m[nd-1]) / 2 * (χ[nd] / ρ[nd] + χ[nd-1] / ρ[nd-1]))
        for x in xs
            H.A[x, nd] -= d * dS₋[x]
            e.redif[nd] > 0 && (D.A[x, nd] += d * inverse * dS₋[x])
        end
    end

    # the integral form of the radiative equilibrium
    for id in 1:nd
        e.reint[id] > 0 || continue
        χₐ = χ[id] - ne[id] * σₑ              # without the electron scattering
        I.value[id] += w * (η[id] - χₐ * J[id])
        for x in xs
            dχₐ = dχ[x, id] - (x == ELECTRON_ROW ? σₑ : 0.0)
            I.B[x, id] += w * (χₐ * Λ[id] * dS[x, id] + J[id] * dχₐ - dη[x, id])
        end
    end
    e
end

"""
    integrate(Feautrier(), spec, atoms, abund, model, freq) -> Equilibrium

The sums over frequency of the linearized equilibrium equations of the `model`: its opacities and their derivatives,
the radiation field, and from them the radiative equilibrium, the radiative force, the Rosseland depth at which the
form of the radiative equilibrium changes and, unless `spec` is LTE, the radiative rates and their derivatives
(subroutines `ALIST2`, `ALIFR1` and `ROSSTD` of TLUSTY in its first iteration).

The keywords are those of [`solve`](@ref)`(Feautrier(), spec, …)`, and `τdiv` (the differential form of the radiative
equilibrium applies below this Rosseland depth) and `lowerboundary` (the number of depths at the bottom without the
integral form, `idlst`, at least 1). `forms`, a pair of weights per depth of the integral and the differential form,
replaces this choice, and `scattering`, a [`Behaviour`](@ref), gives the electron scattering of the opacities in place
of the current one. For a non-LTE model, `previous`, the rates of the last [`irradiate`](@ref), and `popzero2` decide
which ions are negligible, as there, and the populations `reference`, by default those of the model, choose the
reference level of each element; TLUSTY takes those of the model that `previous` belongs to. Other keywords are
ignored; `ndre`, `ifalih`, `refmode` and `radiationpressure` must keep their default values.

The lines with points on the grid count in all of these, with the profiles of the model unless `profiles`, a
[`LineProfiles`](@ref), gives them: those of [`select`](@ref), with its frequencies, for the sums that TLUSTY takes.
"""
function integrate(method::Feautrier, spec::Spec, atoms::Atoms, abund::Abundances, model::Model, freq::Frequencies;
                   kw...)
    last(prepare(method, spec, atoms, abund, model, freq; kw...))
end

# the weights of the integral and the differential form of the radiative equilibrium at each Rosseland depth (ROSSTD)
function divide(τ::AbstractVector, τdiv::Real, lowerboundary::Integer)
    nd = length(τ)
    idr = something(findlast(<=(τdiv), τ), 0)
    [id <= nd - lowerboundary ? 1.0 : 0.0 for id in 1:nd], [id < idr ? 0.0 : 1.0 for id in 1:nd]
end

# the opacities of the model and the sums over its frequencies
function prepare(method::Feautrier, spec::Spec, atoms::Atoms, abund::Abundances, model::Model, freq::Frequencies;
                 nμ::Integer = 3, scheme::Integer = 0, lowerbc::Integer = 3, λcorrection::Integer = 3,
                 ali::Integer = 5, Trad::Real = 0.0, bergfc::Real = 1.0, ifmoff::Integer = 0, hminus::Integer = 1,
                 heminus::Integer = 1, rayleighH::Integer = 1, rayleighHe::Integer = 1, h2plus::Integer = 1,
                 τdiv::Real = 0.5, lowerboundary::Integer = 5, ndre::Integer = 0, ifalih::Integer = 0,
                 refmode::Integer = 1, radiationpressure::Integer = 1, forms = nothing, scattering::Behaviour = behaviour(),
                 previous::Union{Nothing,Rates} = nothing, popzero2::Real = 1e-20,
                 reference::AbstractMatrix = model.popul, zeroed::Union{Nothing,AbstractMatrix{Bool}} = nothing,
                 bfinterp::Integer = 1, profiles::Union{Nothing,LineProfiles} = nothing, kw...)
    restrict(spec; scheme, lowerbc, λcorrection, ali, Trad)
    ndre == 0 && ifalih == 0 || throw(ArgumentError("only ndre = 0 and ifalih = 0 are implemented"))
    refmode == 1 || throw(ArgumentError("only the reference levels of refmode = 1 are implemented"))
    radiationpressure == 1 || throw(ArgumentError("only radiationpressure = 1 is implemented"))
    lowerboundary >= 1 || throw(ArgumentError("the integral form at the lowest depth is not implemented"))
    size(reference) == size(model.popul) ||
        throw(DimensionMismatch("the reference populations must have the size of those of the model"))
    sources = choose(spec; bergfc, ifmoff, hminus, heminus, rayleighH, rayleighHe, h2plus)

    nν, nd = length(freq), length(model.dm)
    length(abund.wmm) == nd || throw(DimensionMismatch("the abundances must have the $nd depths of the model"))
    levels, points = spec.lte ? linearize(atoms) : lump(atoms), linearize(atoms, freq)
    nx = FIXED_ROWS + length(levels)
    profiles = supply(profiles, spec, atoms, model, freq; abund, bergfc, kw...)
o = differentiate(atoms, freq, model; bergfc, levels, scattering, bfinterp, profiles, sources...)
    (; χ, η, σ, dχ, dη, σₑ) = o
    boundary = bound(spec.object; kw...)
    radiation = solve(method, Angles(nμ), freq.ν, model.dm, model.temp, model.dens, χ, η, σ; boundary)

    # the Rosseland optical depth, and with it the depths of the two forms of the radiative equilibrium (ROSSTD); TLUSTY
    # takes it from the formal solutions of the lambda iterations, with Thomson scattering
    thomson = constants().THOMSON
    κ = map(1:nd) do id
        extinction = χ[:, id] .- model.elec[id] .* (σₑ .- thomson)
        first(average(freq.ν, freq.w, Continuum(extinction, η[:, id], σ[:, id]), model.temp[id])) / model.dens[id]
    end
    τ = zeros(nd)
    τ[1] = κ[1] * model.dm[1] / 2
    for id in 2:nd
        τ[id] = τ[id-1] + (model.dm[id] - model.dm[id-1]) / 2 * (κ[id] + κ[id-1])
    end
    reint, redif = forms === nothing ? divide(τ, τdiv, lowerboundary) : forms

    kinetics = spec.lte ? nothing :
               Kinetics(length(atoms.transitions), nx, length(levels), length(points), length(atoms.levels), nd)
    table = tabulate(atoms, freq; bfinterp)
    surveys = spec.lte ? nothing :
              [survey(atoms, table, model, id; bergfc, popzero2, previous, reference, zeroed, profiles) for id in 1:nd]
    index = spec.lte ? nothing : assign(levels, length(atoms.levels))

    e = Equilibrium(Linearized(nx, nd), Linearized(nx, nd), Linearized(nx, nd), zeros(2, nd), τ, reint, redif,
                    levels, points, radiation, kinetics)
    dS, dS₋ = zeros(nx, nd), zeros(nx)
    for ij in 1:nν
        if insorted(ij, points)                          # linearized frequencies enter the equations themselves
            kinetics === nothing ||
                add!(kinetics, atoms, table, ij, freq.w[ij], view(radiation.J, ij, :), surveys, nothing; bergfc, index,
     profiles)
            continue
        end
        χν, ην, σν = χ[ij, :], max.(η[ij, :], EMISSIVITY_FLOOR), σ[ij, :]
        J, fK, Λ = radiation.J[ij, :], radiation.fK[ij, :], radiation.Λ[ij, :]
        ∂χ, ∂η, q₀, fH = view(dχ, :, :, ij), view(dη, :, :, ij), radiation.q₀[ij], radiation.fH[ij]
        derive!(dS, dS₋, boundary, freq.ν[ij], lowerbc, model.dm, model.temp, model.dens, abund.wmm, χν, ην, σν, Λ, q₀,
                ∂χ, ∂η)
        add!(e, freq.w[ij], σₑ[ij], dS, dS₋, lowerbc, model.dm, model.dens, χν, ην, J, fK, Λ, fH, ∂χ, ∂η, model.elec)
        kinetics === nothing ||
            add!(kinetics, atoms, table, ij, freq.w[ij], J, surveys, (dS, Λ); bergfc, index, profiles)
    end
    if kinetics !== nothing
        invert!(kinetics, atoms, surveys)
        neglect!(kinetics, atoms, surveys; popzero2, zeroed)
        for (point, ij) in enumerate(points)
            add!(kinetics, atoms, table, ij, freq.w[ij], surveys, point; bergfc, index, profiles)
        end
    end
    for id in 1:nd
        e.density[1, id] *= abund.wmm[id] / model.dens[id]^2
        id > 1 && (e.density[2, id] *= abund.wmm[id-1] / model.dens[id-1]^2)
    end
    o, e
end
