# The temperature correction of Unsöld and Lucy for a model out of LTE, after Werner and Dreizler (subroutine LUCY of
# TLUSTY, `itlucy`). It follows each Λ iteration: the radiation field of the model gives the change of temperature that
# its imbalance of heating and cooling and its error in the flux ask for, and the populations follow the new
# temperature, with the electron and mass densities held.

const LUCY_PLANCK = 16              # dB/dT = 16 σ/4π T³ of the integrated Planck function

# The optical depth scale of the formal solutions. LUCY does not set it (ABSOT), so TLUSTY solves every frequency with
# that of the last frequency whose opacities it computed: the last of the grid, for the model that entered the Λ
# iteration. It also leaves the Rayleigh scattering out of the extinction (OPACFL), though not out of the scattering.
struct Scale{V}
    χ::V                            # the extinction at the last frequency, per cm, or nothing: each frequency its own
end

rescale(::Behaviour, spec, atoms, table, model; kw...) = Scale(nothing)
rescale(::Tlusty208, spec, atoms, table, model; kw...) =
    Scale(first(opacify(spec, atoms, table, model; kw...))[end, :])

# the radiation field and the extinction of the sums, from the opacities of a model
function illuminate(s::Scale{Nothing}, angles::Angles, ν, model::Model, χ, η, σ, boundary)
    solve(Feautrier(), angles, ν, model.dm, model.temp, model.dens, χ, η, σ; boundary), χ
end

function illuminate(s::Scale, angles::Angles, ν, model::Model, χ, η, σ, boundary)
    κ = χ .- σ .+ (constants().THOMSON .* model.elec)'
    q = s.χ' ./ κ                    # the same source function on the depth scale of s.χ
    solve(Feautrier(), angles, ν, model.dm, model.temp, model.dens, κ .* q, η .* q, σ .* q; boundary), κ
end

# the term of the integral of the flux error that the depth `id` adds, of the integrand g at the depth points. The fluxes
# of TLUSTY are those between a point and the one above it, but it integrates over the interval below the point.
increment(::Behaviour, m::AbstractVector, g::AbstractVector, id::Integer) = (m[id] - m[id-1]) * g[id]
increment(::Tlusty208, m::AbstractVector, g::AbstractVector, id::Integer) =
    id == length(m) ? zero(eltype(g)) : (m[id+1] - m[id]) / 2 * (g[id] + g[id+1])

"""
    correct(model, ν, w, radiation, χ, η, σ, flux) -> Vector

The changes of temperature of the Unsöld-Lucy procedure at the depths of the `model`, from the `radiation` field at the
frequencies `ν` with quadrature weights `w`, the extinction `χ`, the thermal emission `η` and the scattering `σ`,
matrices (frequency, depth) per cm, and the Eddington flux `flux` that the model is to carry.
"""
function correct(model::Model, ν::AbstractVector, w::AbstractVector, radiation::Radiation, χ::AbstractMatrix,
                 η::AbstractMatrix, σ::AbstractMatrix, flux::Real)
    K = constants()
    m, T, ρ = model.dm, model.temp, model.dens
    nd = length(m)
    J, fK, fH = radiation.J, radiation.fK, radiation.fH
    # at each depth: the net heating, the integrals of κB, B, J and K, and the flux and its integral with the extinction
    heat, κB, ∫B, ∫J, ∫K, H, χH = ntuple(_ -> zeros(nd), 7)
    surface = zero(flux)
    for ij in eachindex(ν)
        for id in 1:nd
            κ = χ[ij, id] - σ[ij, id]                  # true absorption
            B = K.BN * (ν[ij] * FREQUENCY_UNIT)^3 / (exp(K.HK * ν[ij] / T[id]) - 1)
            heat[id] += w[ij] * (κ * J[ij, id] - η[ij, id])
            κB[id] += w[ij] * κ * B
            ∫B[id] += w[ij] * B
            ∫J[id] += w[ij] * J[ij, id]
            ∫K[id] += w[ij] * fK[ij, id] * J[ij, id]
        end
        F = fH[ij] * J[ij, 1]
        surface += w[ij] * F
        H[1] += w[ij] * F
        χH[1] += w[ij] * χ[ij, 1] * F
        for id in 2:nd
            Δτ = (m[id] - m[id-1]) / 2 * (χ[ij, id] / ρ[id] + χ[ij, id-1] / ρ[id-1])
            F = (J[ij, id] * fK[ij, id] - J[ij, id-1] * fK[ij, id-1]) / Δτ
            H[id] += w[ij] * F
            χH[id] += w[ij] * (χ[ij, id] + χ[ij, id-1]) / 2 * F
        end
    end
    h = surface / ∫J[1]                                # the surface Eddington factor H/J
    H[nd] = flux
    κP = κB ./ ∫B
    κJ = (heat .+ κB) ./ ∫J
    f = ∫K ./ ∫J
    ΔH = flux .- H
    g = χH ./ H .* ΔH ./ ρ
    heat[nd] = heat[nd-1] = 0
    X = f[1] / h * ΔH[1]
    ΔT = zeros(nd)
    for id in 1:nd
        id > 1 && (X += increment(behaviour(), m, g, id))
        ΔT[id] = (heat[id] + κJ[id] / f[id] * X) / (LUCY_PLANCK * K.SIG4P * T[id]^3 * κP[id])
    end
    ΔT
end

# the populations of a model whose temperatures have changed: in LTE, or out of LTE in statistical equilibrium with the
# radiative rates of the latest Λ iteration
repopulate(::Thermal, atoms::Atoms, abund::Abundances, model::Model; bergfc, popzero, kw...) =
    occupy(atoms, abund, model; bergfc, popzero)

function repopulate(s::Statistical, atoms::Atoms, abund::Abundances, model::Model; bergfc, popzero, reused, kept,
                    zeroing, profiles, kw...)
    rates = restate(s.rates, atoms, s.entering, model; bergfc)
    zeroed = zeroing ? nothing : s.zeroed
    popul = populate(atoms, abund, model, rates; kw..., bergfc, profiles, zeroed,
                     reference = reused ? s.reference : model.popul, popzero = kept ? popzero : 0.0)
    kept && !zeroing && (s.zeroed .|= popul .== 0)
    Model(model, popul)
end

# How many corrections follow each Λ iteration after iteration `i`, whose largest relative change of temperature was
# `change`. The correction and the equations of an iteration discretize the radiative equilibrium differently, so that
# with the corrections kept on each undoes the other, and the changes stay at some 1e-3 to 1e-2 (at the H-He models).
# `Corrected()` therefore makes them only until the temperatures have nearly settled, and in no iteration from `ngstart`
# on, where the extrapolations begin. TLUSTY makes them in every iteration.
retain(::Tlusty208, nlucy::Integer, i::Integer, change::Real; ngstart::Integer, Δmaxtemp::Real) = nlucy
retain(::Behaviour, nlucy::Integer, i::Integer, change::Real; ngstart::Integer, Δmaxtemp::Real) =
    change < Δmaxtemp || 0 < ngstart <= i + 1 ? zero(nlucy) : nlucy

# The model after `nlucy` corrections of its temperature. `entering` is the model that the latest Λ iteration started
# from. From the correction `ngtemp` on, and every `ngtempstep` after it, the temperatures are extrapolated (Ng) from
# the latest four. With `Corrected()` a temperature changes by no more than the factor `limittemp` in one correction.
function correct!(s::Populations, spec::Spec, atoms::Atoms, abund::Abundances, model::Model, freq::Frequencies;
                  nlucy::Integer, entering::Model, ngtemp::Integer = 7, ngtempstep::Integer = 4,
                  limittemp::Real = 1.25, nμ::Integer = 3, bergfc::Real = 1.0, popzero::Real = 1e-20,
                  profiles::Union{Nothing,LineProfiles} = nothing, hydrocorr::Bool = false, bfinterp::Bool = true, kw...)
    spec.object isa Star || throw(ArgumentError("the temperature correction (nlucy) is for stars: it keeps the flux " *
                                                "the same at all depths"))
    abund.molecules && throw(ArgumentError("the temperature correction (nlucy) is not implemented with molecules"))
    hydrocorr && throw(ArgumentError("the hydrostatic correction of the densities (ihecor) is not implemented"))
    ngtemp >= NG_EARLIEST || throw(ArgumentError("the extrapolation needs $NG_EARLIEST corrections: ngtemp = $ngtemp"))
    table = tabulate(atoms, freq; bfinterp, ξ = get(kw, :ξ, 0.0))
    angles, boundary = Angles(nμ), bound(spec.object; kw...)
    flux = constants().SIG4P * spec.object.teff^4
    opacities(model, shapes) = (; kw..., nμ, bergfc, profiles = shapes, abund)
    shine(model) = supply(profiles, spec, atoms, model, freq; kw..., abund, bergfc)
    scale = rescale(behaviour(), spec, atoms, table, entering; opacities(entering, shine(entering))...)
    past = Vector{eltype(model.temp)}[]
    for k in 1:nlucy
        shapes = shine(model)
        χ, η, σ = opacify(spec, atoms, table, model; opacities(model, shapes)...)
        radiation, κ = illuminate(scale, angles, freq.ν, model, χ, η, σ, boundary)
        T = model.temp .+ correct(model, freq.ν, freq.w, radiation, κ, η, σ, flux)
        T = bound(behaviour(), T, model.temp, limittemp)
        if isaccelerated(k; ngstart = ngtemp, ngstep = ngtempstep) && length(past) == 3
            T = bound(behaviour(), extrapolate(T, past[3], past[2], past[1]), T, limittemp)
        else
            push!(past, T)
            length(past) > 3 && popfirst!(past)
        end
        model = Model(model.dm, T, model.elec, model.dens; model.totn, model.zd, popul = model.popul)
        model = repopulate(s, atoms, abund, model; kw..., bergfc, popzero, profiles = shapes)
    end
    model
end
