# The Rybicki scheme of complete linearization (IFRYB = 1 of TLUSTY): the variables of an iteration are the temperatures
# alone. At each frequency the radiation field is eliminated from the equations through the tridiagonal matrices of the
# transfer equation (RYBMAT), what is left is a dense system for the temperature corrections of all depths (RYBSOL), and
# the other variables follow from the hydrostatic equilibrium (RYBCHN, RYBHEQ). The derivatives of the opacities with
# respect to the temperature are finite differences at the gas pressure of the model (OPACTR).

const RYBICKI_STEP = 1e-2          # relative displacement of the temperature for the derivatives (DELT of OPACTR)
const RADIATION_SCALE = 4          # the radiative force of the displaced model goes as the fourth power of the temperature
const THIRD = 1 / 3
const PRESSURE_FLOOR = 1e-3        # the least gas pressure, as a fraction of the weight of the gas above (Corrected)

"""
    Slope

The extinction, thermal emissivity and scattering coefficient per gram of a model, matrices (frequency, depth), and their
derivatives with respect to the temperature at constant gas pressure, `dχ`, `dη` and `dσ` (`ABSO1`, `EMIS1`, `SCAT1`,
`DABT1`, `DEMT1` and `DSCT1` of OPACTR).
"""
struct Slope{T<:Real}
    χ::Matrix{T}
    η::Matrix{T}
    σ::Matrix{T}
    dχ::Matrix{T}
    dη::Matrix{T}
    dσ::Matrix{T}
end

# the temperature that OPACTR divides the displacements by: that of the depth, but TLUSTY leaves in `T` the deepest one,
# the last that its loops set
unit(::Corrected, T::AbstractVector, id::Integer) = T[id]
unit(::Tlusty208, T::AbstractVector, id::Integer) = T[end]

# the gas pressure of the model displaced in temperature by the fraction δ: the radiative force follows the fourth power
# of the temperature (`grd` is the acceleration at the first depth and the flux difference elsewhere)
function displace(model::Model, grd::AbstractVector, gravity::Real, δ::Real)
    hydrostatic(model.dm, grd, gravity, fill(1 + RADIATION_SCALE * δ, length(model.dm)))
end

# The gas pressure from the surface down at which the weight of the gas balances the radiative force `grd`, scaled at each
# depth by `scale` (RYBHEQ, RYBCHN). TLUSTY lets it go negative when the force exceeds the gravity; the corrected behaviour
# keeps it above a fraction of the weight of the gas, as a model of that much radiation cannot be in equilibrium anyway.
function hydrostatic(dm::AbstractVector, grd::AbstractVector, gravity::Real, scale::AbstractVector)
    K = constants()
    pg = zeros(length(dm))
    for id in eachindex(dm)
        pg[id] = id == 1 ? dm[1] * (gravity - grd[1] * scale[1]) :
                 pg[id-1] + gravity * (dm[id] - dm[id-1]) - K.PCK * grd[id] * scale[id]
        pg[id] = least(behaviour(), pg[id], PRESSURE_FLOOR * gravity * dm[id])
    end
    pg
end

least(::Tlusty208, pg::Real, floor::Real) = pg
least(::Corrected, pg::Real, floor::Real) = max(pg, floor)

"""
    differentiate(Rybicki(), atoms, abund, table, model, grd, gravity; δ = RYBICKI_STEP, kw...) -> Slope

The opacities of a model and their derivatives with respect to the temperature, from the model with temperatures larger
by the fraction `δ` at the gas pressure that the radiative force `grd` gives it (`OPACTR`).
"""
function differentiate(atoms::Atoms, abund::Abundances, table::CrossSections, model::Model, grd::AbstractVector,
                       gravity::Real; δ::Real = RYBICKI_STEP, bergfc::Real = 1.0, popzero::Real = 1e-20,
                       sources...)
    K = constants()
    nd = length(model.dm)
    T = model.temp .* (1 + δ)
    pg = displace(model, grd, gravity, δ)
    elec, dens = similar(T), similar(T)
    for id in 1:nd
        N = pg[id] / (K.BOLTZMANN * T[id])
        ne, = neutralize(abund, id, T[id], N, model.elec[id] / N)
        elec[id], dens[id] = ne, abund.wmm[id] * (N - ne)
    end
    popul = reduce(hcat, [populate(atoms, abund, id, elec[id], T[id], dens[id] / abund.wmm[id]; bergfc, popzer = popzero)
                          for id in 1:nd])
    shifted = Model(model.dm, T, elec, dens; totn = model.totn, popul)
    χ, η, σ = opacify(atoms, table, model; bergfc, sources...)
    χ′, η′, σ′ = opacify(atoms, table, shifted; bergfc, sources...)
    ρ, ρ′ = reshape(model.dens, 1, nd), reshape(dens, 1, nd)
    τ = [δ * unit(behaviour(), model.temp, id) for id in 1:nd]'
    Slope(χ ./ ρ, η ./ ρ, σ ./ ρ, (χ′ ./ ρ′ .- χ ./ ρ) ./ τ, (η′ ./ ρ′ .- η ./ ρ) ./ τ, (σ′ ./ ρ′ .- σ ./ ρ) ./ τ)
end

# The matrices of one frequency (RYBMAT): the transfer equation R J = V_R - U ΔT with tridiagonal R (ra, rb, rc) and U
# (ua, ub, uc), and the radiative equilibrium in the integral and the differential forms, whose derivatives with respect
# to the temperature of the same and of the neighbouring depths go to `wm`, and whose right-hand sides to `wr`; `va`,
# `vb` and `vc` are the coefficients of the radiation field of the equilibrium. Only the second-order Feautrier scheme
# (`isplin = 0`) with the lower boundary of the Rybicki scheme is implemented.
struct Elements{T<:Real}
    ra::Vector{T}
    rb::Vector{T}
    rc::Vector{T}
    vr::Vector{T}
    ua::Vector{T}
    ub::Vector{T}
    uc::Vector{T}
    va::Vector{T}
    vb::Vector{T}
    vc::Vector{T}
end

Elements{T}(nd::Integer) where {T} = Elements([zeros(T, nd) for _ in 1:10]...)

function refill!(e::Elements, wm::AbstractMatrix, wr::AbstractVector, ν::Real, w::Real, J::AbstractVector,
                 fK::AbstractVector, fH::Real, fHlower::Real, q₀::Real, u₀::Real, abso, emis, scat, dabt, demt, dsct,
                 model::Model, reint::AbstractVector, redif::AbstractVector)
    K = constants()
    nd = length(model.dm)
    dm, T, ρ = model.dm, model.temp, model.dens
    foreach(v -> fill!(v, 0), (e.ra, e.rb, e.rc, e.vr, e.ua, e.ub, e.uc, e.va, e.vb, e.vc))

    # the surface
    ddm = (dm[2] - dm[1]) / 2
    dtm = 1 / ((abso[1] + abso[2]) * ddm)
    dtm2 = dtm * dtm
    alf = dtm * ddm
    fd = 2 * fH
    bet = -fd * J[1] * dtm                                  # no external radiation
    gam = (fK[1] * J[1] - fK[2] * J[2]) * 2 * dtm2
    s0 = (emis[1] + scat[1] * J[1]) / abso[1]
    c1 = alf * (2 * gam - bet)
    b1 = c1 - s0 / abso[1]
    unq = 1 + 2 * dtm * q₀
    e.rb[1] = -(1 + dtm * (fd + 2 * fK[1] * dtm)) + scat[1] / abso[1] * unq
    e.rc[1] = 2 * fK[2] * dtm2
    e.vr[1] = gam - bet + J[1] - s0 * unq
    e.ub[1] = b1 * dabt[1] + (demt[1] + dsct[1] * J[1]) / abso[1] * unq - emis[1] / abso[1]^2 * dabt[1] * 2 * dtm * q₀ +
              dtm * s0 * (u₀ * dm[1] * dabt[1] - 2 * q₀ * dtm * ddm * dabt[1])
    e.uc[1] = c1 * dabt[2] + 2 * dtm * q₀ * s0 * dtm * ddm * dabt[2]

    # between
    for id in 2:nd-1
        ddm, ddp = (dm[id] - dm[id-1]) / 2, (dm[id+1] - dm[id]) / 2
        dzm, dzp = abso[id] + abso[id-1], abso[id] + abso[id+1]
        dtaum, dtaup = dzm * ddm, dzp * ddp
        dtau0 = (dtaup + dtaum) / 2
        frd = fK[id] * J[id]
        alf1 = (frd - fK[id+1] * J[id+1]) / dtaup / dtau0
        gam1 = (frd - fK[id-1] * J[id-1]) / dtaum / dtau0
        bet1 = alf1 + gam1
        x1 = bet1 / 2 / dtau0
        a1 = (gam1 + x1 * dtaum) / dzm
        c1 = (alf1 + x1 * dtaup) / dzp
        b1 = a1 + c1
        s0 = (emis[id] + scat[id] * J[id]) / abso[id]
        b2 = 1 / abso[id]
        b1 -= b2 * s0
        e.ra[id] = fK[id-1] / dtaum / dtau0
        e.rb[id] = -fK[id] / dtau0 * (1 / dtaup + 1 / dtaum) - (1 - scat[id] / abso[id])
        e.rc[id] = fK[id+1] / dtaup / dtau0
        e.vr[id] = bet1 + (J[id] - s0)
        e.ua[id] = a1 * dabt[id-1]
        e.ub[id] = b1 * dabt[id] + b2 * (demt[id] + dsct[id] * J[id])
        e.uc[id] = c1 * dabt[id+1]
    end

    # the lower boundary
    id = nd
    ddm = (dm[id] - dm[id-1]) / 2
    T0, Tm = T[id], T[id-1]
    dtm = 1 / ((abso[id-1] + abso[id]) * ddm)
    pland, planm = planck(ν, T0), planck(ν, Tm)
    dpldt0, dpldtm = differentiate(planck, ν, T0), differentiate(planck, ν, Tm)
    gam = (fK[id] * J[id] - fK[id-1] * J[id-1] - THIRD * (pland - planm)) * dtm
    s0 = (emis[id] + scat[id] * J[id]) / abso[id]
    bs = 1 / dtm / 2
    bet = bs * (J[id] - s0)
    a1 = (gam - bet) * dtm * ddm
    b1 = a1 - bs * s0 / abso[id]
    e.ra[id] = fK[id-1] * dtm
    e.rb[id] = -fK[id] * dtm - bs * (1 - scat[id] / abso[id]) - fHlower
    e.vr[id] = gam + bet - pland / 2 + fHlower * J[id]
    e.ua[id] = a1 * dabt[id-1] - dpldtm * dtm * THIRD
    e.ub[id] = b1 * dabt[id] + bs * (demt[id] + dsct[id] * J[id]) / abso[id] + (1 / 2 + THIRD * dtm) * dpldt0

    # the radiative equilibrium: the integral form
    for id in 1:nd
        reint[id] > 0 || continue
        heat = abso[id] - scat[id]
        dheat = (dabt[id] - dsct[id]) * J[id]
        wdr = w * ρ[id] * reint[id]
        e.vb[id] = heat * wdr
        wm[id, id] += (dheat - demt[id]) * wdr
        wr[id] -= (heat * J[id] - emis[id]) * wdr
    end

    # and the differential form
    if redif[1] > 0
        wf = w * fH * redif[1]
        e.vb[1] += wf
        wr[1] -= wf * J[1]
    end
    for id in 2:nd
        redif[id] > 0 || continue
        ddm = (dm[id] - dm[id-1]) / 2
        dtaum = (abso[id] + abso[id-1]) * ddm
        frd = fK[id] * J[id] - fK[id-1] * J[id-1]
        gamr = frd / dtaum * redif[id]
        a1 = gamr / (abso[id] + abso[id-1])
        e.va[id] = -w * fK[id-1] / dtaum * redif[id]
        e.vb[id] += w * fK[id] / dtaum * redif[id]
        wm[id, id-1] -= a1 * w * dabt[id-1]
        wm[id, id] -= a1 * w * dabt[id]
        wr[id] -= w * gamr
    end
    e
end

# the dense system for the temperature corrections that the elimination of the radiation field leaves, before the
# derivatives of the approximate lambda operator (RYBENE) are added
function eliminate(freq::Frequencies, model::Model, slope::Slope, radiation::Radiation, reint, redif, angles)
    nd, nν = length(model.dm), length(freq.ν)
    wm, wr = zeros(nd, nd), zeros(nd)
    vau, val = zeros(nd, nd), zeros(nd)
    e = Elements{Float64}(nd)
    for j in 1:nν
        ν = freq.ν[j]
        T = model.temp
        plan = [planck(ν, t) for t in T]
        dplan = [differentiate(planck, ν, t) for t in T]
        abso, emis, scat = slope.χ[j, :], slope.η[j, :], slope.σ[j, :]
        dabt, dsct = slope.dχ[j, :], slope.dσ[j, :]
        demt = (dabt .- dsct) .* plan .+ (abso .- scat) .* dplan
        κ = abso[1]
        τ₀ = κ * model.dm[1] / 2
        u₀ = sum(angles.w .* exp.(-τ₀ ./ angles.μ))
        refill!(e, wm, wr, ν, freq.w[j], view(radiation.J, j, :), view(radiation.fK, j, :), radiation.fH[j],
                radiation.fHlower[j], radiation.q₀[j], u₀, abso, emis, scat, dabt, demt, dsct, model, reint, redif)
        R = Tridiagonal(e.ra[2:end], e.rb, e.rc[1:end-1])
        U = Tridiagonal(e.ua[2:end], e.ub, e.uc[1:end-1])
        V = Tridiagonal(e.va[2:end], e.vb, e.vc[1:end-1])
        val .+= V * (R \ e.vr)
        vau .+= V * (R \ Matrix(U))
    end
    wm, wr, vau, val
end

"""
    accelerate(freq, χ, radiation, model) -> Vector

The radiative acceleration at the first depth point and the difference of the radiation pressures of two neighbouring
points at the others, as `RYBHEQ` of TLUSTY has them in `GRD`: the first in cm s⁻², the others in erg cm⁻² s⁻¹ Hz.
"""
function accelerate(freq::Frequencies, χ::AbstractMatrix, radiation::Radiation, model::Model)
    nd = length(model.dm)
    grd = zeros(nd)
    @views grd[1] = constants().PCK * sum(freq.w .* χ[:, 1] .* radiation.fH .* radiation.J[:, 1]) / model.dens[1]
    for id in 2:nd
        @views grd[id] = sum(freq.w .* (radiation.fK[:, id] .* radiation.J[:, id] .- radiation.fK[:, id-1] .* radiation.J[:, id-1]))
    end
    grd
end

"""
    support(atoms, abund, model, grd, gravity; bergfc, popzero) -> Model

The model of the same temperatures in hydrostatic equilibrium with the radiative acceleration `grd` (the gas pressure
from the surface down), with the electron and mass densities and the LTE populations that follow (`RYBHEQ`).
"""
function support(atoms::Atoms, abund::Abundances, model::Model, grd::AbstractVector, gravity::Real;
                 bergfc::Real = 1.0, popzero::Real = 1e-20)
    K = constants()
    nd = length(model.dm)
    pg = hydrostatic(model.dm, grd, gravity, ones(nd))
    elec, dens = zeros(nd), zeros(nd)
    for id in 1:nd
        N = pg[id] / (K.BOLTZMANN * model.temp[id])
        ne, = neutralize(abund, id, model.temp[id], N, model.elec[id] / N)
        elec[id], dens[id] = ne, abund.wmm[id] * (N - ne)
    end
    popul = reduce(hcat, [populate(atoms, abund, id, elec[id], model.temp[id], dens[id] / abund.wmm[id]; bergfc,
                                   popzer = popzero) for id in 1:nd])
    Model(model.dm, model.temp, elec, dens; model.totn, model.zd, popul)
end

# TLUSTY takes the extrapolated temperatures as they come, which can leave the range of its partition functions; the
# corrected behaviour keeps them within the factor `limit` of the temperatures of the iteration
bound(::Tlusty208, new::AbstractVector, old::AbstractVector, limit::Real) = new
bound(::Corrected, new::AbstractVector, old::AbstractVector, limit::Real) = clamp.(new, old ./ limit, old .* limit)

const RADIATION_CLAMP = 0.2       # the largest relative change of the temperature that scales the radiative force (RYBCHN)

"""
    Rybicki()

The scheme of complete linearization with the temperature as the only variable: the radiation field is eliminated at each
frequency and the densities follow from the hydrostatic equilibrium (`ifryb = 1` of TLUSTY). `converge(Rybicki(), …)`
takes the arguments of [`converge`](@ref) for an LTE stellar atmosphere without lines.
"""
struct Rybicki end

# the extinction, emissivity, scattering and radiation field of a model
function observe(atoms::Atoms, table, model::Model, angles::Angles, boundary; bergfc::Real, sources...)
    χ, η, σ = opacify(atoms, table, model; bergfc, sources...)
    χ, η, σ, solve(Feautrier(), angles, table.ν, model.dm, model.temp, model.dens, χ, η, σ; boundary)
end

# the model of the temperatures that the corrections `change` give (at most by the factor `limittemp`), with the gas
# pressures of the hydrostatic equilibrium of the radiative force `grd`, which follows the fourth power of the temperature
# up to the change `RADIATION_CLAMP`, and the electron and mass densities that go with them (`RYBCHN`); the populations are
# those of the old model; and the largest relative change that was asked for
function advance(abund::Abundances, model::Model, grd::AbstractVector, gravity::Real, change::AbstractVector;
                 limittemp::Real)
    K = constants()
    nd = length(model.dm)
    above, below = limittemp - 1, 1 / limittemp - 1
    T = similar(model.temp)
    largest = 0.0
    for id in nd:-1:1
        relative = change[id] / model.temp[id]
        T[id] = model.temp[id] * (1 + clamp(relative, below, above))
        largest = max(largest, abs(relative))
    end
    scale = [1 + RADIATION_SCALE * clamp(T[id] / model.temp[id] - 1, -RADIATION_CLAMP, RADIATION_CLAMP) for id in 1:nd]
    pg, elec, dens = hydrostatic(model.dm, grd, gravity, scale), zeros(nd), zeros(nd)
    for id in 1:nd
        N = pg[id] / (K.BOLTZMANN * T[id])
        ne, = neutralize(abund, id, T[id], N, model.elec[id] / N)
        elec[id], dens[id] = ne, abund.wmm[id] * (N - ne)
    end
    Model(model.dm, T, elec, dens; model.totn, model.zd, popul = model.popul), largest
end

"""
    converge(Rybicki(), spec, atoms, abund, model, freq; niter, Δmax, limittemp, ngstart, ngstep, …) -> Convergence

The iterations of the Rybicki scheme from the LTE `model` to a converged one, as the main program of TLUSTY runs them
with `ifryb = 1`: in each the model is brought into hydrostatic equilibrium with the radiative force of its radiation
field (`RYBHEQ`), the temperature corrections follow from the elimination of the radiation field at all frequencies
(`RYBSOL`), and the model of the new temperatures follows from the hydrostatic equilibrium (`RYBCHN`). The iterations
from the `ngstart`-th, and every `ngstep`-th after, start from the temperatures extrapolated from the last four.
"""
function converge(::Rybicki, spec::Spec, atoms::Atoms, abund::Abundances, model::Model, freq::Frequencies;
                  niter::Integer = 30, Δmax::Real = 1e-3, limittemp::Real = 1.25, ngstart::Integer = 7,
                  ngstep::Integer = 4, nμ::Integer = 3, bergfc::Real = 1.0, popzero::Real = 1e-20, τdiv::Real = 0.5,
                  ifmoff::Integer = 0, hminus::Integer = 1, heminus::Integer = 1, rayleighH::Integer = 1,
                  rayleighHe::Integer = 1, h2plus::Integer = 1, δ::Real = RYBICKI_STEP, hmix::Real = -1.0,
                  τ₁::Real = 1e-7, kw...)
    spec.lte || throw(ArgumentError("the Rybicki scheme is implemented for LTE models only"))
    spec.object isa Star || throw(ArgumentError("the Rybicki scheme is implemented for stars only"))
    sources = choose(spec; bergfc, ifmoff, hminus, heminus, rayleighH, rayleighHe, h2plus)
    table = tabulate(atoms, freq)
    angles, boundary, gravity = Angles(nμ), bound(spec.object; kw...), weigh(spec.object)
    nd = length(model.dm)
    K = constants()
    flux = K.SIG4P * spec.object.teff^4
    # the total pressure of the grey model, which TLUSTY keeps (PZEVAL): the weight of the gas and the radiation pressure
    # at the surface
    ptotal = gravity .* model.dm .+ K.RADCON * spec.object.teff^4 * (1 / EDDINGTON_FACTOR + τ₁)
    history = Iteration{Float64}[]
    past = Vector{Float64}[]
    forms = taurs = nothing
    converged = false
    for i in 1:niter
        extrapolated = isaccelerated(i; ngstart, ngstep) && length(past) >= 3
        if extrapolated
            T = bound(behaviour(), extrapolate(model.temp, past[end], past[end-1], past[end-2]), model.temp, limittemp)
            model = Model(model.dm, T, model.elec, model.dens; model.totn, model.zd, popul = model.popul)
        else
            push!(past, copy(model.temp))
            length(past) > 3 && popfirst!(past)
        end
        # RESOLV: the hydrostatic equilibrium with the radiative force of the model, then its populations
        χ, _, _, radiation = observe(atoms, table, model, angles, boundary; bergfc, sources...)
        model = support(atoms, abund, model, accelerate(freq, χ, radiation, model), gravity; bergfc, popzero)
        χ, η, σ, radiation = observe(atoms, table, model, angles, boundary; bergfc, sources...)
        grd = accelerate(freq, χ, radiation, model)
        slope = differentiate(atoms, abund, table, model, grd, gravity; δ, bergfc, popzero, sources...)
        κ = [first(average(freq.ν, freq.w, Continuum(χ[:, id], η[:, id], σ[:, id]), model.temp[id])) / model.dens[id]
             for id in 1:nd]
        if forms === nothing         # the Rosseland depths and the forms of the equilibrium of the first iteration are kept
            τ = zeros(nd)
            τ[1] = κ[1] * model.dm[1] / 2
            for id in 2:nd
                τ[id] = τ[id-1] + (model.dm[id] - model.dm[id-1]) / 2 * (κ[id] + κ[id-1])
            end
            forms, taurs = divide(τ, τdiv, 0), τ
        end
        reint, redif = forms
        # RYBSOL
        wm, wr, vau, val = eliminate(freq, model, slope, radiation, reint, redif, angles)
        wr .+= flux .* redif
        convect!(wm, wr, model, abund, ptotal, pressure(freq, radiation), κ, taurs, reint, redif, gravity, flux; hmix, kw...)
        change = equilibrate(wm .- vau, wr .- val)
        model, largest = advance(abund, model, grd, gravity, change; limittemp)
        push!(history, Iteration{Float64}(largest, largest, false, extrapolated))
        converged = largest <= Δmax
        converged && break
    end
    χ, _, _, radiation = observe(atoms, table, model, angles, boundary; bergfc, sources...)
    model = support(atoms, abund, model, accelerate(freq, χ, radiation, model), gravity; bergfc, popzero)
    Convergence(model, solve(Feautrier(), spec, atoms, model, freq; abund, bergfc), history, converged)
end

# the solution of A x = b after scaling the rows and then the columns of A to the same largest element: the rows of the
# system of the Rybicki scheme differ by some twenty orders of magnitude between the surface and the deep layers
function equilibrate(A::AbstractMatrix, b::AbstractVector)
    r = 1 ./ maximum(abs, A; dims = 2)
    B = r .* A
    c = 1 ./ maximum(abs, B; dims = 1)
    vec(c) .* ((B .* c) \ (vec(r) .* b))
end

# the radiation pressure at every depth, in dynes (`PRADT` of TLUSTY, which keeps it without the factor 4π/c)
function pressure(freq::Frequencies, radiation::Radiation)
    pra = zeros(size(radiation.J, 2))
    for id in eachindex(pra), j in eachindex(freq.w)
        pra[id] += freq.w[j] * radiation.fK[j, id] * radiation.J[j, id]
    end
    constants().PCK .* pra
end

"""
    convect!(wm, wr, model, abund, ptotal, pradt, abrosd, reint, redif, gravity, flux; hmix, topdepth, dert, ...)

Add the convective flux and its derivatives with respect to the temperatures of a layer and of its neighbours to the
radiative equilibrium rows `wm` and `wr` of the Rybicki scheme from the depth `topdepth` on, in its integral (`reint`) and
differential (`redif`) forms (the second part of `RYBENE`). `ptotal` and `pradt` are the total and radiation pressures,
`abrosd` the Rosseland mean opacity per gram and `flux` the flux of the star.
"""
function convect!(wm::AbstractMatrix, wr::AbstractVector, model::Model, abund::Abundances, ptotal::AbstractVector,
                  pradt::AbstractVector, abrosd::AbstractVector, taurs::AbstractVector, reint::AbstractVector, redif::AbstractVector,
                  gravity::Real, flux::Real; hmix::Real, topdepth::Integer = 31, dert::Real = 0.01, mltype::Integer = 1,
                  δTderiv::Real = 0.01, δP::Real = 0.01, entropy::Integer = 1, kw...)
    hmix > 0 || return wm, wr, zeros(length(model.dm))
    nd = length(model.dm)
    T, ρ, dm = model.temp, model.dens, model.dm
    aconml, bconml, cconml = mix(mltype)
    flxc = zeros(nd)
    anerel(id) = model.elec[id] / (ρ[id] / abund.wmm[id] + model.elec[id])
    mixing(id, t0, p0, pr0, ab0, dlt) = mix(abund, id, t0, p0, p0 - pr0, pr0, ab0, dlt; hmix, grav = gravity, flux, aconml,
                                           bconml, cconml, dift = δTderiv, difp = δP, ifentr = entropy,
                                           anerel = anerel(id), tau = taurs[id])
    for id in topdepth:nd
        Tid, P, Tm, Pm = T[id], ptotal[id], T[id-1], ptotal[id-1]
        pr0 = sqrt(pradt[id] * pradt[id-1])
        t0, p0, ab0 = sqrt(Tid * Tm), sqrt(P * Pm), sqrt(abrosd[id] * abrosd[id-1])
        dlp = 1 / log(P / Pm)
        dlt = log(Tid / Tm) * dlp
        ddt0, ddtm = dlp / Tid, -dlp / Tm
        m = mixing(id, t0, p0, pr0, ab0, dlt)
        flxc[id] = m.flxcnv
        dhcdd = 0.0
        if m.excess > 0
            bb = m.b / 2
            dhcdd = 1.5 / m.excess * m.flxcnv * (1 - bb / sqrt(bb * bb + (dlt - m.grdadb)))
        end
        m1 = mixing(id, (1 + dert) * t0, p0, pr0, ab0, dlt)
        dhcdt0 = (m1.flxcnv - m.flxcnv) * 0.5 / dert
        dhcdt = dhcdt0 / Tid + dhcdd * ddt0
        dhcdtm = dhcdt0 / Tm + dhcdd * ddtm
        if redif[id] > 0
            wm[id, id-1] += dhcdtm * redif[id]
            wm[id, id] += dhcdt * redif[id]
            wr[id] -= flxc[id] * redif[id]
        end
        reint[id] > 0 || continue
        if id < nd
            Tp, Pp = T[id+1], ptotal[id+1]
            t0, p0, ab0 = sqrt(Tid * Tp), sqrt(P * Pp), sqrt(abrosd[id] * abrosd[id+1])
            dlp = 1 / log(Pp / P)
            dlt = log(Tp / Tid) * dlp
            ddtp0, ddtpm = dlp / Tp, -dlp / Tid
            m = mixing(id, t0, p0, pr0, ab0, dlt)
            dhcddp = m.excess > 0 ? 1.5 / m.excess * m.flxcnv : 0.0
            m1 = mixing(id, 1.001 * t0, p0, pr0, ab0, dlt)
            dhcdt0 = (m1.flxcnv - m.flxcnv) * 500
            dhcdtp = dhcdt0 / Tp + dhcddp * ddtp0
            dhcdtu = dhcdt0 / Tid + dhcddp * ddtpm
            rdelm = ρ[id] / ((dm[id+1] - dm[id-1]) / 2) * reint[id]
            wm[id, id-1] -= rdelm * dhcdtm
            wm[id, id] += rdelm * (dhcdtp - dhcdtu)
            wm[id, id+1] += rdelm * dhcdtp
            wr[id] -= rdelm * (m.flxcnv - flxc[id])
        else
            Tp, Pp = T[id-2], ptotal[id-2]
            t0, p0, ab0 = sqrt(Tid * Tp), sqrt(P * Pp), sqrt(abrosd[id] * abrosd[id-2])
            dlp = 1 / log(Pp / P)
            dlt = log(Tp / Tid) * dlp
            ddtp0 = dlp / Tp
            m = mixing(id, t0, p0, pr0, ab0, dlt)
            m.flxcnv > 0 || continue
            dhcddp = m.excess > 0 ? 1.5 / m.excess * m.flxcnv : 0.0
            m1 = mixing(id, 1.001 * t0, p0, pr0, ab0, dlt)
            dhcdtp = (m1.flxcnv - m.flxcnv) * 1e3 / t0 * 0.5 + dhcddp * ddtp0
            rdelm = ρ[id] / ((dm[id] - dm[id-2]) / 2) * reint[id]
            wm[id, id-1] += rdelm * (dhcdt - dhcdtp)
            wm[id, id] += rdelm * dhcdt
            wr[id] -= rdelm * (flxc[id] - m.flxcnv)
        end
    end
    wm, wr, flxc
end
