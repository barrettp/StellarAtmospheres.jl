# The Rybicki scheme of complete linearization (IFRYB = 1 of TLUSTY): the variables of an iteration are the temperatures
# alone. At each frequency the radiation field is eliminated from the equations through the tridiagonal matrices of the
# transfer equation (RYBMAT), what is left is a dense system for the temperature corrections of all depths (RYBSOL), and
# the other variables follow from the hydrostatic equilibrium (RYBCHN, RYBHEQ). The derivatives of the opacities with
# respect to the temperature are finite differences at the gas pressure of the model (OPACTR).

const RYBICKI_STEP = 1e-2          # relative displacement of the temperature for the derivatives (DELT of OPACTR)
const LOWER_STEP = 0.001           # the relative step in temperature at the lower face (RYBENE)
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

# the populations of a model: in LTE those of its temperature and densities, out of LTE those in statistical equilibrium
# with the latest radiative rates, and the collisional ones of the model that those belong to
occupy(::Thermal, atoms::Atoms, abund::Abundances, model::Model; bergfc::Real, popzero::Real) =
    occupy(atoms, abund, model; bergfc, popzero)

function occupy(s::Statistical, atoms::Atoms, abund::Abundances, model::Model; bergfc::Real, popzero::Real,
                profiles::Union{Nothing,LineProfiles} = nothing)
    rates = restate(s.rates, atoms, s.entering, model; bergfc)
    Model(model, populate(atoms, abund, model, rates; bergfc, popzero = 0.0, colliders = s.entering, zeroed = s.zeroed,
                          profiles))
end

# The LTE populations that start a model out of LTE which has none (INPMOD). TLUSTY takes them from its rate matrix,
# which in LTE has no equation for the ionization of the reference level: each element starts with the levels above its
# reference level empty, and their lines without opacity in the first Λ iteration.
strand(::Behaviour, ::Populations, atoms::Atoms, model::Model) = model

function strand(::Tlusty, ::Statistical, atoms::Atoms, model::Model)
    popul = copy(model.popul)
    for chain in group(atoms), id in eachindex(model.dm)
        span = first(chain).nfirst:last(chain).nnext
        # the reference level: the most populated ground level of an ion (REFLEV)
        ref = argmax(level -> popul[level, id], (map(ion -> ion.nfirst, chain)..., last(span)))
        kept = first(span):ref
        popul[kept, id] .*= sum(view(popul, span, id)) / sum(view(popul, kept, id))
        popul[ref+1:last(span), id] .= 0.0
    end
    Model(model, popul)
end

# The composition of the model that the iterations start from. TLUSTY reads a start model out of LTE before it switches
# particle conservation off for this scheme (INPMOD), so from then on the mean mass is that of the molecules of the
# start model (`conserve`); in LTE it stays that of the atoms. With a held structure the conservation is off before the
# model is read, and the mean mass stays that of the atoms too.
acquire(b::Behaviour, ::Populations, abund::Abundances, atoms::Atoms, model::Model; conserve::Bool = conserves(b, 1)) =
    react!(Composition(abund; conserve), atoms, model)

function acquire(b::Tlusty, ::Statistical, abund::Abundances, atoms::Atoms, model::Model; conserve::Bool = true)
    s = Composition(abund; conserve)
    for id in eachindex(model.dm)
        T, ne = model.temp[id], model.elec[id]
        N = hasmolecules(model) ? model.totn[id] : model.dens[id] / s.abund.wmm[id] + ne
        react!(s, atoms, id, T, N, ne / N)
    end
    Composition(s.abund, s.neutrals, s.pressures, conserves(b, 1))
end

# the line profiles that the statistical equilibrium takes: LTE needs none
lineset(::Thermal, lines) = (;)
lineset(::Statistical, lines) = (; profiles = lines)

# keep the levels that the first iterations leave empty (IPZERO)
remember!(::Thermal, model::Model) = nothing
remember!(s::Statistical, model::Model) = (s.zeroed = model.popul .== 0)

# The radiative rates of the model `from` in the state of the model `to`. TLUSTY keeps the downward rates without the
# factor of detailed balance (RRD), and RATMAT multiplies them by that of the state at hand.
function restate(r::Rates, atoms::Atoms, from::Model, to::Model; bergfc::Real)
    down = copy(r.down)
    for id in eachindex(to.dm)
        factor = map((from, to)) do m
            T, ne = m.temp[id], m.elec[id]
            wnhint = last(weigh(atoms, ne, T; bergfc, perturbers = perturb(Structure, atoms, m, id)))
            sbf, _, g = balance(atoms, ne, T, wnhint)
            [invert(atoms, t, T, ne, sbf, g) for t in atoms.transitions]
        end
        for k in axes(down, 1)
            down[k, id] == 0 || (down[k, id] *= factor[2][k] / factor[1][k])
        end
    end
    Rates(r.up, down)
end

# The populations of the model displaced in temperature (OPACTR). Out of LTE with molecules they are in statistical
# equilibrium with the radiative rates of the model; without molecules they keep the departures of the model from LTE.
disturb(::Thermal, atoms::Atoms, abund::Abundances, model::Model, original::Abundances, shifted::Model; bergfc::Real,
        popzero::Real) = occupy(atoms, abund, shifted; bergfc, popzero).popul

function disturb(s::Statistical, atoms::Atoms, abund::Abundances, model::Model, original::Abundances, shifted::Model;
                 bergfc::Real, popzero::Real)
    abund.molecules && return occupy(s, atoms, abund, shifted; bergfc, popzero).popul
    now = occupy(atoms, abund, shifted; bergfc, popzero).popul
    before = occupy(atoms, original, model; bergfc, popzero).popul
    map((n, p, q) -> q > 0 ? n * p / q : n, now, model.popul, before)
end

# Whether the emissivity follows the temperature as that of a gas in LTE, through the Planck function, or as the
# populations of the displaced model give it. TLUSTY takes the first with molecules, out of LTE too, and so does
# `Corrected()`: it sets only the matrix of an iteration, and with the exact derivative the iterations diverge.
planckian(::Thermal, molecules::Bool) = true
planckian(::Statistical, molecules::Bool) = molecules

# the temperature that OPACTR divides the displacements by: that of the depth, but TLUSTY leaves in `T` the deepest one,
# the last that its loops set
unit(::Behaviour, T::AbstractVector, id::Integer) = T[id]
unit(::Tlusty208, T::AbstractVector, id::Integer) = T[end]

# the behaviour that this divisor follows. It sets only the matrix of an iteration, not the model that it converges to.
# With molecules, and with an opacity table, the steps of the exact derivatives overshoot from the grey model and the
# iterations diverge, and TLUSTY's divisor, which makes the derivatives of the upper depths smaller, lets them converge
scaling(::CrossSections, b::Behaviour, molecules::Bool) = molecules ? Tlusty208() : b
scaling(::TableSections, b::Behaviour, molecules::Bool) = Tlusty208()
scaling(::CrossSections, b::Tlusty302, molecules::Bool) = b
scaling(::TableSections, b::Tlusty302, molecules::Bool) = b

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

least(::Tlusty, pg::Real, floor::Real) = pg
least(::Corrected, pg::Real, floor::Real) = max(pg, floor)

"""
    differentiate(Rybicki(), atoms, abund, table, model, grd, gravity; δ = RYBICKI_STEP, kw...) -> Slope

The opacities of a model and their derivatives with respect to the temperature, from the model with temperatures larger
by the fraction `δ` at the gas pressure that the radiative force `grd` gives it (`OPACTR`). The populations of the
displaced model are those that `populations` gives: of LTE, or following the departures or the radiative rates of the
model (`Statistical`).
"""
differentiate(atoms::Atoms, abund::Abundances, table::CrossSections, model::Model, args...; kw...) =
    differentiate(atoms, Composition(abund), table, model, args...; kw...)

function differentiate(atoms::Atoms, composition::Composition, table::Union{CrossSections,TableSections},
                       model::Model, grd::AbstractVector,
                       gravity::Real; δ::Real = RYBICKI_STEP, bergfc::Real = 1.0, popzero::Real = 1e-20,
                       populations::Populations = Thermal(), sources...)
    K = constants()
    nd = length(model.dm)
    T = model.temp .* (1 + δ)
    pg = displace(model, grd, gravity, δ)
    elec, dens = similar(T), similar(T)
    displaced = copy(composition)
    for id in 1:nd
        N = pg[id] / (K.BOLTZMANN * T[id])
        s = react!(displaced, atoms, id, T[id], N, model.elec[id] / N)
        elec[id], dens[id] = s.ne, s.ρ
    end
    shifted = Model(model.dm, T, elec, dens; totn = model.totn, popul = model.popul)
    popul = disturb(populations, atoms, displaced.abund, model, composition.abund, shifted; bergfc, popzero)
    shifted = Model(shifted, popul)
    base, neutrals = expose(behaviour(), table, atoms, composition, displaced, model; bergfc, popzero, populations)
    protons = linger(behaviour(), displaced.abund, nd, T[nd], pg[nd] / (K.BOLTZMANN * T[nd]), model.elec[nd])
    χ, η, σ = opacify(atoms, table, base; bergfc, neutrals, protons, sources...)
    χ′, η′, σ′ = opacify(atoms, table, shifted; bergfc, neutrals = scatterers(table, displaced), protons, sources...)
    ρ, ρ′ = reshape(model.dens, 1, nd), reshape(dens, 1, nd)
    divisor = scaling(table, behaviour(), composition.abund.molecules)
    τ = [δ * unit(divisor, model.temp, id) for id in 1:nd]'
    a, e, s = χ ./ ρ, η ./ ρ, σ ./ ρ
    dχ, dσ = (χ′ ./ ρ′ .- a) ./ τ, (σ′ ./ ρ′ .- s) ./ τ
    dη = if planckian(populations, composition.abund.molecules)
        Tm = model.temp'
        (dχ .- dσ) .* planck.(table.ν, Tm) .+ (a .- s) .* differentiate.(planck, table.ν, Tm)
    else
        (η′ ./ ρ′ .- e) ./ τ
    end
    Slope(a, e, s, dχ, dη, dσ)
end

# The proton density that the far wings of Lyα and Lyβ take at every depth of both models that are differentiated, or
# nothing for their own. OPACTR of 3.02 leaves ANP as ELDENS sets it at the deepest displaced depth, and does not set it
# again for the undisplaced model, with which the radiation field is solved
linger(::Behaviour, abund::Abundances, id::Integer, T::Real, N::Real, ne::Real) = nothing
linger(::Tlusty302, abund::Abundances, id::Integer, T::Real, N::Real, ne::Real) = neutralize(abund, id, T, N, ne / N)[5]

# The model and the neutrals whose opacities are differentiated, and with which the radiation field is solved. OPACTR
# brings the molecules to the displaced temperature and does not bring them back: TLUSTY's radiative equilibrium takes the
# molecules, and the abundances of the explicit atoms, of a gas 1% hotter.
expose(::Corrected, table, atoms::Atoms, c::Composition, displaced::Composition, model::Model; kw...) =
    model, scatterers(table, c)
function expose(::Tlusty, table, atoms::Atoms, c::Composition, displaced::Composition, model::Model; bergfc::Real,
                popzero::Real, populations::Populations)
    c.abund.molecules || return model, scatterers(table, c)
    popul, neutrals = copy(model.popul), copy(c.neutrals)
    abund = displaced.abund
    for id in eachindex(model.dm)
        T = model.temp[id]
        molecular(abund, T) || continue
        neutrals[id] = displaced.neutrals[id]
    end
    exposed = occupy(populations, atoms, abund, model; bergfc, popzero).popul
    for id in eachindex(model.dm)
        molecular(abund, model.temp[id]) && (popul[:, id] .= view(exposed, :, id))
    end
    Model(model.dm, model.temp, model.elec, model.dens; model.totn, model.zd, popul), neutrals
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
    e.uc[1] = c1 * dabt[2] - 2 * dtm * q₀ * s0 * dtm * ddm * dabt[2]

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
# derivatives of the approximate lambda operator (RYBENE) are added. The points that the selection of the lines has
# dropped have no weight and are left out.
function eliminate(freq::Union{Frequencies,TableSections}, model::Model, slope::Slope, radiation::Radiation, reint, redif, angles,
                   boundary::Boundary)
    nd = length(model.dm)
    wm, wr = zeros(nd, nd), zeros(nd)
    vau, val = zeros(nd, nd), zeros(nd)
    e = Elements{Float64}(nd)
    abso, emis, scat, dabt, dsct, demt = ntuple(_ -> zeros(nd), 6)
    dl, d, du, du2 = zeros(nd - 1), zeros(nd), zeros(nd - 1), zeros(nd - 2)
    X, y = zeros(nd, nd), zeros(nd)                     # R⁻¹U and R⁻¹V_R
    for j in eachindex(freq.ν)
        iszero(freq.w[j]) && continue
        ν = freq.ν[j]
        abso .= view(slope.χ, j, :)
        emis .= view(slope.η, j, :)
        scat .= view(slope.σ, j, :)
        dabt .= view(slope.dχ, j, :)
        dsct .= view(slope.dσ, j, :)
        demt .= view(slope.dη, j, :)
        τ₀ = overlying(boundary, abso[1], model.dm[1])
        u₀ = covered(boundary) ? sum(w * exp(-τ₀ / μ) for (w, μ) in zip(angles.w, angles.μ)) : 0.0
        refill!(e, wm, wr, ν, freq.w[j], view(radiation.J, j, :), view(radiation.fK, j, :), radiation.fH[j],
                radiation.fHlower[j], radiation.q₀[j], u₀, abso, emis, scat, dabt, demt, dsct, model, reint, redif)
        copyto!(dl, 1, e.ra, 2, nd - 1)
        copyto!(d, e.rb)
        copyto!(du, 1, e.rc, 1, nd - 1)
        R = lu!(Tridiagonal(dl, d, du, du2))
        fill!(X, 0)
        for i in 1:nd
            i > 1 && (X[i, i-1] = e.ua[i])
            X[i, i] = e.ub[i]
            i < nd && (X[i, i+1] = e.uc[i])
        end
        ldiv!(R, X)
        y .= e.vr
        ldiv!(R, y)
        for i in 1:nd
            a, b, c = e.va[i], e.vb[i], e.vc[i]
            below, above = max(i - 1, 1), min(i + 1, nd)    # va[1] and vc[nd] are zero
            val[i] += a * y[below] + b * y[i] + c * y[above]
            for k in 1:nd
                vau[i, k] += a * X[below, k] + b * X[i, k] + c * X[above, k]
            end
        end
    end
    wm, wr, vau, val
end

"""
    accelerate(freq, χ, radiation, model, counted = trues(size(radiation.J))) -> Vector

The radiative acceleration at the first depth point and the difference of the radiation pressures of two neighbouring
points at the others, as `RYBHEQ` of TLUSTY has them in `GRD`: the first in cm s⁻², the others in erg cm⁻² s⁻¹ Hz. Only
the frequencies that are `counted` at a depth, matrix (frequency, depth), contribute there.
"""
function accelerate(freq::Union{Frequencies,TableSections}, χ::AbstractMatrix, radiation::Radiation, model::Model,
                    counted::AbstractMatrix{Bool} = trues(size(radiation.J)))
    (; J, fK, fH) = radiation
    w = freq.w
    nd = length(model.dm)
    grd = zeros(nd)
    grd[1] = constants().PCK * sum(w[j] * χ[j, 1] * fH[j] * J[j, 1] for j in eachindex(w) if counted[j, 1]; init = 0.0) /
             model.dens[1]
    for id in 2:nd
        grd[id] = sum(w[j] * (fK[j, id] * J[j, id] - fK[j, id-1] * J[j, id-1]) for j in eachindex(w) if counted[j, id];
                      init = 0.0)
    end
    grd
end

"""
    support(populations, atoms, composition, model, grd, gravity; bergfc, popzero) -> Model

The model of the same temperatures in hydrostatic equilibrium with the radiative acceleration `grd` (the gas pressure
from the surface down), with the electron and mass densities and the populations that follow (`RYBHEQ`): those of LTE
with [`Thermal`](@ref) `populations`, those of the statistical equilibrium with `Statistical` ones.
"""
support(atoms::Atoms, abund::Abundances, model::Model, args...; kw...) =
    support(Thermal(), atoms, Composition(abund), model, args...; kw...)

function support(populations::Populations, atoms::Atoms, composition::Composition, model::Model, grd::AbstractVector,
                 gravity::Real; bergfc::Real = 1.0, popzero::Real = 1e-20, kw...)
    pg = hydrostatic(model.dm, grd, gravity, ones(length(model.dm)))
    supported = balance(atoms, composition, model, model.temp, pg)
    occupy(populations, atoms, composition.abund, supported; bergfc, popzero, kw...)
end

# the model of the temperatures T and gas pressures pg with the densities that follow from the equation of state
function balance(atoms::Atoms, composition::Composition, model::Model, T::AbstractVector, pg::AbstractVector)
    K = constants()
    nd = length(model.dm)
    elec, dens, totn = zeros(nd), zeros(nd), zeros(nd)
    for id in 1:nd
        N = pg[id] / (K.BOLTZMANN * T[id])
        s = react!(composition, atoms, id, T[id], N, model.elec[id] / N)
        elec[id], dens[id], totn[id] = s.ne, s.ρ, N
    end
    Model(model.dm, T, elec, dens; totn, model.zd, popul = model.popul)
end

# the model with the LTE populations of its temperatures and densities
function occupy(atoms::Atoms, abund::Abundances, model::Model; bergfc::Real = 1.0, popzero::Real = 1e-20)
    popul = reduce(hcat, [populate(atoms, abund, id, model.elec[id], model.temp[id], model.dens[id] / abund.wmm[id];
                                   bergfc, popzer = popzero,
                                   perturbers = perturb(Structure, atoms, model, id)) for id in eachindex(model.dm)])
    Model(model.dm, model.temp, model.elec, model.dens; model.totn, model.zd, popul)
end

# TLUSTY takes the extrapolated temperatures as they come, which can leave the range of its partition functions; the
# corrected behaviour keeps them within the factor `limit` of the temperatures of the iteration
bound(::Tlusty, new::AbstractVector, old::AbstractVector, limit::Real) = new
bound(::Corrected, new::AbstractVector, old::AbstractVector, limit::Real) = clamp.(new, old ./ limit, old .* limit)

const RADIATION_CLAMP = 0.2       # the largest relative change of the temperature that scales the radiative force (RYBCHN)

"""
    Rybicki()

The scheme of complete linearization with the temperature as the only variable: the radiation field is eliminated at each
frequency and the densities follow from the hydrostatic equilibrium (`ifryb = 1` of TLUSTY). `converge(Rybicki(), …)`
takes the arguments of [`converge`](@ref) for a stellar atmosphere, in or out of LTE, with or without lines.
"""
struct Rybicki end

# the neutrals that the opacity of the iterations takes: that of a table always does, for its scattering
scatterers(::CrossSections, composition::Composition) = scatterers(composition)
scatterers(::TableSections, composition::Composition) = composition.neutrals

# the sources of the opacity: a table has its own but for the scattering, which `rayleigh` (IFRAYL) switches
equip(::Frequencies, sources; rayleigh) = sources
equip(::TableSections, sources; rayleigh) = (; sources..., rayleigh)

# a table is at its frequencies already
tabulate(atoms::Atoms, sections::TableSections; kw...) = sections

# the extinction, emissivity and scattering coefficient of a model with an opacity table, matrices (frequency, depth), of
# the sources of the continua the scattering by He I (`irsche`) and H₂
function opacify(atoms::Atoms, sections::TableSections, model::Model; neutrals::AbstractVector{Neutrals},
                 irsche::Bool = true, rayleighH2::Bool = false, rayleigh::Union{Nothing,Symbol} = :analytic, kw...)
    nν, nd = length(sections.ν), length(model.dm)
    χ, η, σ = zeros(nν, nd), zeros(nν, nd), zeros(nν, nd)
    buffers = [Continuum(nν) for _ in 1:recruit(nd)]
    spread(nd, length(buffers)) do id, worker
        c = buffers[worker]
        absorb!(c, sections, model.temp[id], model.dens[id], model.elec[id], neutrals[id]; rayleigh,
                rayleighHe = irsche, rayleighH2)
        χ[:, id] .= c.abso
        η[:, id] .= c.emis
        σ[:, id] .= c.scat
    end
    χ, η, σ
end

# the extinction, emissivity, scattering and radiation field of a model
function observe(atoms::Atoms, table, model::Model, angles::Angles, boundary; bergfc::Real, sources...)
    χ, η, σ = opacify(atoms, table, model; bergfc, sources...)
    χ, η, σ, solve(Feautrier(), angles, table.ν, model.dm, model.temp, model.dens, χ, η, σ; boundary)
end

# the radiation field of the model that the iterations end with
conclude(freq::Frequencies, spec::Spec, atoms::Atoms, model::Model, angles, boundary, neutrals, sources; kw...) =
    solve(Feautrier(), spec, atoms, model, freq; kw...)
conclude(sections::TableSections, spec::Spec, atoms::Atoms, model::Model, angles, boundary, neutrals, sources; kw...) =
    last(observe(atoms, sections, model, angles, boundary; neutrals, sources...))

# the Rosseland optical depths of an iteration, from which the forms of the radiative equilibrium are chosen and the
# convective flux takes the optical thickness. TLUSTY keeps those of the first iteration, of the model before its
# hydrostatic equilibrium; with an opacity table it computes them in every iteration, of the model of the equilibrium
survey(::Frequencies, taurs, entering, current) = taurs === nothing ? deepen(entering()...) : taurs
survey(::TableSections, taurs, entering, current) = deepen(current...)

# the optical depths at the column masses dm of the opacities κ per gram
function deepen(dm::AbstractVector, κ::AbstractVector)
    τ = zeros(length(dm))
    τ[1] = κ[1] * dm[1] / 2
    for id in 2:length(dm)
        τ[id] = τ[id-1] + (dm[id] - dm[id-1]) / 2 * (κ[id] + κ[id-1])
    end
    τ
end

# the model of the temperatures that the corrections `change` give (at most by the factor `limittemp`), with the gas
# pressures of the hydrostatic equilibrium of the radiative force `grd`, which follows the fourth power of the temperature
# up to the change `RADIATION_CLAMP`, and the electron and mass densities that go with them (`RYBCHN`); the populations are
# those of the old model; and the largest relative change that was asked for
function advance(atoms::Atoms, composition::Composition, model::Model, grd::AbstractVector, gravity::Real,
                 change::AbstractVector; limittemp::Real)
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
    balance(atoms, composition, model, T, hydrostatic(model.dm, grd, gravity, scale)), largest
end

"""
    converge(Rybicki(), spec, atoms, abund, model, freq; niter, Δmax, limittemp, ngstart, ngstep, xgrad, …) -> Convergence
    converge(Rybicki(), spec, atoms, abund, model, sections::TableSections; …) -> Convergence

The iterations of the Rybicki scheme from the `model` to a converged one, as the main program of TLUSTY runs them
with `ifryb = 1`: in each the model is brought into hydrostatic equilibrium with the radiative force of its radiation
field (`RYBHEQ`), the temperature corrections follow from the elimination of the radiation field at all frequencies
(`RYBSOL`), and the model of the new temperatures follows from the hydrostatic equilibrium (`RYBCHN`). The iterations
from the `ngstart`-th, and every `ngstep`-th after, start from the temperatures extrapolated from the last four.

Out of LTE (`spec.lte = false`) every iteration first brings the populations into statistical equilibrium with the
radiation of its model, in `nλ` Λ iterations of which the `ngformal`-th is extrapolated, after the first `zeroiter`
of which the negligible levels are held; the temperature corrections are solved for with the populations held.
`model` must have populations.

As for [`converge`](@ref) the lines are selected from the starting model ([`select`](@ref), with `strength1`
and `strength2`), and `profiles`, a [`LineProfiles`](@ref) of `freq` as it is, replaces the computed profiles. Where the
radiative force is large compared with gravity, the strongest points of lines are left out of it (`xgrad`, `RADPRE`).
From the second iteration on the hydrostatic equilibrium is solved twice, as in TLUSTY: with the points that the last
iteration counted, then with those of the model that results. Microturbulence and the iron lines of opacity sampling are
not implemented.

With [`TableSections`](@ref) in place of `freq` the opacity is that of a table (`ioptab < 0`), for a model in LTE without
explicit levels, such as that of [`solve`](@ref) with them. The Rosseland depths are then those of every iteration.

With `molecules = true` the equilibrium with molecules gives the densities and abundances of every model, and the opacity
has the sources of cool atmospheres. TLUSTY keeps the mean mass of the atoms in this scheme ([`Composition`](@ref)).

`nlucy` adds temperature corrections to the Λ iterations, as for `converge(Feautrier(), …)`.
"""
function converge(::Rybicki, spec::Spec, atoms::Atoms, abund::Abundances, model::Model,
                  freq::Union{Frequencies,TableSections};
                  niter::Integer = 30, Δmax::Real = 1e-3, limittemp::Real = 1.25, ngstart::Integer = 7,
                  ngstep::Integer = 4, nμ::Integer = 3, bergfc::Real = 1.0, popzero::Real = 1e-20, τdiv::Real = 0.5,
                  ifmoff::Bool = false, hminus::Bool = true, heminus::Bool = true, rayleighH::Bool = true,
                  rayleighHe::Bool = true, h2plus::Bool = true, δ::Real = RYBICKI_STEP, hmix::Real = -1.0,
                  τ₁::Real = 1e-7, ξ::Real = 0.0, xgrad::Real = 0.0, bfinterp::Bool = true,
                  profiles::Union{Nothing,LineProfiles} = nothing, nλ::Integer = 2, zeroiter::Integer = 1,
                  ngformal::Integer = 7, table::Union{Nothing,Symbol} = nothing, nlucy::Integer = 0, Δmaxtemp::Real = 0.01,
                  rayleigh::Union{Nothing,Symbol} = :analytic, kw...)
    vet(freq, atoms, table)
    nlucy >= 0 || throw(ArgumentError("the number of temperature corrections is negative: nlucy = $nlucy"))
    freq isa TableSections && !(spec.lte && profiles === nothing) &&
        throw(ArgumentError("an opacity table takes a model in LTE, without line profiles"))
    spec.lte || nλ >= 1 || throw(ArgumentError("every iteration needs a Λ iteration: nλ = $nλ"))
    spec.lte || zeroiter >= 1 ||
        throw(ArgumentError("the negligible levels are chosen in the first iterations: zeroiter = $zeroiter"))
    spec.object isa Star || throw(ArgumentError("the Rybicki scheme is implemented for stars only"))
    iszero(ξ) || throw(ArgumentError("microturbulence is not implemented in the Rybicki scheme"))
    sources = equip(freq, choose(spec; bergfc, ifmoff, hminus, heminus, rayleighH, rayleighHe, h2plus); rayleigh)
    # the keywords of the formal solutions
    formal = (; nμ, bergfc, bfinterp, ifmoff, hminus, heminus, rayleighH, rayleighHe, h2plus)
    # the composition of the gas, which the equilibrium with molecules changes with the model
    composition = acquire(behaviour(), track(spec, Float64), abund, atoms, model)
    # a model without populations starts from those of LTE, as TLUSTY reads it (INPMOD)
    size(model.popul, 1) == length(atoms.levels) ||
        (model = strand(behaviour(), track(spec, Float64), atoms, occupy(atoms, composition.abund, model; bergfc, popzero)))
    grid, held, iron = arrange(profiles, Feautrier(), spec, atoms, abund, model, freq; formal..., kw...)
    iron === nothing ||
        throw(ArgumentError("the iron lines of opacity sampling are not implemented in the Rybicki scheme"))
    sections = tabulate(atoms, grid; bfinterp)
    abund.molecules && (sources = (; sources..., enable(spec.object; kw..., induced = abund.induced)...))
    neutrals = scatterers(sections, composition)
    # the profiles of a model: those held, or else its own, if the grid has lines
    shine(model) = supply(held, spec, atoms, model, grid; abund = composition.abund, bergfc, kw...)
    angles, boundary, gravity = Angles(nμ), bound(spec.object; kw...), weigh(spec.object)
    nd = length(model.dm)
    K = constants()
    flux = K.SIG4P * spec.object.teff^4
    # the total pressure of the grey model, which TLUSTY keeps (PZEVAL): the weight of the gas and the radiation pressure
    # at the surface
    ptotal = gravity .* model.dm .+ K.RADCON * spec.object.teff^4 * (1 / EDDINGTON_FACTOR + τ₁)
    # RYBHEQ: the model in hydrostatic equilibrium with the radiative force of its radiation field at the points that are
    # `counted`, or if that is nothing at those that RADPRE leaves in for this model; with the force, the points and the
    # opacities of the model that it started from
    function settle(model, counted = nothing)
        local lines, χ, η, σ, radiation, force
        lines = shine(model)
        χ, η, σ, radiation = observe(atoms, sections, model, angles, boundary; bergfc, profiles = lines, neutrals,
                                     sources...)
        counted === nothing &&
            (counted = screen(lines, grid.w, radiation, χ, model, oppose(behaviour(), spec.object, model, gravity); xgrad))
        force = accelerate(grid, χ, radiation, model, counted)
        support(s, atoms, composition, model, force, gravity; bergfc, popzero, lineset(s, lines)...), force, counted,
            (χ, η, σ)
    end
    # INILAM: the populations of the new temperatures, out of LTE from the rates of their radiation field without
    # preconditioning (RATES1)
    renew(::Thermal, model) = occupy(atoms, composition.abund, model; bergfc, popzero)
    renew(s::Statistical, model) =
        occupy(s, atoms, composition.abund, model; bergfc, popzero, profiles = irradiate!(s, model))
    # take the rates of the radiation field of a model without preconditioning, and give its profiles
    irradiate!(::Thermal, model) = nothing
    function irradiate!(s::Statistical, model)
        lines = shine(model)
        s.rates = irradiate(Feautrier(), spec, atoms, model, grid; formal..., kw..., profiles = lines,
                            abund = composition.abund, rybicki = :simple, precond = nothing, previous = s.rates,
                            zeroed = s.zeroed)
        s.entering = model
        lines
    end
    # RESOLV: the Λ iterations of iteration i, and the levels that the first ones leave out (IPZERO, PZERT)
    function relax(model, i, loops)
        zeroing = i <= zeroiter
        model = relax!(s, Feautrier(), spec, atoms, composition.abund, model, grid; formal..., kw..., profiles = held,
                       rybicki = :simple, loops, reused = false, kept = ngstart == 0 || i < ngstart, zeroing, popzero,
                       ngformal, limittemp, nlucy = corrections)
        zeroing && remember!(s, model)
        # ALIST1, ALIST2 and ALISK2 replace the preconditioned rates, for RYBHEQ and OPACTR. With those, the collisions
        # of a model with molecules would hold the ionization of a deep layer where it is.
        irradiate!(s, model)
        model
    end
    # the Rosseland mean opacity per gram of a model with the opacities χ, η and σ
    rosseland(model, χ, η, σ) =
        [first(average(grid.ν, grid.w, Continuum(χ[:, id], η[:, id], σ[:, id]), model.temp[id])) / model.dens[id]
         for id in 1:nd]
    s = track(spec, Float64)
    corrections = nlucy                 # the temperature corrections after each Λ iteration
    history = Iteration{Float64}[]
    past = Vector{Float64}[]
    forms = taurs = counted = nothing
    converged = false
    for i in 1:niter
        extrapolated = isaccelerated(i; ngstart, ngstep) && length(past) >= 3
        if extrapolated
            T = bound(behaviour(), extrapolate(model.temp, past[end], past[end-1], past[end-2]), model.temp, limittemp)
            model = Model(model.dm, T, model.elec, model.dens; model.totn, model.zd, popul = model.popul)
            abund.molecules && react!(composition, atoms, model)    # the neutrals of the new temperatures
        else
            push!(past, copy(model.temp))
            length(past) > 3 && popfirst!(past)
        end
        # INILAM, from the second iteration on: with the points that the last iteration counted; then RESOLV
        counted === nothing || (model = first(settle(renew(s, model), counted)))
        model = relax(model, i, nλ)
        entering = model
        model, grd, counted, opacities = settle(model)
        lines = shine(model)
        slope = differentiate(atoms, composition, sections, model, grd, gravity; δ, bergfc, popzero, profiles = lines,
                              populations = s, sources...)
        # the radiation field of the opacities that are differentiated
        χ, η, σ = map(x -> x .* model.dens', (slope.χ, slope.η, slope.σ))
        radiation = solve(Feautrier(), angles, sections.ν, model.dm, model.temp, model.dens, χ, η, σ; boundary)
        κ = rosseland(model, χ, η, σ)
        # the forms of the equilibrium of the first iteration are kept (ITNDRE)
        taurs = survey(grid, taurs, () -> (entering.dm, rosseland(entering, opacities...)), (model.dm, κ))
        forms === nothing && (forms = divide(taurs, τdiv, 0))
        reint, redif = forms
        # RYBSOL
        wm, wr, vau, val = eliminate(grid, model, slope, radiation, reint, redif, angles, boundary)
        wr .+= flux .* redif
        convect!(wm, wr, model, composition.abund, ptotal, pressure(grid, radiation), κ, taurs, reint, redif, gravity,
                 flux; hmix, kw...)
        change = equilibrate(wm .- vau, wr .- val)
        model, largest = advance(atoms, composition, model, grd, gravity, change; limittemp)
        push!(history, Iteration{Float64}(largest, largest, false, extrapolated))
        corrections = retain(behaviour(), corrections, i, largest; ngstart, Δmaxtemp)
        converged = largest <= Δmax
        converged && break
    end
    counted === nothing || (model = first(settle(renew(s, model), counted)))
    # the last RESOLV takes one Λ iteration; without iterations (niter = 0) the only one takes all
    model = relax(model, length(history) + 1, isempty(history) ? nλ : 1)
    model = first(settle(model))
    radiation = conclude(grid, spec, atoms, model, angles, boundary, neutrals, sources; kw..., profiles = held, abund,
                         bergfc, rybicki = :simple)
    Convergence(model, radiation, history,
                converged)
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
function pressure(freq::Union{Frequencies,TableSections}, radiation::Radiation)
    pra = zeros(size(radiation.J, 2))
    for id in eachindex(pra), j in eachindex(freq.w)
        pra[id] += freq.w[j] * radiation.fK[j, id] * radiation.J[j, id]
    end
    constants().PCK .* pra
end

# The pressures at the faces of RYBENE. 208 takes the gas pressure for the total less the radiation pressure `rest`, and
# the radiation pressure of the face above for the face below too. 3.02 takes the mean of the gas pressures of the two
# depths and the radiation pressure of the face itself, and at the deepest depth multiplies that by 4π/c a second time
compress(::Behaviour, rest, pgas, id, other) = rest
compress(::Tlusty302, rest, pgas, id, other) = sqrt(pgas[id] * pgas[other])
beneath(::Behaviour, pr0, pradt, id) = pr0
beneath(::Tlusty302, pr0, pradt, id) = sqrt(pradt[id] * pradt[id+1])
deepest(::Behaviour, pr0) = pr0
deepest(::Tlusty302, pr0) = constants().PCK * pr0

# The derivatives of the convective flux in RYBENE. At the lower face 208 leaves the factor of the radiative losses out
# of the derivative by the gradient and takes the difference of the two faces by the temperature of the next depth for
# that of the depth itself. 3.02 has both right. It also takes the perturbed flux with the adiabatic gradient of the
# unperturbed one, adds terms for the changes of that gradient and of the losses, which lack the factor 3F/2Δ of the flux
# and divide by the step twice, takes that step at the lower face too, and leaves out a depth with no flux at its upper
# face. Where the lower face is radiative, its terms take the losses of the upper one
attenuate(::Behaviour, c₁) = c₁
attenuate(::Tlusty208, c₁) = one(c₁)
subtract(::Behaviour, dhcdt, dhcdtp, dhcdtu) = dhcdtu - dhcdt
subtract(::Tlusty208, dhcdt, dhcdtp, dhcdtu) = dhcdtp - dhcdtu
nudge(::Behaviour, dert) = LOWER_STEP
nudge(::Tlusty302, dert) = dert
pin(::Behaviour, adiabat) = nothing
pin(::Tlusty302, adiabat) = adiabat
skips(::Behaviour, flux) = false
skips(::Tlusty302, flux) = flux <= 0
inherit(::Behaviour, face, above) = face
inherit(::Tlusty302, face, above) = face.excess > 0 ? face : above
adjust(::Behaviour, c₁, c₂, Δad, B, dert) = zero(dert)
adjust(::Tlusty302, c₁, c₂, Δad, B, dert) = -c₁ * (Δad * 0.5 / dert) * 0.5 / dert - c₂ * B

# C1 = ∂ln F/∂ln Δ over 3/2Δ and C2 of a face with the losses b of its cubic, where Δ is the excess of the gradient over
# the adiabatic one
function factors(face, Δ::Real)
    bb = face.b / 2
    face.excess > 0 && bb * bb + Δ > 0 || return zero(Δ), zero(Δ)
    c₁ = 1 - bb / sqrt(bb * bb + Δ)
    c₁, c₁ - bb * bb / (1 - c₁)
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
                  gravity::Real, flux::Real; hmix::Real, topdepth::Integer = 31, dert::Real = 0.01,
                  mltype::Symbol = :ml1,
                  δTderiv::Real = 0.01, δP::Real = 0.01, entropy::Bool = true, kw...)
    hmix > 0 || return wm, wr, zeros(length(model.dm))
    nd = length(model.dm)
    T, ρ, dm = model.temp, model.dens, model.dm
    aconml, bconml, cconml = mix(mltype)
    flxc = zeros(nd)
    anerel(id) = model.elec[id] / (ρ[id] / abund.wmm[id] + model.elec[id])
    mixing(id, t0, p0, pg0, pr0, ab0, dlt; adiabat = nothing) =
        mix(abund, id, t0, p0, pg0, pr0, ab0, dlt; hmix, grav = gravity, flux, aconml, bconml, cconml, dift = δTderiv,
            difp = δP, ifentr = entropy, anerel = anerel(id), tau = taurs[id], adiabat)
    b = behaviour()
    pgas = model.totn .* constants().BOLTZMANN .* T              # PGS
    for id in topdepth:nd
        Tid, P, Tm, Pm = T[id], ptotal[id], T[id-1], ptotal[id-1]
        pr0 = sqrt(pradt[id] * pradt[id-1])
        t0, p0, ab0 = sqrt(Tid * Tm), sqrt(P * Pm), sqrt(abrosd[id] * abrosd[id-1])
        dlp = 1 / log(P / Pm)
        dlt = log(Tid / Tm) * dlp
        ddt0, ddtm = dlp / Tid, -dlp / Tm
        pg0 = compress(b, p0 - pr0, pgas, id, id - 1)
        m = mixing(id, t0, p0, pg0, pr0, ab0, dlt)
        flxc[id] = m.flxcnv
        skips(b, m.flxcnv) && continue
        c₁, c₂ = factors(m, dlt - m.grdadb)
        dhcdd = m.excess > 0 ? 1.5 / m.excess * m.flxcnv * c₁ : 0.0
        m1 = mixing(id, (1 + dert) * t0, p0, pg0, pr0, ab0, dlt; adiabat = pin(b, m.grdadb))
        dhcdt0 = (m1.flxcnv - m.flxcnv) * 0.5 / dert
        extra = adjust(b, c₁, c₂, m1.grdadb - m.grdadb, 1.5 * m.b, dert)
        dhcdt = dhcdt0 / Tid + dhcdd * ddt0 + extra / Tid
        dhcdtm = dhcdt0 / Tm + dhcdd * ddtm + extra / Tm
        upper = m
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
            pr1 = beneath(b, pr0, pradt, id)
            pg1 = compress(b, p0 - pr1, pgas, id, id + 1)
            m = mixing(id, t0, p0, pg1, pr1, ab0, dlt)
            face = inherit(b, m, upper)
            c₁, c₂ = factors(face, dlt - m.grdadb)
            dhcddp = m.excess > 0 ? 1.5 / m.excess * m.flxcnv * attenuate(b, c₁) : 0.0
            h = nudge(b, dert)
            m1 = mixing(id, (1 + h) * t0, p0, pg1, pr1, ab0, dlt; adiabat = pin(b, m.grdadb))
            dhcdt0 = (m1.flxcnv - m.flxcnv) * 0.5 / h
            extra = adjust(b, c₁, c₂, m1.grdadb - m.grdadb, 1.5 * face.b, dert)
            dhcdtp = dhcdt0 / Tp + dhcddp * ddtp0 + extra / Tp
            dhcdtu = dhcdt0 / Tid + dhcddp * ddtpm + extra / Tid
            rdelm = ρ[id] / ((dm[id+1] - dm[id-1]) / 2) * reint[id]
            wm[id, id-1] -= rdelm * dhcdtm
            wm[id, id] += rdelm * subtract(b, dhcdt, dhcdtp, dhcdtu)
            wm[id, id+1] += rdelm * dhcdtp
            wr[id] -= rdelm * (m.flxcnv - flxc[id])
        else
            Tp, Pp = T[id-2], ptotal[id-2]
            t0, p0, ab0 = sqrt(Tid * Tp), sqrt(P * Pp), sqrt(abrosd[id] * abrosd[id-2])
            dlp = 1 / log(Pp / P)
            dlt = log(Tp / Tid) * dlp
            ddtp0 = dlp / Tp
            pr1 = deepest(b, pr0)
            m = mixing(id, t0, p0, p0 - pr1, pr1, ab0, dlt)
            m.flxcnv > 0 || continue
            dhcddp = m.excess > 0 ? 1.5 / m.excess * m.flxcnv : 0.0
            m1 = mixing(id, 1.001 * t0, p0, p0 - pr1, pr1, ab0, dlt)
            dhcdtp = (m1.flxcnv - m.flxcnv) * 1e3 / t0 * 0.5 + dhcddp * ddtp0
            rdelm = ρ[id] / ((dm[id] - dm[id-2]) / 2) * reint[id]
            wm[id, id-1] += rdelm * (dhcdt - dhcdtp)
            wm[id, id] += rdelm * dhcdt
            wr[id] -= rdelm * (flxc[id] - m.flxcnv)
        end
    end
    wm, wr, flxc
end
