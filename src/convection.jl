# Thermodynamics of the LTE gas and the mixing-length convective flux of TLUSTY (ELDENS with ENTENE, TRMDER, CONVEC, CUBIC).

const ABUNDANCE_SMALL = degrade(1e-15)       # stages with a smaller fraction add nothing to the entropy sums
const ABUNDANCE_TINY = degrade(1e-20)
const CUBIC_TOLERANCE = degrade(1e-14)      # relative size of the discriminant below which the cubic has a double root
const NEWTON_TOLERANCE = 1e-6              # relative change of the root of the cubic that ends the Newton iteration
const NEWTON_ITERATIONS = 50
const ENTCON = degrade(103.973)             # entropy constant of the Sackur-Tetrode expression
const ENTROPY_ELECTRON = degrade(11.2622)    # entropy constant of the electrons

# The partition function and d ln u / d ln T of an ion in ENTENE, where `least` is the smallest u that it takes
excite(::Behaviour, table::IrwinTable, atom::Integer, stage::Integer, T::Real, ne::Real, least::Real; extrapolate::Bool) =
    partition(table, atom, stage, T; extrapolate)

# Above 16000 K 3.02 takes those of PARTF, with a last bound level that goes as the square root of T / ne, where it goes
# as the fourth root elsewhere
function excite(::Tlusty302, table::IrwinTable, atom::Integer, stage::Integer, T::Real, ne::Real, least::Real;
                extrapolate::Bool)
    (extrapolate || T < IRWIN_LIMIT || atom > length(PARTITIONS)) &&
        return partition(table, atom, stage, T; extrapolate)
    u, dudT, _ = partition(atom, stage, T, ne, HM_XMAX * sqrt(T / ne) * sqrt(Float64(stage)))
    (u, dudT > 0 ? dudT * T / max(u, least) : 0.0)
end

"""
    energize(abundances, T, ah, anh, anp, ne, rr; extrapolate = false) -> (energy, entropy)

The part of the internal energy (excitation and ionization) and the entropy of the atoms, ions and electrons of
a gas of temperature `T`, with hydrogen densities `ah` (total), `anh` (neutral) and `anp` (protons), electron
density `ne`, and `rr` the stage fractions of [`ionize`](@ref) (`ENTENE`). Needs the Irwin partition
functions below 16000 K, and above with `extrapolate = true`.
"""
function energize(c::Abundances, T::Real, ah::Real, anh::Real, anp::Real, ne::Real, rr::AbstractMatrix;
                  extrapolate::Bool = false)
    table = c.irwintable
    table === nothing && throw(ArgumentError("the internal energy needs the Irwin partition functions: give `dir` with data/irwin_bc.dat to `compose`"))
    K = constants()
    tk = K.BOLTZMANN * T
    tkk = tk * T
    tkln15 = 1.5 * log(tk)
    b = behaviour()
    u, dulog = excite(b, table, 1, 1, T, ne, 2.0; extrapolate)
    u < 2 && (u = 2.0)
    dulog < 0 && (dulog = 0.0)
    alm = 1.5 * log(c.weight[1])
    energ = tk * dulog * anh
    entrop = (tkln15 - log(anh) + log(u) + alm + tkk * dulog + ENTCON) * anh
    energ += ELEMENTS[1].χ[1] * K.EV_LEVEL * anp
    entrop += (tkln15 - log(anp) + alm + ENTCON) * anp
    small, tiny = ABUNDANCE_SMALL, ABUNDANCE_TINY
    for i in 2:length(c)
        chip = 0.0
        for j in 1:2
            if rr[i, j] > small
                aden = rr[i, j] * ah
                aden < tiny && (aden = tiny)
                if isnan(aden)
                    throw(ArgumentError("the ionization stages of element $i are not available at T = $T"))
                end
                u, dulog = excite(b, table, i, j, T, ne, 1.0; extrapolate)
                u < 1 && (u = 1.0)
                dulog < 0 && (dulog = 0.0)
                energ += (chip * K.EV_LEVEL + tk * dulog) * aden
                entrop += (tkln15 - log(aden) + log(u) + 1.5 * log(c.weight[i]) + tkk * dulog + ENTCON) * aden
            end
            chip += ELEMENTS[i].χ[j]
        end
    end
    entel = tkln15 - log(ne) - ENTROPY_ELECTRON + ENTCON
    entrop += entel * ne
    (energ, entrop * K.BOLTZMANN)
end

"""
    evaluate(abundances, id, T, N, anerel = 0; extrapolate = false) -> (; ne, anerel, rho, energy, entropy)

Electron density, mass density, and the energy and entropy per cm³ of the LTE gas at depth `id` for the
total particle density `N` and temperature `T`: [`neutralize`](@ref) with the output of `ELDENS` for the
internal energy and the entropy. `anerel` is the starting guess of `ne / N`, and the converged value is returned.
With `molecules` the gas is that of [`associate`](@ref) with the guess `pressures`, by default where `neutralize`
takes it. Without molecules `extrapolate` is that of [`partition`](@ref).
"""
function evaluate(c::Abundances, id::Integer, T::Real, N::Real, anerel::Real = 0.0; molecules::Bool = molecular(c, T),
                  pressures = nothing, extrapolate::Bool = false)
    if molecules
        gas = react(c, id, T, N, anerel; pressures)
        return (; ne = gas.elec, anerel = gas.elec / N, rho = gas.dens, energy = gas.energy, entropy = gas.entropy)
    end
    ne, anerel, ah, anh, anp, rr, (ahmol, uh2, duh2) = equilibrate(c, id, T, N, anerel; extrapolate)
    energy, entropy = energize(c, T, ah, anh, anp, ne, rr; extrapolate)
    if T < 9000 && ahmol > 0 && uh2 > 0                         # hydrogen molecules
        K = constants()
        tk = K.BOLTZMANN * T
        energy += (duh2 - H2_DISSOCIATION_K / T) * tk * ahmol
        entropy += ahmol * (log(tk) * 1.5 - log(ahmol) + log(uh2) + ENTROPY_H2 + ENTCON) * K.BOLTZMANN
    end

    (; ne, anerel, rho = c.wmy[id] * ah * constants().HMASS, energy, entropy)
end

# the displacement of the lower pressure point; `TRMDER` of TLUSTY has that of the temperature
displace(::Corrected, dift::Real, difp::Real) = difp
displace(::Tlusty, dift::Real, difp::Real) = dift

# Whether the two points of the temperature derivative lie on either side of the end of Irwin's tables, where the
# partition functions jump. All points then take Irwin's (`ioverr` of 3.02); TLUSTY 208 does not
straddles(::Behaviour, T::Real, dift::Real) = T < IRWIN_LIMIT < T * (1 + dift) || T * (1 - dift) <= IRWIN_LIMIT < T
straddles(::Tlusty208, T::Real, dift::Real) = false

# The derivative of the radiation pressure with temperature at the optical depth `tau` (TRMDER). TLUSTY 208 leaves it
# zero from tau = 50 on, where its factor is 1; 3.02 puts that deep value at every depth
heat(::Behaviour, prad::Real, T::Real, tau::Real) = 4 * prad / T * (1 - exp(-tau))
heat(::Tlusty208, prad::Real, T::Real, tau::Real) = tau < 50 ? 4 * prad / T * (1 - exp(-tau)) : 0.0
heat(::Tlusty302, prad::Real, T::Real, tau::Real) = 4 * prad / T

# The optical depth that the LTE-grey model gives these derivatives: TLUSTY has not set its own (TAURS) by then
reveal(::Behaviour, tau::Real) = tau
reveal(::Tlusty, tau::Real) = zero(tau)

"""
    differentiate(abundances, id, T, pgas, prad; tau = 0, dift = 0.01, difp = 0.01, ifentr = true, anerel = 0)

The thermodynamic derivatives that the convective flux needs, by finite differences of [`evaluate`](@ref)
(`TRMDER`): returns `(; heatcp, dlrdlt, grdadb, rho, anerel)`, the specific heat at constant pressure,
`∂ln ρ/∂ln T` at constant total pressure, the adiabatic gradient and the density. `ifentr = true` takes the
adiabatic gradient from the entropy and `ifentr = false` from the internal energy. With the behaviour
[`Tlusty208`](@ref) the lower pressure point of the difference quotient is displaced by `dift`, not by `difp`.
"""
function differentiate(c::Abundances, id::Integer, T::Real, pg::Real, prad::Real; tau::Real = 0.0, dift::Real = 0.01,
                   difp::Real = 0.01, ifentr::Bool = true, anerel::Real = 0.0, pressures = nothing)
    molecules = molecular(c, T)         # at all the points of the difference quotients, as at T
    extrapolate = straddles(behaviour(), T, dift)
    P = pg
    tt = (T * (1 + dift), T * (1 - dift), T, T, T)
    pp = (P, P, P * (1 + difp), P * (1 - displace(behaviour(), dift, difp)), P)
    rhon = zeros(5)
    ener = zeros(5)
    entr = zeros(5)
    for i in 1:5
        te = tt[i]
        ant = pp[i] / (te * constants().BOLTZMANN)
        th = evaluate(c, id, te, ant, anerel; molecules, pressures, extrapolate)
        anerel = th.anerel
        rhon[i] = th.rho
        r4 = (te / T) * (te / T)
        ener[i] = (1.5 * pp[i] + th.energy + 3.0 * prad * (r4 * r4)) / th.rho
        entr[i] = th.entropy / th.rho
    end
    drdt = (rhon[1] - rhon[2]) / (2 * T * dift)
    drdpg = (rhon[3] - rhon[4]) / (2 * P * difp)
    rho = rhon[5]
    dpdt = heat(behaviour(), prad, T, tau)
    dlrdlt = T / rho * (drdt - drdpg * dpdt)
    ptot = pg + prad
    if !ifentr
        dedt = (ener[1] - ener[2]) / (2 * T * dift)
        dedpg = (ener[3] - ener[4]) / (2 * P * difp)
        heatcp = dedt - dedpg * dpdt - ptot / rho / rho * (drdt - drdpg * dpdt)
        grdadb = -ptot / rho / T * dlrdlt / heatcp
    else
        dsdt = (entr[1] - entr[2]) / (2 * T * dift)
        dsdp = (entr[3] - entr[4]) / (2 * P * difp)
        grdadb = -dsdp / dsdt * pg / T
        heatcp = T * dsdt
    end
    (; heatcp, dlrdlt, grdadb, rho, anerel)
end

"""
    solve(a, b, del) -> x

The solution `x = √(Δ − Δ_ad)` of the cubic `a x³ + x² + b x = del` for the convective gradient in the
mixing-length theory (`CUBIC`, without the final step to the gradient itself): the closed form of the cubic,
and a Newton iteration if that gives an unphysical root.
"""
function solve(a::Real, b::Real, del::Real)
    third = 0.333333333333333
    aa = third / a
    bb = b / a
    cc = -del / a
    p = bb * third - aa * aa
    q = aa * aa * aa - (bb * aa - cc) / 2
    d = q * q + p * p * p
    if d > 0
        d = sqrt(d)
        if d - abs(q) < CUBIC_TOLERANCE * d
            sol = (2 * d)^third - aa
        else
            d1 = abs(d - q)
            d2 = abs(d + q)
            sol = d1 / (d - q) * d1^third - d2 / (d + q) * d2^third - aa
        end
    else
        cosf = -q / sqrt(abs(p * p * p))
        tanf = sqrt(1 - cosf * cosf) / cosf
        fi = atan(tanf) * third
        sol = 2 * sqrt(abs(p)) * cos(fi) - aa
    end
    delda = sol * (b + sol)
    if delda > del || delda < 0
        x0 = sol
        j = 0
        while true
            delx = (del - x0 * (b + x0 + a * x0 * x0)) / (3 * a * x0 * x0 + 2 * x0 + b)
            x0 += delx
            j += 1
            (abs(delx / x0) > NEWTON_TOLERANCE && j < NEWTON_ITERATIONS) || break
        end
        sol = x0
    end
    sol
end

# The excess Δ − Δ_E of the true gradient over that of the elements, the square of the root of x² + b x = ddel. CONVEC
# takes it as the difference b²/2 + ddel - b √(b²/4 + ddel), which where b² is much larger than ddel is only the round-off.
exceed(::Corrected, b::Real, ddel::Real) = (ddel / (b / 2 + sqrt(b * b / 4 + ddel)))^2
function exceed(::Tlusty, b::Real, ddel::Real)
    d = b * b / 2
    max(d + ddel - b * sqrt(d / 2 + ddel), 0.0)
end

"""
    mix(abundances, id, T, ptot, pgas, prad, abros, delta; hmix, grav, flux, aconml, bconml, cconml, kw...) -> NamedTuple

The convective flux of the mixing-length theory (`CONVEC`) for temperature `T`, pressures `ptot`, `pgas`, `prad`,
Rosseland opacity per gram `abros` and the actual logarithmic temperature gradient `delta`, in a layer where the
total flux is `flux` (`σT⁴/4π`). The result has the flux `flxcnv` (as `H`) and velocity `vconv`, the coefficients
`a` and `b` of the cubic, the excess `ddel` of the gradient over the adiabatic one `grdadb`, and the new
`anerel`. A given `adiabat` is taken for the gradient of the elements in the excess (`CONVDE`). The keywords `kw` are
those of [`differentiate`](@ref). With [`Tlusty208`](@ref) the excess of the gradient over that of the elements is
taken as a difference of large numbers, which can leave only round-off of the flux.
"""
function mix(c::Abundances, id::Integer, T::Real, ptot::Real, pg::Real, prad::Real, abros::Real, delta::Real;
                      hmix::Real, grav::Real, flux::Real, aconml::Real, bconml::Real, cconml::Real,
                      adiabat::Union{Nothing,Real} = nothing, kw...)
    none = (; flxcnv = 0.0, vconv = 0.0, a = 0.0, b = 0.0, ddel = 0.0, grdadb = 0.0, excess = 0.0, anerel = get(kw, :anerel, 0.0))
    hmix < 0 && return none
    g = differentiate(c, id, T, pg, prad; kw...)
    ddel = delta - (adiabat === nothing ? g.grdadb : adiabat)
    ddel < 0 && return (; none..., ddel, grdadb = g.grdadb, anerel = g.anerel)
    hm = hmix == 0 ? 1.0 : hmix
    rho = g.rho
    hscale = ptot / rho / grav
    vco = hm * sqrt(abs(aconml * ptot / rho * g.dlrdlt))
    K = constants()
    flco = bconml * rho * g.heatcp * T * hm / K.FOURPI
    taue = hm * abros * rho * hscale
    fac = taue / (1 + 0.5 * taue * taue)
    b = K.SIGMA_SB * (T * T * T) / (rho * g.heatcp * vco) * fac * cconml * 0.5
    a = flux > 0 ? flco * vco / flux * delta : 0.0
    dlt = exceed(behaviour(), b, ddel)
    vconv = vco * sqrt(dlt)
    (; flxcnv = flco * vconv * dlt, vconv, a, b, ddel, grdadb = g.grdadb, excess = dlt, anerel = g.anerel)
end
