"""
    integrate(x; constant)

The first exponential integral E₁(x), by the rational approximations of TLUSTY's `EXPINT` (absolute error ~1e-7;
its coefficients are single-precision numbers). `constant` is the constant term of the numerator for `x > 1`: TLUSTY's
`EXPINT` and `EXPINX` differ in a digit of it, by less than the error of the approximation.
"""
function integrate(x::Real; constant::Real = degrade(0.2677734343))
    s(v) = Float64(Float32(v))
    if x <= 1
        a1, a2, a3, a4, a5, a6 = s(-0.57721566), s(0.99999193), s(-0.24991055), s(0.05519968), s(-0.00976004), s(0.00107857)
        return -log(x) + a1 + x * (a2 + x * (a3 + x * (a4 + x * (a5 + x * a6))))
    else
        b1, b2, b3, b4 = constant, s(8.6347608925), s(18.059016973), s(8.5733287401)
        c1, c2, c3, c4 = s(3.9584969228), s(21.0996530827), s(25.6329561486), s(9.5733223454)
        return exp(-x) * ((b1 + x * (b2 + x * (b3 + x * (b4 + x)))) / (c1 + x * (c2 + x * (c3 + x * (c4 + x))))) / x
    end
end

const GREY_ANEREL_MIN = 1e-3              # smallest starting guess of ne / N
const EDDINGTON_FACTOR = 1.732             # √3: the radiation pressure at the surface is the radiation-pressure term over this
const GREY_PRESSURE_TOLERANCE = 1e-4       # relative change of the pressure that ends the iteration of one depth
const GREY_PRESSURE_ITERATIONS = 10        # and the largest number of iterations
const CONVECTION_TOLERANCE = 1e-3          # relative change of the pressure and of the temperature gradient that ends the convective iterations
const CONVECTION_PASSES = 5                # largest number of passes of the convective integration of one depth
const CONVECTION_TEMPERATURE_MARGIN = 1.0001   # a convective layer is hotter than its upper neighbour by at least this factor
const ALBEDO_TEMPERATURE = degrade(0.433)   # T₀⁴ = 0.433 × albedo × Teff⁴ for a surface temperature from the albedo
const HOPF_COEFFICIENTS = (0.71044609, -0.2830385, 0.57975839, -0.75751038, 0.45026781)

"""
    approximate(τ)

The Hopf function q(τ) of the grey atmosphere, as `ROSSOP` evaluates it: the five-term expansion of Hopf's
function in exponential integrals. For `τ > 160` it is the constant `q(∞) = 0.71044609`.
"""
function approximate(τ::Real)
    a = HOPF_COEFFICIENTS
    x = a[1]
    τ > 160 && return x
    ex = exp(-τ)
    e = integrate(τ)
    for i in 1:4
        e = (ex - τ * e) / i
        x += e * a[i+1]
    end
    x
end

"""
    interpolate(x, y, xx, npol; logy = false)

Lagrange interpolation of order `npol - 1` of the table `y(x)` to the points `xx`, by TLUSTY's `INTERP`: the
`npol` table points around each new point are used, and the extreme intervals use the first or last ones.
With `logy` the interpolation is done on the decimal logarithm of `y`.
"""
function interpolate(x::AbstractVector, y::AbstractVector, xx::AbstractVector, npol::Integer; logy::Bool = false)
    nx = length(x)
    yv = logy ? log10.(y) : y
    ln10 = constants().LN10
    nm = (npol + 1) ÷ 2
    nm1 = nm + 1
    nup = nx + nm1 - npol
    map(xx) do xxx
        i = nm1
        while i <= nup && !(xxx <= x[i])
            i += 1
        end
        i > nup && (i = nup)
        j = i - nm
        jj = j + npol - 1
        yyy = 0.0
        for k in j:jj
            t = 1.0
            for m in j:jj
                m == k && continue
                t *= (xxx - x[m]) / (x[k] - x[m])
            end
            yyy = yv[k] * t + yyy
        end
        logy ? exp(yyy * ln10) : yyy
    end
end

# The Rosseland opacity per gram of a depth of the grey model: that of the continua of the LTE populations at the
# frequencies of `freq` (OPACF0 and MEANOP). TLUSTY takes their occupation probabilities at the electron density of the
# equation of state and with the neutrals of the populations that the depth had last, which `held` keeps
function appraise(freq::Frequencies, atoms::Atoms, work::Abundances; bergfc::Real, popzero::Real, ffedge::Bool, cold,
                  irsct::Bool, irsche::Bool, iophmi::Bool, iophem::Bool, ioph2p::Bool, held::Vector{Float64},
                  spec::Spec, ξ::Real, bfinterp::Bool, kw...)
    profiles = shades(behaviour()) ? shade(spec, atoms, work, freq; ξ, bergfc) : nothing
    # the same at all depths
    crosssections = profiles === nothing ? tabulate(atoms, freq.ν) :
                    unperturbed(behaviour(), tabulate(atoms, freq; bfinterp, ξ))
    points = gauge(behaviour(), freq)           # the points of the mean
    function (id, T, s)
        heavy = s.rho / work.wmm[id]
        perturbers = presume(behaviour(), held[id], atoms, work, id, s.nₑ, T, heavy; bergfc)
        wop, wn = weigh(atoms, s.ne, T; bergfc, perturbers)
        sbf, _, g = balance(atoms, s.nₑ, T, wn)
        pop = populate(atoms, work, id, s.nₑ, T, heavy; bergfc, popzer = popzero, occupation = (wop, wn))
        held[id] = perturb(Structure, atoms, pop)
        lines = profiles === nothing ? nothing : profiles(id, T, s, pop)
        c = absorb(atoms, crosssections, T, s.nₑ, pop, wop, wn, g, sbf; lines, ffedge, bergfc, irsct, irsche, iophmi,
                   iophem, ioph2p, s.neutrals, cold...)
        extinguish!(behaviour(), c, s.nₑ)
        ross, _ = average(view(freq.ν, points), view(freq.w, points), c, T)
        ross / s.rho
    end
end

# 3.02 has the lines in the opacity of the grey model. In 208 the loop of OPACF0 over the transitions ends before it
# sets their populations, so that no line absorbs
shades(::Behaviour) = true
shades(::Tlusty208) = false

# the line profiles of one depth of the grey model, computed for a model that holds that depth alone. The iron lines of
# opacity sampling are left out: TLUSTY computes their cross-sections before there is a model
function shade(spec::Spec, atoms::Atoms, work::Abundances, freq::Frequencies; ξ::Real, bergfc::Real)
    single = isolate(work)
    temp, elec, dens = [0.0], [0.0], [0.0]
    popul = zeros(length(atoms.levels), 1)
    model = Model{Float64}([0.0], temp, elec, dens, Float64[], Float64[], popul)
    function (id, T, s, pop)
        isolate!(single, work, id)
        temp[1], elec[1], dens[1] = T, s.nₑ, s.rho
        popul .= pop
        view(tabulate(spec, atoms, single, model, freq; ξ, bergfc, iron = missing), 1)
    end
end

# the radiation pressure in the convective stage. 3.02's CONTMP no longer computes it, so that it stays zero and the gas
# pressure of a depth is the whole total pressure but for the turbulent one
discard(::Behaviour, prad) = prad
discard(::Tlusty302, prad) = zero(prad)

# 3.02 takes its new default ILGDER = 1
logarithmic(::Behaviour) = false
logarithmic(::Tlusty302) = true

# that of an opacity table, over all its frequencies (MEANOPT)
function appraise(sections::TableSections, atoms::Atoms, work::Abundances; rayleigh::Union{Nothing,Symbol},
                  rayleighHe::Bool,
                  cold, kw...)                       # a table has no levels to dissolve
    c = Continuum(length(sections.table.ν))
    rayleighH2 = get(cold, :rayleighH2, 0)      # hot stars have no molecular sources
    function (id, T, s)
        absorb!(c, sections, T, s.rho, s.ne, s.neutrals; rayleigh, rayleighHe, rayleighH2)
        ross, _ = average(sections.table.ν, sections.w, c, T)
        ross / s.rho
    end
end

# whether the opacities that are given go with `table` (IOPTAB)
vet(freq::Frequencies, atoms::Atoms, table) = vet(freq.treatment, table)
vet(::Treatment, table) = table === nothing || throw(ArgumentError(
    "a model with an opacity table (`table`) takes its TableSections, or frequencies from sample(spec, atoms, table)"))
vet(::Explicit{<:TableSections}, table) = table === nothing || table === :hybrid ||
    throw(ArgumentError("frequencies with a table beside explicit levels take table = :hybrid"))
function vet(::TableSections, atoms::Atoms, table)
    table !== :hybrid ||
        throw(ArgumentError("a table beside explicit levels (table = :hybrid) goes with sample(spec, atoms, table)"))
    isempty(atoms.levels) || throw(ArgumentError("a model with a full opacity table has no explicit levels"))
end

# what does not take an opacity table beside explicit levels
exclude(sections) = nothing
exclude(freq::Frequencies) = background(freq) === nothing ||
    throw(ArgumentError("an opacity table beside explicit levels is implemented in the Rybicki scheme only"))

# whether the equilibrium is solved again for the populations (STEQEQ), which a full opacity table has none of
resolves(::Frequencies) = true
resolves(::TableSections) = false

"""
    solve(spec, atoms, abund, freq) -> Model
    solve(spec, atoms, abund, sections::TableSections) -> Model

The LTE-grey model atmosphere that starts a TLUSTY run (`LTEGR`): temperature from the grey law with the Hopf
function, and the hydrostatic equation integrated on a logarithmic Rosseland-depth scale by a predictor-corrector
method, with the electron density and the Rosseland opacity (of the continuum and line opacity at the frequencies
`freq`; TLUSTY 208 and `Tlusty208()` have no lines in it) from the LTE populations at each step. The result is interpolated to the final Rosseland depths of `idgrey` (0: logarithmic
from `taufir` to `taulas` with the last-but-one point at `taulas - 1`; 1 and 2: the values of the optional record
in `spec.grid`) and carries the LTE level populations.

With `hmix0 > 0` the temperature of the convectively unstable layers is corrected with the mixing-length theory
(`CONTMP`, `nconit` iterations) and the model keeps the integration points. Needs the Irwin partition functions
(`compose(spec; dir)` and `assemble(spec; dir)` with `data/irwin_bc.dat`) below 16000 K.

The keywords are those of `NSTPAR`, by their Julia names ([`KEYWORDS`](@ref)): `nd`, `greynd`, `τ₁`, `τₙ`, `depthmode`,
`hmix`, `turbpressure`, `ξ`, `table`, `Trad`, `albedo`, `ionization0`, `radiationpressure`, `κR₀`, `nconv`, `logderivatives`,
`entropy`, `δTderiv`, `δP`, `updatemass`, `popzero`, `bergfc`, `ifmoff`, `hminus`, `heminus`, `rayleighH`,
`rayleighHe`, `h2plus`,
`topdepth`, `Tsurf`, `mltype`, `rybicki` and, with an opacity table, `rayleigh`. Other keywords are ignored, so
`solve(spec, atoms, abund, freq; keywords...)` can be called with all the keywords of a keyword file. An explicit H⁻ ion
in `spec` switches `hminus` off.

With `molecules = true` (`ifmol`) the gas below `Tmolecules` is in the equilibrium of [`associate`](@ref): the mean mass
per particle and the abundances of the explicit atoms then change with depth, and `rayleighH2`, `h2minus`, `ch`, `oh`,
`ciah2h2`, `ciah2he`, `ciah2h` and `ciahhe` switch on the sources of cool atmospheres (not above `Teff = 15000`). The
model then carries the total particle density. The abundances of `abund` are not changed.

With [`TableSections`](@ref) in place of the frequencies the opacity is that of a table (`ioptab < 0`), with the
scattering of its gas; `atoms` then has no explicit levels, and the model no populations.

Not implemented: the depth scale `idgrey = 3`, external irradiation, models cooler than
the limits of [`neutralize`](@ref) and [`absorb`](@ref), and opacity tables with explicit levels (`ioptab > 0`).
"""
function solve(spec::Spec{T,<:Star}, atoms::Atoms, abund::Abundances, freq::Union{Frequencies,TableSections};
                 nd::Integer = 70, greynd::Integer = 0, τ₁::Real = 1e-7, τₙ::Real = 316.0,
                 depthmode::Symbol = :rosseland,
                 hmix::Real = -1.0, turbpressure::Bool = true, ξ::Real = 0.0, table::Union{Nothing,Symbol} = nothing,
                 Trad::Real = 0.0,
                 albedo::Real = 0.0, ionization0::Real = 1.0, radiationpressure::Bool = true, κR₀::Real = 0.4,
                 nconv::Integer = 0, logderivatives::Bool = logarithmic(behaviour()), entropy::Bool = true, δTderiv::Real = 0.01,
                 δP::Real = 0.01, updatemass::Bool = true, popzero::Real = 1e-20, bergfc::Real = 1.0,
                 ifmoff::Bool = false,
                 hminus::Bool = true, heminus::Bool = true, rayleighH::Bool = true, rayleighHe::Bool = true,
                 h2plus::Bool = true, rayleighH2::Bool = true, h2minus::Bool = true, ch::Bool = true, oh::Bool = true,
                 ciah2h2::Bool = true, ciah2he::Bool = true, ciah2h::Bool = true, ciahhe::Bool = true,
                 rybicki::Union{Nothing,Symbol} = nothing, topdepth::Integer = 31, Tsurf::Real = 0.0,
                 mltype::Symbol = :ml1, rayleigh::Union{Nothing,Symbol} = :analytic,
                 kw...) where {T}
    star = spec.object
    hasanion(spec) && (hminus = false)             # an explicit H⁻ ion switches off the additional H⁻ opacity (INITIA)
    aconml, bconml, cconml = mix(mltype)
    vturb = stir(ξ, turbpressure)              # of the turbulent pressure, which only the convective layers count
    admit(:table, table); admit(:rayleigh, rayleigh); admit(:rybicki, rybicki); admit(:depthmode, depthmode)
    vet(freq, atoms, table)
    exclude(freq)
    Trad == 0 || throw(ArgumentError("external irradiation (trad ≠ 0) is not implemented"))
    idepth = depthmode
    idepth === :columnmass && throw(ArgumentError("a given mass-depth scale (depthmode = :columnmass) is not implemented"))

    nd0 = nd
    nd = greynd == 0 ? nd0 : greynd
    nd <= length(abund.wmm) || throw(ArgumentError("the grey model has more depth points than the abundance tables"))
    grav = weigh(star)
    teff = star.teff
    K = constants()
    bolk = K.BOLTZMANN
    tsurf = Tsurf
    albedo > 0 && tsurf == 0 && (tsurf = (ALBEDO_TEMPERATURE * albedo)^0.25)
    hopf0 = tsurf != 0 ? 4 * tsurf^4 / 3 : 0.0
    t4 = teff^4
    anerel = (ionization0 - 0.5) / ionization0
    anerel < GREY_ANEREL_MIN && (anerel = GREY_ANEREL_MIN)

    # Rosseland-depth scale of the integration: logarithmically equidistant between taufir and taulas
    dml0 = log(τ₁)
    dlgm = (log(τₙ) - dml0) / (nd - 1)
    tau0 = [dml0 + (i - 1) * dlgm for i in 1:nd]
    tau = exp.(tau0)

    dprad = !radiationpressure ? 0.0 : K.RADCON * t4
    prad0 = dprad / EDDINGTON_FACTOR
    abros = κR₀

    temp0 = zeros(nd)
    elec0 = zeros(nd)
    dens0 = zeros(nd)
    depth = zeros(nd)
    ptotal = zeros(nd)
    pgs = zeros(nd)
    abrosd = zeros(nd)

    # with molecules the mean mass and the abundances of the explicit atoms change with depth
    composition = Composition(abund; conserve = conserves(behaviour(), rybicki))
    (; conserve, pressures) = composition
    work = composition.abund
    warm = star.teff > NO_MOLECULES_TEFF
    cold = enable(star; rayleighH2, h2minus, ch, oh, ciah2h2, ciah2he, ciah2h, ciahhe, induced = work.induced)

    held = zeros(nd)                           # the perturbing neutrals of each depth
    rosseland = appraise(freq, atoms, work; bergfc, popzero, held, ffedge = ifmoff, cold, irsct = rayleighH,
                         irsche = rayleighHe, iophmi = hminus, iophem = heminus, ioph2p = !warm && h2plus,
                         rayleigh, rayleighHe, spec, ξ, bfinterp = get(kw, :bfinterp, true))

    # The gas of one depth point at temperature Tm and total particle density N (ELDENS): the electron density `ne` of
    # the particle balance, the mass density and the neutrals that the opacity takes. With molecules TLUSTY then solves
    # the equilibrium again at this density (STEQEQ), and the electron density `nₑ` of that goes into the populations
    function gas(id, Tm, an)
        s = react!(composition, atoms, id, Tm, an, anerel)
        anerel = s.anerel
        nₑ = resolves(freq) && molecular(work, Tm) && conserve ? refine(work, id, Tm, s.ρ, s.ne; pressures) : s.ne
        (; s.ne, nₑ, rho = s.ρ, neutrals = composition.neutrals[id])
    end

    # state of the opacity of one depth point, as ROSSOP computes it
    function rossop(id, p, taur)
        x = hopf0 > 0 ? hopf0 : approximate(taur)
        Tm = (0.75 * t4 * (taur + x))^0.25
        an = p / Tm / bolk
        s = gas(id, Tm, an)
        (; T = Tm, s.ne, s.nₑ, s.rho, abross = rosseland(id, Tm, s), an)
    end

    # part 1: hydrostatic equilibrium on the Rosseland scale, a predictor-corrector method
    plog = plog1 = plog2 = plog3 = plog4 = 0.0
    dplog = dplog1 = dplog2 = dplog3 = 0.0
    for i in 1:nd
        taur = tau[i]
        pnew = 0.0
        err = 1.0
        if i == 1
            plog = log(grav / abros * taur + prad0)
        elseif i <= 4
            plog = plog1 + dplog1
        else
            plog = (3 * plog4 + 8 * dplog1 - 4 * dplog2 + 8 * dplog3) / 3
        end
        j = 0
        local ptot, p, s
        while true
            ptot = exp(plog)
            p = ptot - taur * dprad - prad0
            j += 1
            s = rossop(i, p, taur)
            abros = s.abross
            dplog = grav / abros * taur / ptot * dlgm
            (err > GREY_PRESSURE_TOLERANCE && j < GREY_PRESSURE_ITERATIONS) || break
            if i == 1
                pnew = log(grav / abros * taur + prad0)
            elseif i <= 4
                pnew = (plog + 2 * plog1 + dplog + dplog1) / 3
            else
                pnew = (126 * plog1 - 14 * plog3 + 9 * plog4 + 42 * dplog + 108 * dplog1 - 54 * dplog2 + 24 * dplog3) / 121
            end
            err = abs(pnew - plog)
            plog = pnew
        end
        plog4, plog3, plog2, plog1 = plog3, plog2, plog1, plog
        dplog3, dplog2, dplog1 = dplog2, dplog1, dplog
        temp0[i] = s.T
        elec0[i] = s.nₑ
        depth[i] = (ptot - prad0) / grav
        dens0[i] = work.wmm[i] * (s.an - s.ne)
        ptotal[i] = ptot
        pgs[i] = p
        abrosd[i] = s.abross
    end

    # part 2: the temperature in convectively unstable layers, by the mixing-length theory (CONTMP); this replaces the
    # interpolation of part 3, so the model keeps the depth points of the integration
    if hmix > 0
        nconit = nconv == 0 ? 10 : nconv
        temp = copy(temp0)
        elec = copy(elec0)
        dens = copy(dens0)
        dm = copy(depth)
        flxto0 = K.SIG4P * t4
        deltr = zeros(nd)
        for id in 2:nd
            deltr[id] = !logderivatives ?
                (temp[id] - temp[id-1]) / (ptotal[id] - ptotal[id-1]) * (ptotal[id] + ptotal[id-1]) / (temp[id] + temp[id-1]) :
                log(temp[id] / temp[id-1]) / log(ptotal[id] / ptotal[id-1])
        end
        tempr = copy(temp)
        pradt = zeros(nd)
        icon0 = zeros(Int, nd)
        errt = CONVECTION_TOLERANCE
        deltc = delt0 = chant0 = pgm = pradm = 0.0
        mixing(id, t0, pt0, pg0, pr0, ab0, delr) = mix(work, id, t0, pt0, pg0, pr0, ab0, delr;
            hmix = hmix, grav, flux = flxto0, aconml, bconml, cconml,
            dift = δTderiv, difp = δP, ifentr = entropy, anerel, pressures, tau = reveal(behaviour(), tau[id]))
        for iconit in 1:nconit
            iconbe = 0
            for id in 1:nd
                Tk = temp[id]
                ptot = ptotal[id]
                pgas = pgs[id]
                pturb = dens[id] * vturb^2 / 2
                prad = discard(behaviour(), ptot - pgas - pturb)
                pradt[id] = prad
                icon0[id] = 0
                if id > 1
                    j = 0
                    iconit == 1 && (Tk = Tk - tempr[id-1] + temp[id-1])
                    tm = temp[id-1]
                    Tk < 0 && (Tk = tm)
                    ptotm = ptotal[id-1]
                    pt0 = !logderivatives ? 0.5 * (ptot + ptotm) : sqrt(ptot * ptotm)
                    delr = deltr[id]
                    while true
                        j += 1
                        told = Tk
                        if !logderivatives
                            t0 = 0.5 * (Tk + tm)
                            pg0 = 0.5 * (pgas + pgm)
                            pr0 = 0.5 * (prad + pradm)
                            ab0 = 0.5 * (abrosd[id] + abrosd[id-1])
                        else
                            t0 = sqrt(Tk * tm)
                            pg0 = sqrt(pgas * pgm)
                            pr0 = sqrt(prad * pradm)
                            ab0 = sqrt(abrosd[id] * abrosd[id-1])
                        end
                        (id >= nd - 2 && iconbe == 0) && break
                        m = mixing(id, t0, pt0, pg0, pr0, ab0, delr)
                        anerel = m.anerel
                        (m.flxcnv == 0 || id < topdepth) && break
                        icon0[id] = 1
                        iconbe = 1
                        x = solve(m.a, m.b, m.ddel)
                        delta0 = m.grdadb + m.b * x + x * x
                        reff = delta0 / delr
                        prad = discard(behaviour(), pradm + (tau[id] - tau[id-1]) * dprad * reff)
                        pradt[id] = prad
                        pgas = ptot - prad - pturb
                        if !logderivatives
                            fac = delta0 * (ptot - ptotm) / (ptot + ptotm)
                            Tk = tm * (1 + fac) / (1 - fac)
                            Tk < tm && (Tk = tm)
                        else
                            Tk = tm * (ptot / ptotm)^delta0
                            Tk < tm && (Tk = tm * CONVECTION_TEMPERATURE_MARGIN)
                        end
                        (abs(1 - Tk / told) > errt && j < 10) || break
                    end
                    icon0[id] == 0 && icon0[id-1] == 1 && (deltc = delt0)
                end
                delt0 = temp[id] - Tk
                temp[id] != 0 && (chant0 = abs((Tk - temp[id]) / temp[id]))
                temp[id] = Tk
                iconit > 1 && icon0[id] == 0 && iconbe == 1 && (temp[id] = Tk - deltc)
                pgm = pgas
                pradm = prad
                pgs[id] = pgas
            end
            # new electron density, density, opacity and column mass
            anerel = elec[1] / (dens[1] / work.wmm[1] + elec[1])
            for id in 1:nd
                Tk = temp[id]
                itint = 0
                while true
                    itint += 1
                    an = pgs[id] / Tk / bolk
                    s = gas(id, Tk, an)
                    elec[id] = s.nₑ
                    dens[id] = s.rho
                    abros = rosseland(id, Tk, s)
                    ptold = ptotal[id]
                    if updatemass
                        dm[id] = id == 1 ? tau[1] / abros : dm[id-1] + (tau[id] - tau[id-1]) / 0.5 / (abrosd[id-1] + abros)
                        ptotal[id] = dm[id] * grav + prad0
                        pgs[id] = ptotal[id] - pradt[id] - dens[id] * vturb^2 / 2
                    end
                    abrosd[id] = abros
                    ((ptotal[id] - ptold) / ptold < CONVECTION_TOLERANCE || itint > CONVECTION_PASSES) && break
                end
            end
        end
        totn = dens ./ work.wmm[1:nd] .+ elec
        popul = zeros(length(atoms.levels), nd)
        for id in 1:nd
            resolves(freq) && molecular(work, temp[id]) && conserve &&
                (elec[id] = refine(work, id, temp[id], dens[id], elec[id]; pressures))
            popul[:, id] = populate(atoms, work, id, elec[id], temp[id], dens[id] / work.wmm[id];
                                       bergfc = bergfc, popzer = popzero, perturbers = held[id])
        end
        return Model(dm, temp, elec, dens; totn, popul)
    end

    retains(behaviour(), idepth) && return leave(atoms, work, depth, temp0, elec0, dens0, nd0; bergfc, popzero, held)

    # part 3: interpolation to the depth scale of the following calculation
    tauf, taul, tau2 = τ₁, τₙ, τₙ - 1
    g = spec.grid
    if idepth === :limits
        (g === nothing || g.mode != 1) && throw(ArgumentError("idgrey = 1 needs the depth record of the input file"))
        tauf, tau2, taul = g.values[1], g.values[2], g.values[3]
    end
    if idepth === :rosseland || idepth === :limits
        dml0 = log(tauf)
        if taul > 0
            dlgm = (log(tau2) - dml0) / (nd0 - 2)
            tauout = [i < nd0 ? dml0 + (i - 1) * dlgm : log(taul) for i in 1:nd0]
        else
            dlgm = (log(tau2) - dml0) / (nd0 - 1)
            tauout = [dml0 + (i - 1) * dlgm for i in 1:nd0]
        end
    else
        (g === nothing || g.mode != 2) && throw(ArgumentError("idgrey = 2 needs the depth record of the input file"))
        tauout = log.(g.values[1:nd0])
    end
    tauin = log.(tau)
    dm = exp.(interpolate(tauin, log.(depth), tauout, 3))
    temp = interpolate(tauin, temp0, tauout, 3)
    elec = interpolate(tauin, elec0, tauout, 3; logy = true)
    dens = interpolate(tauin, dens0, tauout, 3; logy = true)
    totn = dens ./ work.wmm[1:nd0] .+ elec

    # LTE populations at the final points
    popul = zeros(length(atoms.levels), nd0)
    for id in 1:nd0
        work.molecules && settle!(behaviour(), composition, id, temp[id], dens[id], elec, totn, resolves(freq))
        popul[:, id] = populate(atoms, work, id, elec[id], temp[id], dens[id] / work.wmm[id];
                                   bergfc = bergfc, popzer = popzero, perturbers = held[id])
    end
    Model(dm, temp, elec, dens; totn, popul)
end

# Whether part 3 of the grey model is skipped. TLUSTY 3.02 tests `IDEPTH.EQ.1` where it means `.LE.1`, so with the
# default depth scale the model stays on the grid that it was integrated on.
retains(::Behaviour, idepth::Symbol) = false
retains(::Tlusty302, idepth::Symbol) = idepth === :rosseland

# the model on the integration grid
function leave(atoms::Atoms, work, depth, temp, elec, dens, nd::Integer; bergfc::Real, popzero::Real,
               held::Vector{Float64})
    length(depth) == nd ||
        throw(ArgumentError("TLUSTY 3.02 leaves a grey model on the greynd depths of its integration, which is not reproduced"))
    totn = dens ./ work.wmm[1:nd] .+ elec
    popul = zeros(length(atoms.levels), nd)
    for id in 1:nd
        popul[:, id] = populate(atoms, work, id, elec[id], temp[id], dens[id] / work.wmm[id];
                                   bergfc = bergfc, popzer = popzero, perturbers = held[id])
    end
    Model(depth, temp, elec, dens; totn, popul)
end

# The gas at a depth of the final grid, whose temperature and density are interpolated, when the model has molecules.
# TLUSTY keeps the mean mass and the abundances of the depth of the same number of the integration grid and, where the
# mean mass follows the molecules, takes a new electron density from the equilibrium.
function settle!(::Tlusty, s::Composition, id::Integer, T::Real, ρ::Real, elec, totn, repeat::Bool)
    repeat && molecular(s.abund, T) && s.conserve &&
        (elec[id] = refine(s.abund, id, T, ρ, elec[id]; pressures = s.pressures))
    nothing
end

# the equilibrium of the temperature and density of the depth
function settle!(::Corrected, s::Composition, id::Integer, T::Real, ρ::Real, elec, totn, repeat::Bool)
    c, pressures = s.abund, s.pressures
    anerel = elec[id] / totn[id]
    if molecular(c, T)
        N, _, anerel = neutralize(c, id, T, Density(ρ), anerel; pressures)
        mixture = react(c, id, T, N, anerel; pressures)
        update!(c, id, mixture, N)
        elec[id], totn[id] = mixture.elec, N
    else
        restore!(c, id)
        totn[id] = ρ / c.wmm[id] + elec[id]
    end
    nothing
end
