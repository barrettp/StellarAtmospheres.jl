"""
    expint(x)

The first exponential integral E₁(x), by the rational approximations of TLUSTY's `EXPINT` (absolute error ~1e-7;
its coefficients are single-precision numbers).
"""
function expint(x::Real)
    s(v) = Float64(Float32(v))
    if x <= 1
        a1, a2, a3, a4, a5, a6 = s(-0.57721566), s(0.99999193), s(-0.24991055), s(0.05519968), s(-0.00976004), s(0.00107857)
        return -log(x) + a1 + x * (a2 + x * (a3 + x * (a4 + x * (a5 + x * a6))))
    else
        b1, b2, b3, b4 = s(0.2677734343), s(8.6347608925), s(18.059016973), s(8.5733287401)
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
const ALBEDO_TEMPERATURE = single(0.433)   # T₀⁴ = 0.433 × albedo × Teff⁴ for a surface temperature from the albedo
const HOPF_COEFFICIENTS = (0.71044609, -0.2830385, 0.57975839, -0.75751038, 0.45026781)

"""
    hopf(τ)

The Hopf function q(τ) of the grey atmosphere, as `ROSSOP` evaluates it: the five-term expansion of Hopf's
function in exponential integrals. For `τ > 160` it is the constant `q(∞) = 0.71044609`.
"""
function hopf(τ::Real)
    a = HOPF_COEFFICIENTS
    x = a[1]
    τ > 160 && return x
    ex = exp(-τ)
    e = expint(τ)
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

"""
    ltegrey(spec, atoms, chem, freq) -> Model

The LTE-grey model atmosphere that starts a TLUSTY run (`LTEGR`): temperature from the grey law with the Hopf
function, and the hydrostatic equation integrated on a logarithmic Rosseland-depth scale by a predictor-corrector
method, with the electron density and the Rosseland opacity (of the continuum opacity at the frequencies `freq`) from
the LTE populations at each step. The result is interpolated to the final Rosseland depths of `idgrey` (0: logarithmic
from `taufir` to `taulas` with the last-but-one point at `taulas - 1`; 1 and 2: the values of the optional record
in `spec.grid`) and carries the LTE level populations.

With `hmix0 > 0` the temperature of the convectively unstable layers is corrected with the mixing-length theory
(`CONTMP`, `nconit` iterations) and the model keeps the integration points. Needs the Irwin partition functions
(`chemistry(spec; dir)` and `atoms(spec; dir)` with `data/irwin_bc.dat`) below 16000 K.

Not implemented: turbulent pressure in the convective model, the depth scale `idgrey = 3`, external irradiation, models cooler than
the limits of [`electrons`](@ref) and [`continuum`](@ref), and opacity tables.
"""
function ltegrey(spec::Spec{T}, atoms::Atoms, chem::Chemistry, freq::Frequencies) where {T}
    spec.object isa Star || throw(ArgumentError("the LTE-grey model of accretion disks is not implemented"))
    star = spec.object
    r = resolve(spec.options; lte = spec.lte, ltgrey = spec.ltgrey, teff = star.teff)
    o = r.options
    o.hmix0 > 0 && o.ipturb != 0 && o.vtb > 0 && throw(ArgumentError("turbulent pressure in the convective model is not implemented"))
    o.ioptab == 0 || throw(ArgumentError("opacity tables (ioptab ≠ 0) are not implemented"))
    o.trad == 0 || throw(ArgumentError("external irradiation (trad ≠ 0) is not implemented"))
    idepth = o.idgrey
    idepth == 3 && throw(ArgumentError("a given mass-depth scale (idgrey = 3) is not implemented"))

    nd0 = o.nd
    nd = o.ndgrey == 0 ? nd0 : o.ndgrey
    nd <= length(chem.wmm) || throw(ArgumentError("the grey model has more depth points than the abundance tables"))
    grav = gravity(star)
    teff = star.teff
    K = constants()
    bolk = K.BOLTZMANN
    tsurf = o.tsurf
    o.albave > 0 && tsurf == 0 && (tsurf = (ALBEDO_TEMPERATURE * o.albave)^0.25)
    hopf0 = tsurf != 0 ? 4 * tsurf^4 / 3 : 0.0
    t4 = teff^4
    anerel = (o.dion0 - 0.5) / o.dion0
    anerel < GREY_ANEREL_MIN && (anerel = GREY_ANEREL_MIN)

    # Rosseland-depth scale of the integration: logarithmically equidistant between taufir and taulas
    dml0 = log(o.taufir)
    dlgm = (log(o.taulas) - dml0) / (nd - 1)
    tau0 = [dml0 + (i - 1) * dlgm for i in 1:nd]
    tau = exp.(tau0)

    dprad = o.ifprad == 0 ? 0.0 : K.RADCON * t4
    prad0 = dprad / EDDINGTON_FACTOR
    abros = o.abros0

    temp0 = zeros(nd)
    elec0 = zeros(nd)
    dens0 = zeros(nd)
    depth = zeros(nd)
    ptotal = zeros(nd)
    pgs = zeros(nd)
    abrosd = zeros(nd)

    # Rosseland opacity per gram of one depth point from the LTE populations (OPACF0 and MEANOP)
    function rosseland(id, Tm, ne, rho)
        wop, wn = weights(atoms, ne, Tm; bergfc = o.bergfc)
        sbf, _, g = sabolf(atoms, ne, Tm, wn)
        pop = populations(atoms, chem, id, ne, Tm, rho / chem.wmm[id]; bergfc = o.bergfc, popzer = o.popzer)
        c = continuum(atoms, freq.ν, Tm, ne, pop, wop, wn, g, sbf; ffedge = o.ifmoff > 0, bergfc = o.bergfc,
                      irsct = o.irsct, irsche = o.irsche, iophmi = o.iophmi, iophem = o.iophem,
                      ioph2p = star.teff > 15000 ? 0 : o.ioph2p)
        ross, _ = means(freq.ν, freq.w, c, Tm)
        ross / rho
    end

    # state of the opacity of one depth point, as ROSSOP computes it
    function rossop(id, p, taur)
        x = hopf0 > 0 ? hopf0 : hopf(taur)
        Tm = (0.75 * t4 * (taur + x))^0.25
        an = p / Tm / bolk
        ne, anerel, = electrons(chem, id, Tm, an, anerel)
        rho = chem.wmm[id] * (an - ne)
        wop, wn = weights(atoms, ne, Tm; bergfc = o.bergfc)
        sbf, _, g = sabolf(atoms, ne, Tm, wn)
        (; T = Tm, ne, rho, abross = rosseland(id, Tm, ne, rho), an)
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
        elec0[i] = s.ne
        depth[i] = (ptot - prad0) / grav
        dens0[i] = chem.wmm[i] * (s.an - s.ne)
        ptotal[i] = ptot
        pgs[i] = p
        abrosd[i] = s.abross
    end

    # part 2: the temperature in convectively unstable layers, by the mixing-length theory (CONTMP); this replaces the
    # interpolation of part 3, so the model keeps the depth points of the integration
    if o.hmix0 > 0
        nconit = o.nconit == 0 ? 10 : o.nconit
        temp = copy(temp0)
        elec = copy(elec0)
        dens = copy(dens0)
        dm = copy(depth)
        flxto0 = K.SIG4P * t4
        deltr = zeros(nd)
        for id in 2:nd
            deltr[id] = o.ilgder == 0 ?
                (temp[id] - temp[id-1]) / (ptotal[id] - ptotal[id-1]) * (ptotal[id] + ptotal[id-1]) / (temp[id] + temp[id-1]) :
                log(temp[id] / temp[id-1]) / log(ptotal[id] / ptotal[id-1])
        end
        tempr = copy(temp)
        pradt = zeros(nd)
        icon0 = zeros(Int, nd)
        errt = CONVECTION_TOLERANCE
        deltc = delt0 = chant0 = pgm = pradm = 0.0
        mixing(id, t0, pt0, pg0, pr0, ab0, delr) = mixinglength(chem, id, t0, pt0, pg0, pr0, ab0, delr;
            hmix = o.hmix0, grav, flux = flxto0, aconml = r.aconml, bconml = r.bconml, cconml = r.cconml,
            dift = o.dift, difp = o.difp, ifentr = o.ifentr, anerel)
        for iconit in 1:nconit
            iconbe = 0
            for id in 1:nd
                Tk = temp[id]
                ptot = ptotal[id]
                pgas = pgs[id]
                prad = ptot - pgas
                pradt[id] = prad
                icon0[id] = 0
                if id > 1
                    j = 0
                    iconit == 1 && (Tk = Tk - tempr[id-1] + temp[id-1])
                    tm = temp[id-1]
                    Tk < 0 && (Tk = tm)
                    ptotm = ptotal[id-1]
                    pt0 = o.ilgder == 0 ? 0.5 * (ptot + ptotm) : sqrt(ptot * ptotm)
                    delr = deltr[id]
                    while true
                        j += 1
                        told = Tk
                        if o.ilgder == 0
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
                        (m.flxcnv == 0 || id < o.idconz) && break
                        icon0[id] = 1
                        iconbe = 1
                        x = cubic(m.a, m.b, m.ddel)
                        delta0 = m.grdadb + m.b * x + x * x
                        reff = delta0 / delr
                        prad = pradm + (tau[id] - tau[id-1]) * dprad * reff
                        pradt[id] = prad
                        pgas = ptot - prad
                        if o.ilgder == 0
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
            anerel = elec[1] / (dens[1] / chem.wmm[1] + elec[1])
            for id in 1:nd
                Tk = temp[id]
                itint = 0
                while true
                    itint += 1
                    an = pgs[id] / Tk / bolk
                    ne, anerel, = electrons(chem, id, Tk, an, anerel)
                    elec[id] = ne
                    dens[id] = chem.wmm[id] * (an - ne)
                    abros = rosseland(id, Tk, ne, dens[id])
                    ptold = ptotal[id]
                    if o.ichanm > 0
                        dm[id] = id == 1 ? tau[1] / abros : dm[id-1] + (tau[id] - tau[id-1]) / 0.5 / (abrosd[id-1] + abros)
                        ptotal[id] = dm[id] * grav + prad0
                        pgs[id] = ptotal[id] - pradt[id]
                    end
                    abrosd[id] = abros
                    ((ptotal[id] - ptold) / ptold < CONVECTION_TOLERANCE || itint > CONVECTION_PASSES) && break
                end
            end
        end
        totn = dens ./ chem.wmm[1:nd] .+ elec
        popul = zeros(length(atoms.levels), nd)
        for id in 1:nd
            popul[:, id] = populations(atoms, chem, id, elec[id], temp[id], dens[id] / chem.wmm[id];
                                       bergfc = o.bergfc, popzer = o.popzer)
        end
        return Model(dm, temp, elec, dens; totn, popul)
    end

    # part 3: interpolation to the depth scale of the following calculation
    tauf, taul, tau2 = o.taufir, o.taulas, o.taulas - 1
    g = spec.grid
    if idepth == 1
        (g === nothing || g.mode != 1) && throw(ArgumentError("idgrey = 1 needs the depth record of the deck"))
        tauf, tau2, taul = g.values[1], g.values[2], g.values[3]
    end
    if idepth <= 1
        dml0 = log(tauf)
        if taul > 0
            dlgm = (log(tau2) - dml0) / (nd0 - 2)
            tauout = [i < nd0 ? dml0 + (i - 1) * dlgm : log(taul) for i in 1:nd0]
        else
            dlgm = (log(tau2) - dml0) / (nd0 - 1)
            tauout = [dml0 + (i - 1) * dlgm for i in 1:nd0]
        end
    else
        (g === nothing || g.mode != 2) && throw(ArgumentError("idgrey = 2 needs the depth record of the deck"))
        tauout = log.(g.values[1:nd0])
    end
    tauin = log.(tau)
    dm = exp.(interpolate(tauin, log.(depth), tauout, 3))
    temp = interpolate(tauin, temp0, tauout, 3)
    elec = interpolate(tauin, elec0, tauout, 3; logy = true)
    dens = interpolate(tauin, dens0, tauout, 3; logy = true)
    totn = dens ./ chem.wmm[1:nd0] .+ elec

    # LTE populations at the final points
    popul = zeros(length(atoms.levels), nd0)
    for id in 1:nd0
        popul[:, id] = populations(atoms, chem, id, elec[id], temp[id], dens[id] / chem.wmm[id];
                                   bergfc = o.bergfc, popzer = o.popzer)
    end
    Model(dm, temp, elec, dens; totn, popul)
end
