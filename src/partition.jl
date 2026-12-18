# Partition functions of the chemical elements, after `PARTF` and `PFCNO` of TLUSTY.
#
# The standard evaluation is for hydrogen through zinc, for the neutral and the first four ionization stages,
# basically after Traving, Baschek and Holweger (Abhandlungen Hamburger Sternwarte, Band VIII, Nr. 1, 1966).
# Not implemented yet: the Irwin partition functions (`iirwin > 0` below 16000 K), the Opacity Project
# fractions, user-supplied functions, the special treatment of Fe and Ni stages 4 to 9 and the functions
# of elements heavier than zinc.

const SERIES_START = let s = cumsum(PARTITION_NSERIES); s .- PARTITION_NSERIES .+ 1 end
const TERM_START = let s = cumsum(PARTITION_NTERMS); s .- PARTITION_NTERMS .+ 1 end

# literals of PARTF and PFCNO that Fortran evaluates in single precision
const LN10_PF = single(2.30258029299405)

"""
    partition(atom, stage, T, ne, xmax; irwin = 0) -> (u, dudT, dudne)

The partition function `u` of an ion, with its derivatives with respect to temperature and electron density.
`atom` is the atomic number, `stage` the ionization stage (1 for the neutral), and `xmax` the principal
quantum number of the last bound level that is counted.
"""
function partition(atom::Integer, stage::Integer, T::Real, ne::Real, xmax::Real; irwin::Integer = 0,
                   table::Union{Nothing,IrwinTable} = nothing)
    (atom <= 0 || stage <= 0) && throw(ArgumentError("user-supplied partition functions are not supported yet"))
    if atom == 26 && 4 <= stage <= 9 || atom == 28 && 4 <= stage <= 9
        throw(ArgumentError("partition functions of Fe and Ni stages 4-9 are not supported yet"))
    end
    if stage > 5
        atom < stage && return (1.0, 0.0, 0.0)
        atom > 8 && return (Float64(PARTITION_GROUND[atom-stage+1]), 0.0, 0.0)
        return (pfcno(atom, stage, T, ne), 0.0, 0.0)
    end
    if irwin > 0 && T < 16000 && stage <= 2
        table === nothing && throw(ArgumentError("Irwin partition functions (iirwin > 0, T < 16000 K) need the data file irwin_orig.dat; give its directory with `dir`"))
        return (irwinpf(table, atom, stage, T)[1], 0.0, 0.0)
    end
    atom <= 30 || throw(ArgumentError("partition functions of elements above zinc are not supported yet"))
    i0 = PARTITION_INDEX[stage, atom]
    i0 <= 0 && return (Float64(-i0), 0.0, 0.0)

    qz = Float64(stage)
    thet = 5.0404e3 / T
    a = single(31.321) * qz * qz * thet
    xmax2 = xmax * xmax
    qq = xmax / 4 * (xmax2 + xmax + 1 / 6 + a + a * a * 0.5 / xmax2)
    qas1 = xmax * (1 / 3) * (xmax2 + 1.5 * xmax + 0.5)
    is0 = SERIES_START[i0]
    iss = is0 + PARTITION_NSERIES[i0] - 1
    su1 = su2 = sqa = sqq = sqt = sq2 = 0.0
    for k in is0:iss
        xxl = Float64(PARTITION_XL[k])
        gpr = PARTITION_GPR[k]
        chi = Float64(PARTITION_CHI[k])
        x = chi * thet
        ex = x < 30 ? exp(-x * LN10_PF) : 0.0
        sqq += gpr * ex
        qas = (qas1 - xxl * (1 / 3) * (xxl * xxl + 1.5 * xxl + 0.5) + (xmax - xxl) * (1 + a * 0.5 / xxl / xmax) * a) * gpr * ex
        sqa += qas
        sq2 += qas * chi
        sqt += gpr * (xmax - xxl) * (1 + a / xmax / xxl) * ex
        m0 = TERM_START[k]
        m1 = m0 + PARTITION_NTERMS[k] - 1
        al1 = al2 = 0.0
        for m in m0:m1
            gam = Float64(PARTITION_GAMMA[m])
            xg = gam * thet
            if xg <= 20
                xm = exp(-xg * LN10_PF) * Float64(PARTITION_ALPHA[m])
                al1 += xm
                al2 += gam * xm
            end
        end
        su1 += al1
        su2 += al2
    end
    u = Float64(PARTITION_G0[i0])
    u = u + su1 + sqa
    u < 0 && (u = Float64(PARTITION_G0[i0]))
    dut = (single(2.302580293) * thet * (su2 + sq2) + qq * sqq - a * sqt) / T
    dun = -qq * sqq / ne
    (u, dut, dun)
end

"""
    pfcno(atom, stage, T, ne) -> u

Partition functions of the high ions of carbon, nitrogen and oxygen (`PFCNO`): H-like C VI, N VII and
O VIII with a pressure-ionization cutoff, He-like N VI and O VII (constant 1), and O VI after
Sparks and Fischel (1971).
"""
function pfcno(atom::Integer, stage::Integer, T::Real, ne::Real)
    (6 <= atom <= 8 && stage > 5) || throw(ArgumentError("PFCNO gives no partition function for atom $atom, stage $stage"))
    stage > atom && return 1.0
    tk = Constants.BOLTZMANN * T
    izit = atom - stage
    pf = 0.0
    if izit == 0                                  # H-like
        anel = log(ne)
        aa = single(0.09) * exp(anel / 6) / sqrt(T)
        anel23 = exp(-single(2 / 3) * anel)
        z = Float64(stage)
        z2 = z * z
        cbz = 2 * 8.59e14 * z * z * z
        e0kt = Constants.EH * z2 / tk
        p1, p2, p3, p4, p5 = single(0.1402), single(0.1285), 1.0, single(3.15), 4.0
        for n in 1:NLMX
            xn = Float64(n)
            xn2 = xn * xn
            if xn <= single(3.01)
                xkn = 1.0
            else
                xn1 = 1 / (xn + 1)
                xkn = single(16 / 3) * xn * xn1 * xn1
            end
            beta = cbz * xkn / xn2 / xn2 * anel23
            x = exp(p4 * log(1 + p3 * aa))
            c1 = p1 * (x + p5 * (z - 1) * aa * aa * aa)
            c2 = p2 * x
            f = (c1 * beta * beta * beta) / (1 + c2 * beta * sqrt(beta))
            wi = f / (1 + f)
            pf += xn2 * wi * exp(-e0kt / xn2)
        end
        pf *= 2
    elseif izit == 1                              # He-like
        pf = 1.0
    elseif izit == 2                              # O VI
        pf = T < 18000 ? 2.0 : ovi(T, ne, tk)
    end
    pf
end

# the O VI table of PFCNO: interpolation in log electron pressure and temperature
function ovi(T, ne, tk)
    tt, pn = OVI_TEMPERATURE, OVI_PRESSURE
    pne = log10(ne * tk)
    t0 = single(0.001) * T
    if pne < pn[1]
        j1 = j2 = 1
    elseif pne > pn[10]
        j1 = j2 = 10
    else
        j = 10
        for jj in 1:9
            if pne >= pn[jj] && pne < pn[jj+1]
                j = jj
                break
            end
        end
        j1 = j
        j2 = min(j + 1, 10)
    end
    i = 35
    for ii in 1:34
        if t0 >= tt[ii] && t0 < tt[ii+1]
            i = ii
            break
        end
    end
    i1, i2 = i, min(i + 1, 35)
    if t0 > tt[35]
        i1 = i2 = 35
    end
    if i2 <= 24
        px1 = px2 = OVI_LOW[i1]
        py1 = py2 = OVI_LOW[i2]
    elseif i1 == 24
        px1 = px2 = OVI_LOW[i1]
        py1 = OVI_TABLE[i2-24, j1]
        py2 = OVI_TABLE[i2-24, j2]
    else
        px1 = OVI_TABLE[i1-24, j1]
        px2 = OVI_TABLE[i1-24, j2]
        py1 = OVI_TABLE[i2-24, j1]
        py2 = OVI_TABLE[i2-24, j2]
    end
    px = px1 + (pne - pn[j1]) * (px2 - px1)
    py = py1 + (pne - pn[j1]) * (py2 - py1)
    delt = tt[i2] - tt[i1]
    pf = delt != 0 ? px + (t0 - tt[i1]) * ((py - px) / delt) : px
    exp(single(2.302585093) * pf)
end
