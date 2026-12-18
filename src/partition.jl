# Partition functions of the chemical elements, after `PARTF` and `PFCNO` of TLUSTY.
#
# The standard evaluation is for hydrogen through zinc, for the neutral and the first four ionization stages,
# basically after Traving, Baschek and Holweger (Abhandlungen Hamburger Sternwarte, Band VIII, Nr. 1, 1966).
# Not implemented yet: the Irwin partition functions (`iirwin > 0` below 16000 K), the Opacity Project
# fractions, user-supplied functions and the functions
# of elements heavier than zinc.

const PARTITION_COULOMB = degrade(31.321)    # the coefficient of the lowering of the ionization potential in θ = 5040 / T
const PF_TEMPERATURE_UNIT = degrade(0.001)   # the O VI table is in units of 1000 K
const SERIES_START = let s = cumsum(PARTITION_NSERIES); s .- PARTITION_NSERIES .+ 1 end
const TERM_START = let s = cumsum(PARTITION_NTERMS); s .- PARTITION_NTERMS .+ 1 end

"""
    partition(atom, stage, T, ne, xmax; irwin = 0) -> (u, dudT, dudne)

The partition function `u` of an ion, with its derivatives with respect to temperature and electron density.
`atom` is the atomic number, `stage` the ionization stage (1 for the neutral), and `xmax` the principal
quantum number of the last bound level that is counted.
"""
function partition(atom::Integer, stage::Integer, T::Real, ne::Real, xmax::Real; irwin::Integer = 0,
                   table::Union{Nothing,IrwinTable} = nothing)
    (atom <= 0 || stage <= 0) && throw(ArgumentError("user-supplied partition functions are not supported yet"))
    atom == 26 && 4 <= stage <= 9 && return partition(Iron(), stage, T, ne)
    atom == 28 && 4 <= stage <= 9 && return partition(Nickel(), stage, T)
    if stage > 5
        atom < stage && return (1.0, 0.0, 0.0)
        atom > 8 && return (Float64(PARTITION_GROUND[atom-stage+1]), 0.0, 0.0)
        return (partition(CNO(), atom, stage, T, ne), 0.0, 0.0)
    end
    if irwin > 0 && T < 16000 && stage <= 2
        table === nothing && throw(ArgumentError("Irwin partition functions (iirwin > 0, T < 16000 K) need the data file irwin_orig.dat; give its directory with `dir`"))
        return (partition(table, atom, stage, T)[1], 0.0, 0.0)
    end
    atom <= 30 || throw(ArgumentError("partition functions of elements above zinc are not supported yet"))
    i0 = PARTITION_INDEX[stage, atom]
    i0 <= 0 && return (Float64(-i0), 0.0, 0.0)

    qz = Float64(stage)
    K = constants()
    thet = K.THETA / T
    a = PARTITION_COULOMB * qz * qz * thet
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
        ex = x < 30 ? exp(-x * K.LN10_PF) : 0.0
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
                xm = exp(-xg * K.LN10_PF) * Float64(PARTITION_ALPHA[m])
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
    dut = (K.LN10_PF * thet * (su2 + sq2) + qq * sqq - a * sqt) / T
    dun = -qq * sqq / ne
    (u, dut, dun)
end

"""
    CNO

The tag of the partition functions of the high ions of carbon, nitrogen and oxygen, which [`partition`](@ref)
evaluates.
"""
struct CNO end

"""
    partition(::CNO, atom, stage, T, ne) -> u

Partition functions of the high ions of carbon, nitrogen and oxygen (`PFCNO`): H-like C VI, N VII and
O VIII with a pressure-ionization cutoff, He-like N VI and O VII (constant 1), and O VI after
Sparks and Fischel (1971).
"""
function partition(::CNO, atom::Integer, stage::Integer, T::Real, ne::Real)
    (6 <= atom <= 8 && stage > 5) || throw(ArgumentError("PFCNO gives no partition function for atom $atom, stage $stage"))
    stage > atom && return 1.0
    K = constants()
    tk = K.BOLTZMANN * T
    izit = atom - stage
    pf = 0.0
    if izit == 0                                  # H-like
        anel = log(ne)
        aa = HM_A * exp(anel / 6) / sqrt(T)
        anel23 = exp(HM_F23 * anel)
        z = Float64(stage)
        z2 = z * z
        cbz = 2 * HM_CB0 * z * z * z
        e0kt = K.EH * z2 / tk
        p1, p2, p3, p4, p5 = HM_P
        for n in 1:NLMX
            xn = Float64(n)
            xn2 = xn * xn
            if xn <= HM_TKN
                xkn = 1.0
            else
                xn1 = 1 / (xn + 1)
                xkn = HM_CKN * xn * xn1 * xn1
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
        pf = T < 18000 ? 2.0 : partition(OVI(), T, ne, tk)
    end
    pf
end

# the O VI table of PFCNO: interpolation in log electron pressure and temperature
struct OVI end
function partition(::OVI, T, ne, tk)
    tt, pn = OVI_TEMPERATURE, OVI_PRESSURE
    pne = log10(ne * tk)
    t0 = PF_TEMPERATURE_UNIT * T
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
    exp(constants().LN10 * pf)
end
