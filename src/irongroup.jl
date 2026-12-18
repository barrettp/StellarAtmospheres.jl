# Partition functions of Fe IV to Fe IX and Ni IV to Ni IX (PFFE and PFNI).

const FE_LOW = (FE_LOW4, FE_LOW5, FE_LOW6, FE_LOW7, FE_LOW8, FE_LOW9)
const FE_HIGH = (FE_HIGH4, FE_HIGH5, FE_HIGH6, FE_HIGH7, FE_HIGH8, FE_HIGH9)
const NI_LOW = (NI_LOW4, NI_LOW5, NI_LOW6, NI_LOW7, NI_LOW8, NI_LOW9)
const NI_HIGH = (NI_HIGH4, NI_HIGH5, NI_HIGH6, NI_HIGH7, NI_HIGH8, NI_HIGH9)

"""
    Iron

The tag of the partition functions of Fe IV to Fe IX, which [`partition`](@ref) evaluates.
"""
struct Iron end

"""
    Nickel

The tag of the partition functions of Ni IV to Ni IX, which [`partition`](@ref) evaluates.
"""
struct Nickel end

"""
    partition(::Iron, ion, T, ne) -> (u, dudt, dudne)

Partition function of Fe `ion` (4 to 9 for Fe IV to Fe IX) at temperature `T` and electron density `ne`, with its
derivatives with respect to `T` and `ne`: bilinear interpolation in the tables of Fischel and Sparks (1971) in
`log T` and the logarithm of the electron pressure, which includes the lowering of the ionization potential
(`PFFE`). The tables start at 3000 K.
"""
function partition(::Iron, ion::Integer, T::Real, ne::Real)
    4 <= ion <= 9 || throw(ArgumentError("PFFE is for Fe IV to Fe IX, not ion $ion"))
    K = constants()
    xen, xmil, xbtz = K.LN10, PF_TEMPERATURE_UNIT, K.BOLTZMANN
    xmilen = xmil * xen
    tt, pn = FE_TEMPERATURE, FE_PRESSURE
    low, high = FE_LOW[ion-3], FE_HIGH[ion-3]
    na = length(low)
    pne = log10(ne * xbtz * T)
    t0 = xmil * T
    t0 < tt[1] && throw(ArgumentError("the Fe IV to IX partition functions need T ≥ 3000 K"))
    j1 = j2 = 1
    if pne > pn[end]
        j1 = j2 = length(pn)
    elseif pne >= pn[1]
        j1 = something(findlast(<=(pne), pn))
        j2 = min(j1 + 1, length(pn))
    end
    i1 = i2 = length(tt)
    if t0 <= tt[end]
        i1 = something(findlast(<=(t0), tt))
        i2 = min(i1 + 1, length(tt))
    end
    table(j, i) = i <= na ? low[i] : high[i-na, j]
    px1, px2, py1, py2 = table(j1, i1), table(j2, i1), table(j1, i2), table(j2, i2)
    dlgunx = px2 - px1
    px = px1 + (pne - pn[j1]) * dlgunx
    dlguny = py2 - py1
    py = py1 + (pne - pn[j1]) * dlguny
    delt = tt[i2] - tt[i1]
    if delt != 0
        dlgut = (py - px) / delt
        pf = px + (t0 - tt[i1]) * dlgut
        dlgun = dlgunx + (t0 - tt[i1]) / delt * (dlguny - dlgunx)
    else
        dlgut = 0.0
        pf = px
        dlgun = dlgunx
    end
    u = exp(xen * pf)
    dut = xmilen * u * dlgut
    (u, dut, (dlgun * u - T * dut) / ne)
end

"""
    partition(::Nickel, ion, T) -> (u, dudt, dudne)

Partition function of Ni `ion` (4 to 9), interpolated linearly in `log U` between the 1000 K steps of a table that sums all
the levels predicted by Kurucz (1992), without lowering of the ionization potential (`PFNI`). Below 12000 K it is
the statistical weight of the ground state. The derivative with respect to `ne` is zero.
"""
function partition(::Nickel, ion::Integer, T::Real)
    4 <= ion <= 9 || throw(ArgumentError("PFNI is for Ni IV to Ni IX, not ion $ion"))
    T < 12000 && return (NI_GROUND[ion-3], 0.0, 0.0)
    xen, xmil = constants().LN10, PF_TEMPERATURE_UNIT
    it = min(floor(Int, T / 1000), 349)
    t1 = 1000.0 * it
    if T <= 200000
        low = NI_LOW[ion-3]
        xu1, xu2 = low[it-10], low[min(it - 9, length(low))]
    else
        high = NI_HIGH[ion-3]
        xu1, xu2 = high[it-180], high[it-179]
    end
    dxt = xmil * (xu2 - xu1)
    pf = exp(xen * (xu1 + (T - t1) * dxt))
    (pf, xen * pf * dxt, 0.0)
end
