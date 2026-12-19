# The analytic photoionization cross-sections that SIGK of TLUSTY selects with the switch `ibf` of a bound-free
# transition: the Peach, Henry, Butler and DETAIL fits, the tables, the fits of Verner et al., Werner's Gaunt factors
# and Koester's fits to He I.

include("vernerphotoion.jl")
include("helium1coeff.jl")

# Werner's Gaunt factors of the levels n = 1 to 3: the sign of the correction, then the coefficients
const WERNER = ((1.0, degrade(0.9916), 2.71852e13, 2.26846e30), (-1.0, degrade(1.1050), 2.37490e14, 4.07677e28),
                (-1.0, degrade(1.1010), 0.98632e14, 1.03540e28))

"""
    absorb(xsection::Peach, x) -> σ

Peach's cross-section `α x^s₀ (β + (1 - β) x) 10⁻¹⁸ cm²` at `x = ν₀ / ν` (`IBF = 2`).
"""
absorb(p::Peach, x::Real) = p.α * x^p.s₀ * (p.β + x * (1.0 - p.β)) * MEGABARN

"""
    absorb(xsection::Henry, x) -> σ

Henry's cross-section `α x^s₀ (γ + (β - 2γ) x + (1 + γ - β) x²) 10⁻¹⁸ cm²` at `x = ν₀ / ν` (`IBF = 3`).
"""
absorb(h::Henry, x::Real) = h.α * x^h.s₀ * (h.γ + x * (h.β - 2.0 * h.γ + x * (1.0 + h.γ - h.β))) * MEGABARN

"""
    absorb(xsection::Butler, xl) -> σ

Butler's fit `exp(s₀ + α xl + β xl²)` in cm² with `xl = log(ν₀ / ν)` (`IBF = 4`).
"""
absorb(b::Butler, xl::Real) = exp(b.s₀ + xl * (b.α + xl * b.β))

"""
    absorb(xsection::Detailed, xl) -> σ

The fit of DETAIL, `exp(c₁ + c₂ xl + … + c₆ xl⁵)` in cm² with `xl = log(ν₀ / ν)` (`IBF = 6`).
"""
function absorb(d::Detailed, xl::Real)
    c = d.coefs
    xl2 = xl * xl
    xl3 = xl2 * xl
    sl = c[1] + xl * c[2] + xl2 * c[3] + xl3 * c[4]
    sl = sl + xl2 * xl2 * c[5] + xl3 * xl2 * c[6]
    exp(sl)
end

"""
    absorb(xsection::Tabular, x) -> σ

The cross-section in cm² interpolated in the table at `x = log10(ν / ν₀)`; 0 below the first point (`IBF > 100`).
"""
function absorb(t::Tabular, x::Real)
    x >= t.x[1] || return 0.0
    MEGABARN * exp(constants().LN10 * interpolate(x, t.x, t.logσ))
end

# a Verner fit for the ion `i` of the table `f`, at the photon energy `e` in eV; `xl` is 1 if the fit of the inner shells
# has one more power of the energy
function fit(f, i::Integer, e::Real, xl::Real)
    if e < f.emx[i]
        xx = e / f.e0[i] - f.y0[i]
        yy = sqrt(xx * xx + f.y1[i] * f.y1[i])
        aa = (xx - 1.0) * (xx - 1.0) + f.yw[i] * f.yw[i]
        bb = yy^(0.5 * f.pv[i] - 5.5)
        cc = (1.0 + sqrt(yy / f.ya[i]))^f.pv[i]
        f.s0[i] * MEGABARN * (aa * bb / cc)
    else
        yy = e / f.e95[i]
        q = 0.5 * f.p95[i] - 5.5 - xl
        aa = (yy - 1.0) * (yy - 1.0) + f.yw95[i] * f.yw95[i]
        bb = yy^q
        cc = (1.0 + sqrt(yy / f.y95[i]))^f.p95[i]
        f.s95[i] * MEGABARN * (aa * bb / cc)
    end
end

"""
    absorb(::Verner, atom, charge, ν) -> σ

Photoionization cross-section in cm² of the ground state of the ion with ionic charge `charge` (1 for the neutral
atom, `iz` of TLUSTY) of the element with atomic number `atom` (function `VERNER`): the fits of Verner et al. (1996)
and Verner and Yakovlev (1995) for hydrogen to silicon, sulfur, argon, calcium and iron.
"""
function absorb(::Verner, atom::Integer, charge::Integer, ν::Real)
    K = constants()
    e = K.PLANCK / K.EV * ν
    if atom <= 14
        fit(VERNER_LIGHT, VERNER_OFFSET[atom] + charge, e, atom - charge >= 10 ? 1.0 : 0.0)
    elseif atom == 26
        fit(VERNER_FE, charge, e, charge <= 16 ? 1.0 : 0.0)
    elseif atom == 16
        fit(VERNER_S, charge, e, charge <= 6 ? 1.0 : 0.0)
    elseif atom == 18
        fit(VERNER_AR, charge, e, charge <= 8 ? 1.0 : 0.0)
    elseif atom == 20
        fit(VERNER_CA, charge, e, charge <= 10 ? 1.0 : 0.0)
    else
        throw(ArgumentError("no Verner fit for the element with atomic number $atom"))
    end
end

"""
    correct(::Werner, n, ν) -> g

Hydrogenic bound-free Gaunt factor of Klaus Werner for the level `n` at the frequency `ν`, with `ν` divided by
the square of the charge (function `GNTK`); 1 for `n > 3`.
"""
function correct(::Werner, n::Integer, ν::Real)
    y = 1 / ν
    n <= length(WERNER) || return 1.0
    sign, c0, c1, c2 = WERNER[n]
    c0 + sign * y * (c1 - y * c2)
end

"""
    absorb(xsection::Koester, g, n, ν) -> σ

Photoionization cross-section in cm² of the He I state with multiplicity `xsection.s` (1 or 3), statistical weight `g`
and principal quantum number `n ≤ 3` at frequency `ν`, after the fits of Koester (1985) (function `CKOEST`); hydrogenic
for the angular momentum `l > 2`, which follows from `g`.
"""
function absorb(xsection::Koester, g::Real, n::Integer, ν::Real)
    s = xsection.s
    gi = floor(Int, g + HELIUM_WEIGHT_TOLERANCE)
    l = ((gi ÷ s) - 1) ÷ 2
    if l > 2
        return constants().SIH0 / ν / ν / ν / n^5 * (2l + 1) * s / (2.0 * n * n)
    end
    n <= 3 || throw(ArgumentError("the Koester fits only cover n ≤ 3, not n = $n"))
    i = KOESTER_FIRST[n] + 2l + (s - 1) ÷ 2
    x = log(constants().LIGHT / ν)
    exp(KOESTER_COEF[i, 1] + x * (KOESTER_COEF[i, 2] + x * KOESTER_COEF[i, 3])) / g
end
