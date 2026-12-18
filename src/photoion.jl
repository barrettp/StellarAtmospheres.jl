# The analytic photoionization cross-sections that SIGK of TLUSTY selects with the switch `ibf` of a bound-free
# transition: the Peach, Henry, Butler and DETAIL fits, the fits of Verner et al., Werner's Gaunt factors and
# Koester's fits to He I.

include("vernerphotoion.jl")
include("helium1coeff.jl")

# Werner's Gaunt factors of the levels n = 1 to 3: the sign of the correction, then the coefficients
const WERNER = ((1.0, degrade(0.9916), 2.71852e13, 2.26846e30), (-1.0, degrade(1.1050), 2.37490e14, 4.07677e28),
                (-1.0, degrade(1.1010), 0.98632e14, 1.03540e28))

"""
    Peach

The cross-section formula of Peach, which [`absorb`](@ref) evaluates.
"""
struct Peach end

"""
    absorb(::Peach, x, s, a, b) -> σ

Peach's cross-section `a x^s (b + (1 - b) x) 10⁻¹⁸ cm²` at `x = ν₀ / ν` (`ibf = 2`).
"""
absorb(::Peach, x::Real, s::Real, a::Real, b::Real) = a * x^s * (b + x * (1.0 - b)) * MEGABARN

"""
    Henry

The cross-section formula of Henry, which [`absorb`](@ref) evaluates.
"""
struct Henry end

"""
    absorb(::Henry, x, s, a, b, c) -> σ

Henry's cross-section `a x^s (c + (b - 2c) x + (1 + c - b) x²) 10⁻¹⁸ cm²` at `x = ν₀ / ν` (`ibf = 3`).
"""
absorb(::Henry, x::Real, s::Real, a::Real, b::Real, c::Real) = a * x^s * (c + x * (b - 2.0 * c + x * (1.0 + c - b))) * MEGABARN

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
    Verner(atom, charge)

The ground state of the ion with ionic charge `charge` (1 for the neutral atom, `iz` of TLUSTY) of the element with
atomic number `atom`.
"""
struct Verner
    atom::Int
    charge::Int
end

"""
    absorb(ion::Verner, ν) -> σ

Photoionization cross-section in cm² of the ground state of `ion` (function `VERNER`): the fits of Verner et al.
(1996) and Verner and Yakovlev (1995) for hydrogen to silicon, sulfur, argon, calcium and iron.
"""
function absorb(ion::Verner, ν::Real)
    atom, charge = ion.atom, ion.charge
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
    Werner(n)

The hydrogenic level `n`, whose Gaunt factor of Klaus Werner [`correct`](@ref) gives.
"""
struct Werner
    n::Int
end

"""
    correct(level::Werner, ν) -> g

Hydrogenic bound-free Gaunt factor of Klaus Werner for the level `level.n` at the frequency `ν`, with `ν` divided by
the square of the charge (function `GNTK`); 1 for `n > 3`.
"""
function correct(level::Werner, ν::Real)
    n = level.n
    y = 1 / ν
    n <= length(WERNER) || return 1.0
    sign, c0, c1, c2 = WERNER[n]
    c0 + sign * y * (c1 - y * c2)
end

"""
    Koester(s, l, n, g)

The He I state with multiplicity `s` (1 or 3), angular momentum `l`, principal quantum number `n ≤ 3` and statistical
weight `g`.
"""
struct Koester{T<:Real}
    s::Int
    l::Int
    n::Int
    g::T
end

"""
    absorb(state::Koester, ν) -> σ

Photoionization cross-section in cm² of the He I state at frequency `ν`, after the fits of Koester (1985) (function
`CKOEST`); hydrogenic for `l > 2`.
"""
function absorb(state::Koester, ν::Real)
    s, l, n, g = state.s, state.l, state.n, state.g
    if l > 2
        return constants().SIH0 / ν / ν / ν / n^5 * (2l + 1) * s / (2.0 * n * n)
    end
    n <= 3 || throw(ArgumentError("the Koester fits only cover n ≤ 3, not n = $n"))
    i = KOESTER_FIRST[n] + 2l + (s - 1) ÷ 2
    x = log(constants().LIGHT / ν)
    exp(KOESTER_COEF[i, 1] + x * (KOESTER_COEF[i, 2] + x * KOESTER_COEF[i, 3])) / g
end
