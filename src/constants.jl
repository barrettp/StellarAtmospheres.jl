# The physical constants and unit conversions of the code, in CGS units. `Constants()` evaluates them from CODATA
# (PhysicalConstants.jl); `Constants(:tlusty)` has the values that TLUSTY 208 hard-wires, which the tests need in order to
# reproduce the Fortran program to rounding error. All other numbers of the code (fit coefficients, tolerances,
# tabulated data) are named in the file that uses them, or, for the data of one element, in its file in `data/`.

using PhysicalConstants: PhysicalConstants
using PhysicalConstants.CODATA2022: CODATA2022
using Unitful: @u_str, ustrip

"""
    degrade(x) -> Float64

The value that TLUSTY computes with for a real literal written without a `D` exponent: such a literal is
single precision in Fortran, and is widened to double precision only where it meets a double-precision value.
"""
degrade(x::Real) = Float64(Float32(x))

const SINGLE_NOTE = "a single-precision literal of the Fortran code, widened to double precision"

"""
    Constants

The physical constants of the code. `Constants()` (or `Constants(PhysicalConstants.CODATA2018)`, ...) evaluates them
from a CODATA set, `Constants(:tlusty)` has the rounded and sometimes inconsistent values written in the source of
TLUSTY 208, and `Constants(K; PLANCK = ...)` copies `K` with some fields changed. [`constants`](@ref) is the set
that the code uses.

TLUSTY writes the same quantity with different roundings in different routines, so some constants have more
than one field, one for each use; they are equal for CODATA. Fields, with the TLUSTY value in brackets:

- `PLANCK` h in erg s (`6.6256e-27`), `BOLTZMANN` k in erg K⁻¹ (`1.38054e-16`) and `HK` h/k in K s (`4.79928144e-11`).
- `LIGHT` c in Å s⁻¹ (`2.997925e18`), `LIGHT_SP` the same as a single-precision literal, `LIGHT_NM` in nm s⁻¹
  (single, `2.99792458e17`) and `LIGHT_UM` in μm s⁻¹ (`2.99793e14`).
- `EV` erg per eV in the Verner fits (`1.6022e-12`), `EV_LEVEL` in the level energies and in the entropy (`1.6018e-12`) and
  `EV_H2PLUS` in the H₂⁺ opacity (`1.602e-12`); `H_EV` h in eV s (`4.1357e-15`) and `HC` hc in erg cm (`1.9857e-16`).
- `EH` ionization energy of hydrogen in erg (`2.17853041e-11`), `RYD` its frequency in Hz (`3.28805e15`) with the
  single-precision `RYD_SP`, `EH_K` and `EH_K_SP` in K (`157802.77355`) and `SQRT_RYD` the square root of `RYD` where the
  dissolution of levels uses it (`5.734152e7`).
- `BN` 2h/c² for the frequency in 10¹⁵ Hz (`1.4743e-2`), `THOMSON` the Thomson cross-section in cm² (`6.6516e-25`),
  `SIGMA_SB` the Stefan-Boltzmann constant (`5.67e-5`), `SIG4P` that over 4π (`4.5114062e-6`), `RADCON` that over c, the
  radiation-pressure constant (`1.891204931e-15`), `PI4H` 4π/h (`1.8966e27`), `PCK` 4π/c (`4.19168946e-10`) and
  `FOURPI` 4π (single, `12.5664`).
- `HMASS` the mass of the hydrogen atom in g (`1.67333e-24`).
- `SAHA` the Saha constant `(h²/(2π mₑ k))^{3/2} / 2` of the electron in cm³ K^{3/2} (`2.0706e-16`), `THETA` the
  coefficient of θ = `THETA`/T, e/(k ln 10) in K (`5.0404e3`), `SIH0` the coefficient of the hydrogenic
  photoionization cross-section (`2.815e29`) and `FF0` that of the hydrogenic free-free absorption (`3.694e8`).
- `LN10` ln 10 (single, `2.3025851`) and `LN10_PF`, the value in the partition functions (`2.30258029299405`, a misprint).

For accretion disks:

- `GRAVITATION` G in cm³ g⁻¹ s⁻² (`6.668e-8`), with the single-precision `GRAVITATION_SP`;
- `MSUN` in g (`1.989e33`), `RSUN` in cm (`6.9598e10`) and `SOLAR_DENSITY`, M☉/R☉³ in g cm⁻³ (`5.9`, and single in
  `SOLAR_DENSITY_SP`);
- `MDOT_SUN`, one solar mass per year in g s⁻¹ (`6.3029e25`, and single in `MDOT_SUN_SP`), and `MDOT_SHEAR`, that over 6π
  (`3.34379e24`);
- `KEPLER`, √(G M☉ R☉) in cm² s⁻¹ (single, `3.03818e18`), and `LIGHT_CGS`, c in cm s⁻¹ (single, `2.997925e10`);
- `BOLTZMANN_DISK` k in the first estimate of the scale height (`1.38e-16`) and `RADCON_DISK`, the radiation-pressure
  constant of the grey disk model (`1.8912e-15`).
"""
struct Constants
    PLANCK::Float64
    BOLTZMANN::Float64
    HK::Float64
    LIGHT::Float64
    LIGHT_SP::Float64
    LIGHT_NM::Float64
    LIGHT_UM::Float64
    EV::Float64
    EV_LEVEL::Float64
    EV_H2PLUS::Float64
    H_EV::Float64
    HC::Float64
    EH::Float64
    RYD::Float64
    RYD_SP::Float64
    EH_K::Float64
    EH_K_SP::Float64
    SQRT_RYD::Float64
    BN::Float64
    THOMSON::Float64
    SIGMA_SB::Float64
    SIG4P::Float64
    RADCON::Float64
    PI4H::Float64
    PCK::Float64
    FOURPI::Float64
    HMASS::Float64
    SAHA::Float64
    THETA::Float64
    SIH0::Float64
    FF0::Float64
    CONFF::Float64
    LN10::Float64
    LN10_PF::Float64
    GRAVITATION::Float64
    GRAVITATION_SP::Float64
    MSUN::Float64
    RSUN::Float64
    SOLAR_DENSITY::Float64
    SOLAR_DENSITY_SP::Float64
    MDOT_SUN::Float64
    MDOT_SUN_SP::Float64
    MDOT_SHEAR::Float64
    KEPLER::Float64
    LIGHT_CGS::Float64
    BOLTZMANN_DISK::Float64
    RADCON_DISK::Float64
end

# nominal solar mass parameter and radius (IAU 2015 resolution B3) and the Julian year, in cgs units
const SOLAR_MASS_PARAMETER = 1.3271244e26
const SOLAR_RADIUS = 6.957e10
const JULIAN_YEAR = 3.15576e7

Constants(values::NamedTuple) = Constants((values[name] for name in fieldnames(Constants))...)
Constants(K::Constants; changes...) =
    Constants(merge(NamedTuple{fieldnames(Constants)}(getfield.(Ref(K), fieldnames(Constants))), values(changes)))

function Constants(codata::Module = CODATA2022)
    h, k, c = codata.PlanckConstant, codata.BoltzmannConstant, codata.SpeedOfLightInVacuum
    mₑ, mₚ, α, ħ = codata.ElectronMass, codata.ProtonMass, codata.FineStructureConstant, codata.ReducedPlanckConstant
    R∞, σ = codata.RydbergConstant, codata.StefanBoltzmannConstant
    value(unit, x) = Float64(ustrip(unit, x))
    h_cgs, k_cgs, c_cgs, m_cgs = value(u"erg*s", h), value(u"erg/K", k), value(u"cm/s", c), value(u"g", mₑ)
    e2 = value(u"erg*cm", α * ħ * c)                       # the square of the charge in Gaussian units
    ev = value(u"erg", 1u"eV")
    rh = R∞ / (1 + mₑ / mₚ)                                # the Rydberg constant of hydrogen
    eh = value(u"erg", h * c * rh)
    ryd = value(u"Hz", c * rh)
    sb = value(u"erg/(cm^2*s*K^4)", σ)
    ln10 = log(10.0)
    g = value(u"cm^3/(g*s^2)", codata.NewtonianConstantOfGravitation)
    msun = SOLAR_MASS_PARAMETER / g
    mdot = msun / JULIAN_YEAR
    Constants((;
        PLANCK = h_cgs, BOLTZMANN = k_cgs, HK = h_cgs / k_cgs,
        LIGHT = 1e8 * c_cgs, LIGHT_SP = 1e8 * c_cgs, LIGHT_NM = 1e7 * c_cgs, LIGHT_UM = 1e4 * c_cgs,
        EV = ev, EV_LEVEL = ev, EV_H2PLUS = ev, H_EV = value(u"eV*s", h), HC = h_cgs * c_cgs,
        EH = eh, RYD = ryd, RYD_SP = ryd, EH_K = eh / k_cgs, EH_K_SP = eh / k_cgs, SQRT_RYD = sqrt(ryd),
        BN = 2 * h_cgs / c_cgs^2 * 1e45, THOMSON = value(u"cm^2", codata.ThomsonCrossSection),
        SIGMA_SB = sb, SIG4P = sb / 4π, RADCON = sb / c_cgs, PI4H = 4π / h_cgs, PCK = 4π / c_cgs, FOURPI = 4π,
        HMASS = value(u"g", mₚ + mₑ - h * c * rh / c^2),
        SAHA = (h_cgs^2 / (2π * m_cgs * k_cgs))^1.5 / 2, THETA = ev / (k_cgs * ln10),
        SIH0 = 64π^4 * m_cgs * e2^5 / (3 * sqrt(3.0) * c_cgs * h_cgs^6),
        FF0 = 4 * e2^3 / (3 * h_cgs * c_cgs * m_cgs) * sqrt(2π / (3 * k_cgs * m_cgs)),
        CONFF = 5040.0 * k_cgs, LN10 = ln10, LN10_PF = ln10,
        GRAVITATION = g, GRAVITATION_SP = g, MSUN = msun, RSUN = SOLAR_RADIUS,
        SOLAR_DENSITY = msun / SOLAR_RADIUS^3, SOLAR_DENSITY_SP = msun / SOLAR_RADIUS^3,
        MDOT_SUN = mdot, MDOT_SUN_SP = mdot, MDOT_SHEAR = mdot / 6π,
        KEPLER = sqrt(SOLAR_MASS_PARAMETER * SOLAR_RADIUS), LIGHT_CGS = c_cgs, BOLTZMANN_DISK = k_cgs,
        RADCON_DISK = sb / c_cgs))
end

"""
    Constants(:tlusty) -> Constants

The constants as TLUSTY 208 hard-wires them (`BASICS.FOR` and the numbers in its routines). A real literal without a
`D` exponent is a single-precision number in Fortran, so these values carry the rounding of `Float32` where TLUSTY does.
The tests use them, with `constants(Constants(:tlusty)) do ... end` or `constants!(Constants(:tlusty))`, to compare with the Fortran program.
"""
function Constants(set::Symbol)
    set === :codata && return Constants()
    set === :tlusty || throw(ArgumentError("unknown set of constants: $set"))
    Constants((;
        PLANCK = 6.6256e-27, BOLTZMANN = 1.38054e-16, HK = 4.79928144e-11,
        LIGHT = 2.997925e18, LIGHT_SP = Float64(2.997925f18), LIGHT_NM = Float64(2.99792458f17), LIGHT_UM = 2.99793e14,
        EV = 1.6022e-12, EV_LEVEL = 1.6018e-12, EV_H2PLUS = 1.602e-12, H_EV = 4.1357e-15, HC = 1.9857e-16,
        EH = 2.17853041e-11, RYD = 3.28805e15, RYD_SP = Float64(3.28805f15), EH_K = 157802.77355, EH_K_SP = Float64(157802.77355f0),
        SQRT_RYD = 5.734152e7, BN = 1.4743e-2, THOMSON = 6.6516e-25, SIGMA_SB = 5.67e-5, SIG4P = 4.5114062e-6,
        RADCON = 1.891204931e-15, PI4H = 1.8966e27, PCK = 4.19168946e-10, FOURPI = Float64(12.5664f0),
        HMASS = 1.67333e-24, SAHA = 2.0706e-16, THETA = 5.0404e3, SIH0 = 2.815e29, FF0 = 3.694e8,
        CONFF = Float64(5040f0 * 1.380658f-16), LN10 = Float64(2.3025851f0), LN10_PF = Float64(2.30258029299405f0),
        GRAVITATION = 6.668e-8, GRAVITATION_SP = Float64(6.668f-8), MSUN = 1.989e33, RSUN = 6.9598e10,
        SOLAR_DENSITY = 5.9, SOLAR_DENSITY_SP = Float64(5.9f0), MDOT_SUN = 6.3029e25, MDOT_SUN_SP = Float64(6.3029f25),
        MDOT_SHEAR = 3.34379e24, KEPLER = Float64(3.03818f18), LIGHT_CGS = Float64(2.997925f10), BOLTZMANN_DISK = 1.38e-16,
        RADCON_DISK = 1.8912e-15))
end

const CURRENT_CONSTANTS = Ref(Constants())

"""
    constants() -> Constants

The set of constants the code is using: CODATA 2022 unless changed with [`constants!`](@ref) or `constants(f, K)`.
"""
constants() = CURRENT_CONSTANTS[]

"""
    constants!(K::Constants) -> K

Make `K` the constants of the code, e.g. `constants!(Constants(:tlusty))`. This is global state; use `constants(f, K)` for a temporary change.
"""
constants!(K::Constants) = (CURRENT_CONSTANTS[] = K)

"""
    constants(f, K::Constants)

Call `f()` with `K` as the constants of the code and restore the previous set afterwards.
"""
function constants(f, K::Constants)
    old = CURRENT_CONSTANTS[]
    CURRENT_CONSTANTS[] = K
    try
        f()
    finally
        CURRENT_CONSTANTS[] = old
    end
end

Base.show(io::IO, K::Constants) = print(io, "Constants(", K == Constants(:tlusty) ? "tlusty" : K == Constants() ? "CODATA 2022" : "custom", ")")
Base.:(==)(a::Constants, b::Constants) = all(getfield(a, f) == getfield(b, f) for f in fieldnames(Constants))
Base.hash(K::Constants, h::UInt) = foldl((h, f) -> hash(getfield(K, f), h), fieldnames(Constants); init = h)
