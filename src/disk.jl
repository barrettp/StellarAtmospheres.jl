# The quantities of one annulus of an accretion disk that follow from the central mass, the accretion rate and the radius
# (TLUSTY's INPDIS, GRCOR and COLUMN), and the functions that give what a star and a disk have in common.

# coefficients of COLUMN's estimate of the column mass, single-precision literals of the Fortran code
const COLUMN_PRESSURE = degrade(0.77)      # coefficient of the gas-pressure term
const COLUMN_GAS = degrade(1.3e8)          # gas constant over the mean molecular weight, erg g⁻¹ K⁻¹
const COLUMN_OPACITY = degrade(6.4e24)     # Kramers opacity coefficient
const COLUMN_SCATTERING = degrade(0.39)    # electron-scattering opacity, cm² g⁻¹
const COLUMN_PI = degrade(3.14159265)
const COLUMN_EXPONENT = degrade(0.8)
const COLUMN_TOLERANCE = degrade(1e-2)     # relative change of the column mass that ends the iteration
const COLUMN_ITERATIONS = 20
const FLUX_PI = degrade(3.1415926)         # π in the mass flux w̄M

# values above these are in cgs units, and are converted to solar units
const CGS_MASS = 1e16
const CGS_RATE = 1e3
const CGS_RADIUS = 1e3

"The effective temperature of a star or of an annulus of a disk, in K."
emit(s::Star) = s.teff

# the central mass (M☉), accretion rate (M☉ per year) and radius of the annulus (R☉)
function convert_units(d::Disk)
    K = constants()
    d.mstar < 0 && throw(ArgumentError("relativistic disks (mstar < 0) are not implemented"))
    M = d.mstar > CGS_MASS ? d.mstar / K.MSUN : d.mstar
    Ṁ = d.mdot > CGS_RATE ? d.mdot / K.MDOT_SUN : d.mdot
    R = d.rstar > CGS_RADIUS ? d.rstar / K.RSUN : d.rstar
    M, Ṁ, R * abs(d.reldst)
end

# the factor 1 - √(R⋆/R) of a disk without stress at its inner edge (GRCOR, the classical case)
inner(d::Disk) = 1 - sqrt(1 / d.reldst)

"""
    weigh(d::Disk)

The gravity coefficient `Q = G M / R³` of an annulus, in s⁻²: the gravity at height `z` above its central plane is
`Q z`. With `mstar = 0` the field `rstar` is `Q` itself.
"""
function weigh(d::Disk)
    d.mstar == 0 && return d.rstar
    M, _, r = convert_units(d)
    K = constants()
    K.SOLAR_DENSITY * K.GRAVITATION * abs(M) / r^3
end

# With mstar = 0 the field mdot is the effective temperature itself.
function emit(d::Disk)
    d.mstar == 0 && return d.mdot
    _, Ṁ, _ = convert_units(d)
    K = constants()
    (9 / 16π * weigh(d) * K.MDOT_SHEAR * Ṁ / K.SIG4P)^0.25 * inner(d)^0.25
end

"""
    foresee(behaviour(), object)

The effective temperature that the defaults depending on it see. TLUSTY sets the largest line frequency (`frlmax`) and
switches off the molecular opacities of hot stars before it has computed the temperature of a disk, which it takes as 0.
"""
foresee(::Behaviour, o::Object) = emit(o)
foresee(::Tlusty208, ::Disk) = 0.0

"The default of `cfrmax`: the grid starts at this multiple of the highest threshold frequency, if 8×10¹¹ Teff is below it."
margin(::Star) = 2.0
margin(::Disk) = 0.0

"""
    Annulus

The quantities of one annulus of a disk ([`accrete`](@ref)):

- `teff`, the effective temperature (K), and `gravity`, the coefficient `Q` in the gravity `Q z` (s⁻²);
- `mass`, the column mass from the surface to the central plane (g cm⁻²);
- `dissipation`, the viscous flux `σ Teff⁴ / 4π` per unit column mass;
- `wbar`, the mass flux `w̄M` of the angular-momentum equation, and `shear`, `1.5 Ω` (s⁻¹);
- `fractv`, the fraction of the viscous dissipation below the column mass `dmvisc` (in units of `mass`), and the
  exponents `ζ₀` and `ζ₁` of the viscosity below and above it;
- `Re`, the Reynolds number.
"""
struct Annulus{T<:Real}
    teff::T
    gravity::T
    mass::T
    dissipation::T
    wbar::T
    shear::T
    fractv::T
    dmvisc::T
    ζ₀::T
    ζ₁::T
    Re::T
end

@compare Annulus

Base.show(io::IO, a::Annulus) = print(io, "Annulus(teff = ", round(a.teff; digits = 1), " K, gravity = ",
    round(a.gravity; sigdigits = 4), " s⁻², mass = ", round(a.mass; sigdigits = 4), " g cm⁻²)")

# The viscous dissipation of an annulus at the column mass x, in units of that to the central plane: the fraction of the
# energy released above, and its derivative with respect to x. `upper` chooses the law above `dmvisc` or below it.
function dissipate(a::Annulus, x::Real, upper::Bool)
    f, d = a.fractv, a.dmvisc
    upper && return (1 - f) * (x / d)^(a.ζ₁ + 1), (1 - f) * (a.ζ₁ + 1) / d^(a.ζ₁ + 1) * x^a.ζ₁
    below = d^(a.ζ₀ + 1)
    (1 - f) + f * (x^(a.ζ₀ + 1) - below) / (1 - below), f * (a.ζ₀ + 1) / (1 - below) * x^a.ζ₀
end

# the column mass to the central plane for the viscosity parameter α, by Newton's method (COLUMN)
function estimate(α, M, Ṁ, r, teff, Q, fractv, inner)
    K = constants()
    fourπ = 4 * COLUMN_PI
    flux = Ṁ * K.MDOT_SUN_SP / fourπ * sqrt(K.SOLAR_DENSITY_SP * K.GRAVITATION_SP * abs(M) / r^3) * inner
    gas = COLUMN_PRESSURE * COLUMN_GAS * COLUMN_OPACITY^0.125 * (2 * Q / COLUMN_PI / COLUMN_GAS)^0.0625 * sqrt(teff)
    gas *= fractv^0.125
    radiation = (K.SIG4P * fourπ * teff^4 * COLUMN_SCATTERING / K.LIGHT_CGS)^2 / (3 * Q)
    m = (flux / α / gas)^COLUMN_EXPONENT
    for it in 1:COLUMN_ITERATIONS
        residual = α * m * (radiation + gas * m^0.25) - flux
        Δ = -residual / (α * (radiation + 1.25 * gas * m^0.25))
        m += Δ
        abs(Δ / m) > COLUMN_TOLERANCE || break
    end
    m
end

"""
    accrete(disk; αvisc = 0.1, fractv = -1.0, dmvisc = 0.01, ζ₀ = 0.0, ζ₁ = 0.0) -> Annulus

The quantities of an annulus of an accretion disk (`INPDIS`): the effective temperature, the gravity coefficient, the
column mass to the central plane for the viscosity parameter `αvisc` (`COLUMN`), and the depth dependence of the viscous
dissipation. A negative `fractv` follows from `dmvisc` and a negative `dmvisc` from `fractv`.

With `disk.mstar = 0` the other three fields of the disk are the effective temperature, the gravity coefficient and the
column mass themselves. Not implemented: relativistic disks (`mstar < 0`) and `αvisc ≤ 0` (a column mass from the Reynolds
number, or from the electron-scattering estimate).
"""
function accrete(d::Disk; αvisc::Real = 0.1, fractv::Real = -1.0, dmvisc::Real = 0.01, ζ₀::Real = 0.0,
                 ζ₁::Real = 0.0, kw...)
    if fractv < 0
        below = dmvisc^(ζ₀ + 1)
        fractv = 1 / (1 + (ζ₀ + 1) / (ζ₁ + 1) * below / (1 - below))
    end
    dmvisc < 0 && (dmvisc = (1 / (1 + (ζ₀ + 1) / (ζ₁ + 1) * fractv / (1 - fractv)))^(1 / (ζ₀ + 1)))
    K = constants()
    teff, Q = emit(d), weigh(d)
    shear = sqrt(Q) * 1.5
    if d.mstar == 0
        mass, wbar, Re = d.reldst, 0.0, 0.0
    else
        αvisc > 0 || throw(ArgumentError("disks with αvisc ≤ 0 are not implemented"))
        M, Ṁ, r = convert_units(d)
        mass = estimate(αvisc, M, Ṁ, r, teff, Q, fractv, inner(d))
        wbar = Ṁ * K.MDOT_SUN / 6 / FLUX_PI * inner(d)
        Re = mass / wbar * sqrt(M * r) * K.KEPLER
    end
    dissipation = K.SIG4P * teff^4 / mass
    Annulus(promote(teff, Q, mass, dissipation, wbar, shear, fractv, dmvisc, ζ₀, ζ₁, Re)...)
end
