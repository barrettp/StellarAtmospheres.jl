# The opacity sources of cool atmospheres in `OPADD`: the free-free absorption of H₂⁻, the bound-free absorption of CH
# and OH, and the collision-induced absorption of H₂ and H.

"""
    MolecularAnion

The free-free absorption of the molecular hydrogen anion H₂⁻, for [`absorb`](@ref).
"""
struct MolecularAnion end

"""
    Methylidyne

The bound-free absorption of CH, for [`absorb`](@ref).
"""
struct Methylidyne end

"""
    Hydroxyl

The bound-free absorption of OH, for [`absorb`](@ref).
"""
struct Hydroxyl end

"""
    MolecularHydrogen

The molecule H₂, for its Rayleigh scattering.
"""
struct MolecularHydrogen end

const RAYLEIGH_H2 = (degrade(8.14e-13), degrade(1.28e-6), degrade(1.61))
const RAYLEIGH_H2_MAX = degrade(2.922e15)      # no larger frequency is put in the fit, Hz

# the Rayleigh scattering cross-section of H₂ at the frequency ν, for the speed of light c
function scatter(::MolecularHydrogen, ν::Real, c::Real)
    x = (c / min(ν, RAYLEIGH_H2_MAX))^2
    x2 = 1.0 / x / x
    (RAYLEIGH_H2[1] + RAYLEIGH_H2[2] / x + RAYLEIGH_H2[3] * x2) * x2
end

# the same as OPADD keeps it
scatter(m::MolecularHydrogen, ν::Real) = store(behaviour(), scatter(m, ν, constants().LIGHT_SP))

const H2MINUS_LIGHT = degrade(2.997925e18)     # speed of light (Å/s) of h2minus
const H2MINUS_UNIT = degrade(1.0e-26)          # of the table
const H2MINUS_THETA_SCALE = 5040.0

const BAND_LIGHT = degrade(2.99792458e10)      # speed of light (cm/s) of SBFCH and SBFOH
const BAND_EV = degrade(8065.479)              # cm⁻¹ per eV
const BAND_LN10 = degrade(2.30258509299405)
const BAND_STEP = degrade(0.1)                 # eV between the columns of the cross-sections
const BAND_TMAX = 9000.0                       # the tables end here
const CH_COLUMNS = (20, 104)                   # the first and last column of CH_CROSS that are used
const OH_OFFSET = 2.0                          # energy of the column 0 of OH_CROSS, eV
const PARTITION_GRID = (start = 800.0, step = 200.0)     # of the partition functions of CH and OH
const SECTION_GRID = (start = 1500.0, step = 500.0)      # of their cross-sections

# the index of the interval of an ascending table that holds x, after `locate` of TLUSTY: 0 below the table, its length above
bracket(table::AbstractVector, x::Real) = x == last(table) ? length(table) - 1 : searchsortedlast(table, x)

# bilinear interpolation between four values, as TLUSTY writes it
bilinear(y1, y2, y3, y4, t, u) = (1 - t) * (1 - u) * y1 + t * (1 - u) * y2 + t * u * y3 + (1 - t) * u * y4

"""
    absorb(::MolecularAnion, ν, T, ne, nh2) -> κ

Free-free absorption per cm³ of H₂⁻ at the frequency ν, from the table of Bell (1980), for the electron density `ne`
and the density `nh2` of hydrogen molecules (`h2minus`). The table covers 3505 to 151883 Å, outside which the
absorption is zero; at a temperature above it an `ArgumentError`, and zero with [`Tlusty302`](@ref). With [`Tlusty208`](@ref) a wavelength below 3505 Å takes values from past the end of the table,
up to a thousand times the absorption at its edge.
"""
function absorb(::MolecularAnion, ν::Real, T::Real, ne::Real, nh2::Real)
    θs, λs = H2MINUS_THETA, H2MINUS_WAVELENGTH
    θ = H2MINUS_THETA_SCALE / T
    j = bracket(θs, θ)
    j == 0 && return overflow(behaviour(), T)
    λ = H2MINUS_LIGHT / ν
    # the wavelengths decrease: the number of rows above λ
    i = λ == first(λs) ? 1 : λ == last(λs) ? length(λs) - 1 : searchsortedfirst(λs, λ, Base.Order.Reverse) - 1
    j == length(θs) && throw(ArgumentError("the H₂⁻ table does not reach the temperature $T"))
    κ = i == 0 ? 0.0 :
        i == length(λs) ? spill(behaviour(), i, j, λ, θ) :
        bilinear(H2MINUS[i, j], H2MINUS[i+1, j], H2MINUS[i+1, j+1], H2MINUS[i, j+1],
                    (λ - λs[i]) / (λs[i+1] - λs[i]), (θ - θs[j]) / (θs[j+1] - θs[j]))
    pe = ne * constants().BOLTZMANN * T
    nh2 * H2MINUS_UNIT * pe * κ
end

# above the highest temperature of the table TLUSTY 3.02 takes no absorption where the others stop
overflow(::Behaviour, T::Real) = throw(ArgumentError("the H₂⁻ table does not reach the temperature $T"))
overflow(::Tlusty302, T::Real) = 0.0

# Below the shortest wavelength TLUSTY reads past the table: a wavelength of zero, and in place of the row after the
# last the first row of the next column
spill(::Behaviour, i, j, λ, θ) = 0.0
function spill(::Tlusty208, i, j, λ, θ)
    past(j) = (k = (j - 1) * size(H2MINUS, 1) + i + 1; k <= length(H2MINUS) ? H2MINUS[k] : 0.0)
    θs, λs = H2MINUS_THETA, H2MINUS_WAVELENGTH
    bilinear(H2MINUS[i, j], past(j), past(j + 1), H2MINUS[i, j+1],
                (λ - λs[i]) / (0 - λs[i]), (θ - θs[j]) / (θs[j+1] - θs[j]))
end

# the cross-section of a molecule and its partition function, from the column n of its table and the excess of the energy
# over that column, in units of the column spacing
function tabulated(cross::AbstractMatrix, partition::AbstractVector, n::Integer, excess::Real, T::Real)
    i = max(trunc(Int, (T - 1000) * (1 / PARTITION_GRID.step) + 1), 1)
    Ti = i * PARTITION_GRID.step + PARTITION_GRID.start
    U = partition[i] + (partition[i+1] - partition[i]) * (T - Ti) * (1 / PARTITION_GRID.step)
    k = max(trunc(Int, (T - 2000) * (1 / SECTION_GRID.step) + 1), 1)
    Tk = k * SECTION_GRID.step + SECTION_GRID.start
    at(k) = cross[k, n] + (cross[k, n+1] - cross[k, n]) * excess * 10
    exp((at(k) + (at(k + 1) - at(k)) * (T - Tk) * (1 / SECTION_GRID.step)) * BAND_LN10), U
end

photon(ν::Real) = ν / BAND_LIGHT / BAND_EV      # in eV

"""
    absorb(::Methylidyne, ν, T) -> σ

Cross-section of CH (cm²) at the frequency ν, from the tables of ATLAS9 (`SBFCH`), to be multiplied by the number of
CH molecules; zero from 9000 K on and outside 2 to 10.5 eV. TLUSTY computes it and returns zero, which
[`Tlusty208`](@ref) reproduces.
"""
absorb(m::Methylidyne, ν::Real, T::Real) = absorb(behaviour(), m, ν, T)

absorb(::Tlusty, ::Methylidyne, ν::Real, T::Real) = 0.0
absorb(::Corrected, m::Methylidyne, ν::Real, T::Real) = first(section(m, ν, T))

"""
    absorb(::Hydroxyl, ν, T) -> σ

Cross-section of OH (cm²) at the frequency ν, from the tables of ATLAS9 (`SBFOH`), to be multiplied by the number of
OH molecules; zero from 9000 K on and outside 2.1 to 15 eV. TLUSTY multiplies it by the partition function of OH, as
ATLAS9 does, but then by the number of molecules where ATLAS9 has that number over the partition function, which makes
the opacity some hundred to some thousand times too large; [`Tlusty208`](@ref) reproduces that product.
"""
absorb(m::Hydroxyl, ν::Real, T::Real) = absorb(behaviour(), m, ν, T)

absorb(::Tlusty, m::Hydroxyl, ν::Real, T::Real) = prod(section(m, ν, T))
absorb(::Corrected, m::Hydroxyl, ν::Real, T::Real) = first(section(m, ν, T))

# the cross-section and the partition function of CH and of OH, zero outside their tables
function section(::Methylidyne, ν::Real, T::Real)
    E = photon(ν)
    n = trunc(Int, E * 10)
    (T >= BAND_TMAX || n < CH_COLUMNS[1] || n > CH_COLUMNS[2]) && return (0.0, 0.0)
    tabulated(CH_CROSS, CH_PARTITION, n, E - Float64(Float32(n) * Float32(BAND_STEP)), T)
end

function section(::Hydroxyl, ν::Real, T::Real)
    E = photon(ν)
    n = trunc(Int, E * 10 - 20)
    (T >= BAND_TMAX || n <= 0 || n >= size(OH_CROSS, 2)) && return (0.0, 0.0)
    # in single precision, where the reference build of TLUSTY rounds the product and the sum once
    tabulated(OH_CROSS, OH_PARTITION, n, E - Float64(fma(Float32(n), Float32(BAND_STEP), Float32(OH_OFFSET))), T)
end

# ---------------------------------------------------------------------------------------------------
# collision-induced absorption

const AMAGAT = 2.6867774e19                     # number density of an ideal gas at 0 °C and 1 atm, cm⁻³
const CIA_LIGHT = 2.997925e10                   # speed of light (cm/s) of the CIA routines
const CIA_NEGLIGIBLE = -50.0                    # log of the absorption outside a table

"""
    absorb(table::Induced, ν, T, n₁, n₂; extrapolate = false) -> κ

Absorption per cm³ at the frequency ν induced by collisions of particles of the densities `n₁` and `n₂` (`cia_h2h2`
and the like): zero below the lowest temperature of the table, at its values beyond the highest, and negligible outside
its wavenumbers. With `extrapolate = true` it is extrapolated in the temperature below the table. With [`Tlusty208`](@ref)
a wavenumber above the table at a temperature above it takes values from past the end of the table.
"""
function absorb(table::Induced, ν::Real, T::Real, n₁::Real, n₂::Real; extrapolate::Bool = false)
    x, Ts, logα = table.wavenumber, table.T, table.logα
    j = bracket(Ts, T)
    j == 0 && !extrapolate && return 0.0
    j = max(j, 1)
    f = ν / CIA_LIGHT
    i = bracket(x, f)
    inside = 0 < i < length(x)
    a = if j == length(Ts)
        inside ? (t = (f - x[i]) / (x[i+1] - x[i]); (1 - t) * logα[i, j] + t * logα[i+1, j]) :
                 beyond(behaviour(), table, i, j, f)
    elseif !inside
        CIA_NEGLIGIBLE
    else
        bilinear(logα[i, j], logα[i+1, j], logα[i+1, j+1], logα[i, j+1],
                    (f - x[i]) / (x[i+1] - x[i]), (T - Ts[j]) / (Ts[j+1] - Ts[j]))
    end
    1 / AMAGAT^2 * n₁ * n₂ * exp(a)
end

# Above the temperatures of a table TLUSTY interpolates in the wavenumber even outside the table. Above the last row it
# reads a wavenumber of zero and, as the absorption there, the first wavenumber.
beyond(::Corrected, table::Induced, i, j, f) = CIA_NEGLIGIBLE
function beyond(::Tlusty, table::Induced, i, j, f)
    x = table.wavenumber
    i == 0 && return CIA_NEGLIGIBLE
    t = (f - x[i]) / (0 - x[i])
    (1 - t) * table.logα[i, j] + t * first(x)
end

# ---------------------------------------------------------------------------------------------------
# the sources at one depth

const OH_MOLECULE, CH_MOLECULE = 4, 5           # their places in the molecule data

"""
    Neutrals(; hydrogen = 0, helium = 0)
    Neutrals(mixture)

The densities at a depth that the additional sources of [`absorb`](@ref) take beyond the explicit levels: those of the
hydrogen and helium atoms where the element has no explicit levels, and of H₂, OH and CH. The molecular sources act
only for the neutrals of an equilibrium with molecules, a [`Mixture`](@ref).
"""
struct Neutrals
    hydrogen::Float64
    helium::Float64
    h2::Float64
    oh::Float64
    ch::Float64
    molecular::Bool
end

Neutrals(; hydrogen::Real = 0.0, helium::Real = 0.0) = Neutrals(hydrogen, helium, 0.0, 0.0, 0.0, false)
Neutrals(m::Mixture) = Neutrals(m.atoms[1], m.atoms[2], m.molecules[H2_MOLECULE], m.molecules[OH_MOLECULE],
                                m.molecules[CH_MOLECULE], true)

const NO_MOLECULES_TEFF = 15000                 # hotter stars have none of the molecular sources, whatever the switches

# the switches of the molecular sources of a star, with the tables of the collision-induced absorption
enable(object::Object; rayleighH2::Bool = true, h2minus::Bool = true, ch::Bool = true, oh::Bool = true,
       ciah2h2::Bool = true, ciah2he::Bool = true, ciah2h::Bool = true, ciahhe::Bool = true, induced = nothing, kw...) =
    object.teff > NO_MOLECULES_TEFF ? (;) : (; rayleighH2, h2minus, ch, oh, ciah2h2, ciah2he, ciah2h, ciahhe, induced)

# Above the temperatures of the H₂-H table TLUSTY returns without setting the absorption, which then is that of the
# source before, and adds it again
stale(::Corrected, last::Real) = 0.0
stale(::Tlusty, last::Real) = last

# What the molecules add to the absorption that is emitted as it is (AB0) and to that of which the stimulated emission
# is still to be taken out (AB1), for the hydrogen and helium atoms `ah` and `ahe`
function cool(b::B, ν::Real, T::Real, ne::Real, ah::Real, ahe::Real, n::Neutrals, induced::Union{Nothing,Collisions},
              h2minus::Bool, ch::Bool, oh::Bool, ciah2h2::Bool, ciah2he::Bool, ciah2h::Bool,
              ciahhe::Bool) where {B<:Behaviour}
    ab0 = ab1 = last = 0.0
    ch && (ab0 += absorb(b, Methylidyne(), ν, T) * n.ch)
    oh && (ab0 += absorb(b, Hydroxyl(), ν, T) * n.oh)
    h2minus && (ab1 += last = absorb(MolecularAnion(), ν, T, ne, n.h2))
    !(ciah2h2 || ciah2he || ciah2h || ciahhe) && return (ab0, ab1)
    induced === nothing && throw(ArgumentError("collision-induced absorption needs the tables: give `dir` with data/CIA_*.dat to `compose`, or switch it off"))
    ciah2h2 && (ab1 += last = absorb(induced.h2h2, ν, T, n.h2, n.h2))
    ciah2he && (ab1 += last = absorb(induced.h2he, ν, T, n.h2, ahe))
    ciah2h && (ab1 += last = T > maximum(induced.h2h.T) ? stale(b, last) : absorb(induced.h2h, ν, T, n.h2, ah))
    ciahhe && (ab1 += absorb(induced.hhe, ν, T, ah, ahe))
    (ab0, ab1)
end
