# Where TLUSTY departs from what it evidently means to compute, the code can do either. Which one is a setting of its
# own, apart from the physical constants: `behaviour()`, `Corrected()` unless the tests or a comparison with the Fortran
# programs choose `Tlusty302()` or `Tlusty208()`. The methods that differ are in the files that use them: `select` and
# `differentiate` (partition.jl), `rescale`, `carry` and `exponentiate` (atoms.jl), `completes` (populations.jl),
# `edge`, `reaches`, `repeated`, `extinguish!`, `missingopacity` and `correlate` (opacity.jl), `mute` (table.jl and
# opacity.jl), `scatter` (table.jl), `retains` (ltegrey.jl), `extent`, `radiate` and `press` (profiles.jl), `displace`
# and `heat` (convection.jl), `climb` and `substitute` (collisions.jl), `overflow` (cool.jl), `reject` (lines.jl),
# `tune` and `unread` (hydrogenic.jl), `protonate` (opacity.jl), `collate` (broadening.jl), `linger` (rybicki.jl),
# `foresee` (disk.jl), `overlays` and `couples` (transfer.jl), `shed`, `borrow` and `densifies` (equilibrium.jl),
# `amplify` (linearization.jl), `shades`, `discard` and `logarithmic` (ltegrey.jl), `compress`, `beneath`, `deepest`,
# `attenuate`, `subtract`, `nudge`, `pin`, `skips`, `inherit` and `adjust` (rybicki.jl), `clips`, `fringe`, `contract`
# and `rectify` (profiles.jl), `project` and `hold` (slab.jl), `keep`, `decide`, `incline` and `divert`
# (linearization.jl), `exclude`, `oppose`, `lag` and `refreshes` (equilibrium.jl), `ispinned` (kinetics.jl), `halts`
# (frequencies.jl), `suffices`, `taper` and `remakes` (iteration.jl), `fills` and `recast` (profiles.jl), `unbound`
# (composition.jl), `persist` (saha.jl), `excite`, `straddles` and `reveal` (convection.jl), `fade` (hydrogenanion.jl),
# `perturb` (atomic.jl), `unperturbed` (profiles.jl), `spare` and `covered` (hydrogenic.jl), and `store`, `spell`, `reckon`,
# `recount`, `redirect`, `attract` and `admit` below.

"""
    Behaviour

What the code does where TLUSTY departs from its evident intention: [`Tlusty302`](@ref), [`Tlusty208`](@ref) or
[`Corrected`](@ref).
"""
abstract type Behaviour end

"""
    Tlusty <: Behaviour

The behaviour of TLUSTY itself. A slip that 3.02 and 208 both have has its method for `Tlusty`; one that 3.02 fixed or
removed has it for [`Tlusty208`](@ref) alone.
"""
abstract type Tlusty <: Behaviour end

"""
    Tlusty302()

Reproduce TLUSTY 3.02 as released, slips included, and for spectra SYNSPEC 2.01. The move from 208 is not complete: see
the slip table of the documentation for what is not yet reproduced.
"""
struct Tlusty302 <: Tlusty end

"""
    Tlusty208()

Reproduce TLUSTY 208, which the tests need in order to agree with it to rounding error (together with
`Constants(:tlusty)`, which has its values of the physical constants):

- the partition function of Sc II is taken from the table of Ca III;
- the temperature derivative of an Irwin partition function is zero, which affects the linearization and not the
  converged model;
- cross-sections, scattering and molecular opacities and the 4π/c of the heights of a disk are rounded to single
  precision, as TLUSTY stores them;
- the middle Simpson weight of the frequency grid uses the single-precision `4./3.`;
- the lower pressure point of the convective derivatives is displaced by `dift`, not by `difp`;
- each point of those derivatives takes the partition functions of its own temperature, which jump at 16000 K where
  Irwin's tables end;
- the electron density of the equation of state is iterated only until it changes by 1e-3, which can put the specific
  heat of convection 15% off;
- the derivative of the radiation pressure in the convective derivatives is zero from τ = 50 on and, as the LTE-grey
  model has no optical depth for it yet, at every depth of that model;
- a continuum without a threshold takes the cross-section of the one before it, scaled for the charge a second time;
- the pseudo-continuum of hydrogen ends at an edge that is read with a level number where a transition number is meant,
  from the third level on;
- the Boltzmann factors in the collisional ionization of the merged level of hydrogen are computed with `EH/(1/kT)`
  instead of `EH/kT`, and so are 1;
- collisional excitation of hydrogen into the merged level also counts as ionization;
- the collisional rate into an averaged n = 2 level of He I is taken from the ground state, whatever the lower level;
- in the excitation of an ion of a heavier element to the levels above the explicit ones, those levels are bound as
  in a neutral atom, whatever the charge of the ion;
- at the lower face of a convective layer the Rybicki scheme leaves the factor of the radiative losses out of the
  derivative of the flux, and takes the derivative at the next depth for that at the depth itself;
- a line of a heavier element with collision code 0 has no upward rate and takes a downward rate left over from the
  transition before it; this is not reproduced, and such a line throws an `ArgumentError`;
- where a line has been dropped, Simpson's correction of the quadrature weights carries on through its points;
- for a disk, the largest line frequency and the switch-off of the molecular opacities of hot stars are decided before
  its effective temperature is known, as if it were 0;
- the surface Eddington factor of the grey disk model is computed with 0.57753 in place of 1/√3;
- the temperatures of the grey disk model are corrected even when `Tdisk` gives them;
- the linearized hydrostatic equilibrium of a disk leaves out how the height equation changes with the densities, and
  in the first iteration how the surface row changes with the height;
- the law of the viscosity at a depth is chosen by the column mass of the point, not of the place where the energy above
  it is evaluated;
- where the surface is at or below the height of the radiative force, the column above it is differentiated wrongly;
- where the heights of a disk from the pressure gradient do not increase upwards, they are replaced further up than the
  first such depth;
- in the iterations that keep the matrix of an earlier one, the surface of a disk ignores the height of its radiative
  force;
- the net cooling of the other iterations counts Rayleigh scattering as absorption;
- for a disk, the radiative force of lines is measured against the gravity between the two deepest points of the last
  linearization, and against none before the first;
- the points of lines that are left out of the radiative force are chosen by the opacities and the radiation of the
  populations that the last Λ iteration started from, not by those of the model, and the mean intensities that Ng's
  extrapolation takes are those of the same formal solutions; the extrapolated population of a level group is
  shared among its levels in the ratios of those entering populations too;
- in the linearized equations of an atom with lumped levels, a group whose levels are all left out of the rate
  equations is not pinned to its population, which leaves its equation nearly singular;
- beyond the frequencies of an opacity table, the logarithm of its opacity is put to zero in place of the opacity,
  which leaves 1 cm²/g;
- in a model with an opacity table, He I and H₂ have no Rayleigh scattering, as their frequency is never set;
- the Rosseland mean of the grey model and of a disk slab leaves the Rayleigh scattering out of the extinction;
- no line absorbs in the grey model, as the loop over the transitions ends before their populations are set;
- with a table beside explicit levels, Simpson's correction of the quadrature weights goes over the unevenly spaced
  frequencies of the table, where some weights come out negative;
- a model without populations starts the Rybicki scheme out of LTE with no atoms in the levels above the reference
  level of each element, as the LTE rate matrix has no equation for the ionization of that level;
- out of LTE with molecules, the Rybicki scheme keeps the mean mass of the molecules of the model that it starts from,
  which it solves before it switches particle conservation off;
- without molecules, the hydrogen and helium of an element without explicit levels are all its nuclei, ionized ones
  too, in the sources of their atoms;
- Synspec 54 scales the spacing of the points of a spectrum with the wavelength;
- it centers the He II lines of the series from 3 with the limit in air, 227.7776 Å;
- the H₂⁺ opacity stops at once above 9000 K.
"""
struct Tlusty208 <: Tlusty end

"""
    Corrected()

The default. Sc II has its own table; values keep double precision; the pressure points are displaced by `difp`; the
charge scaling is applied once to a cross-section at threshold, so that a continuum without a threshold takes that of
the one before it unchanged; the pseudo-continuum of a hydrogen level above the third ends at the edge of its own
transition; the Boltzmann factors of the merged level use `EH/kT`; excitation into the merged level is counted once; the
rate into an averaged n = 2 level of He I is from its own lower level; the upper levels of an ion are bound by its
charge; a line with collision code 0 takes Van Regemorter's formula with ḡ = 0.25; Simpson's correction of the weights
ends at the points of a line, dropped or not; the defaults that depend on the effective temperature of a disk use it;
the grey disk model uses 1/√3 throughout; a given `Tdisk` makes it isothermal; the linearized hydrostatic equilibrium of
a disk has all its terms; the law of the viscosity is that of the place where it is evaluated; the heights are replaced
up to the first depth at which they do not increase, and count the radiative force in every iteration; no scattering
counts in the net cooling; the force of lines is measured against the gravity at its own depth; the points left out of
it are chosen, the extrapolated mean intensities taken and an extrapolated level group shared out, from the model
itself; every group whose levels are all left out of the rate equations is pinned to its population; there is no opacity
beyond the frequencies of an opacity table; He I and H₂ scatter in a model with a table; every Rosseland mean counts the
Rayleigh scattering; the derivatives of the convective flux at the lower face of a layer are those of that face and
depth; and the H₂⁺ opacity fades out above 9000 K, where TLUSTY cuts it off at once.
"""
struct Corrected <: Behaviour end

const CURRENT_BEHAVIOUR = Ref{Behaviour}(Corrected())

"""
    behaviour() -> Behaviour

The behaviour the code has where TLUSTY departs from its intention: [`Corrected`](@ref) unless changed with
[`behaviour!`](@ref) or `behaviour(f, b)`.
"""
behaviour() = CURRENT_BEHAVIOUR[]

"""
    behaviour!(b::Behaviour) -> b

Make `b` the behaviour of the code, e.g. `behaviour!(Tlusty208())`. This is global state; use `behaviour(f, b)` for a
temporary change. What is built from an input (the atomic model, the frequency grid) keeps the behaviour it was built with.
"""
behaviour!(b::Behaviour) = (CURRENT_BEHAVIOUR[] = b)

"""
    behaviour(f, b::Behaviour)

Call `f()` with `b` as the behaviour of the code and restore the previous one afterwards.
"""
function behaviour(f, b::Behaviour)
    old = CURRENT_BEHAVIOUR[]
    CURRENT_BEHAVIOUR[] = b
    try
        f()
    finally
        CURRENT_BEHAVIOUR[] = old
    end
end

"The value of `x` after TLUSTY 208 has kept it in a single-precision array that 3.02 has in double precision."
store(::Tlusty208, x::Real) = degrade(x)
store(::Behaviour, x::Real) = x

"The value of `x` where TLUSTY writes it as a single-precision literal."
spell(::Tlusty, x::Real) = degrade(x)
spell(::Behaviour, x::Real) = x

# Whether the first point of the grid is linearized for a continuum of an opacity-sampling grid with the linearized
# points `points`: INIFRC counts from a point of each level that it has not set there
takes(::Tlusty, points::AbstractUnitRange) = last(points) >= 100 || (first(points) == 0 && !isempty(points))
takes(::Corrected, points::AbstractUnitRange) = false

"The binding energy `E` in units of kT, given `b` = 1/kT, as used for the states of the merged level of hydrogen."
reckon(::Tlusty, E::Real, b::Real) = E / b
reckon(::Corrected, E::Real, b::Real) = E * b

"How much of the excitation `q` into the merged level of hydrogen is added to the ionization as well."
recount(::Tlusty, q::Real) = q
recount(::Corrected, q::Real) = zero(q)

"The states that the rate into an averaged He I level of principal quantum number `n` is taken from, for `from`."
redirect(::Tlusty, from, n::Integer) = n == 2 ? (1,) : from
redirect(::Corrected, from, n::Integer) = from

"The square of the charge that binds the upper levels of an ion whose outer electron sees the charge `z`."
attract(::Tlusty, z::Integer) = 1
attract(::Corrected, z::Integer) = z^2

"The least Gaunt factor `ḡ` of a line with collision code 0."
admit(::Corrected, ḡ::Real) = ḡ
admit(::Tlusty, ::Real) =
    throw(ArgumentError("TLUSTY 208 gives no upward rate to a line with collision code 0, which is not reproduced"))
