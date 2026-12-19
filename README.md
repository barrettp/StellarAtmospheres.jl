# StellarAtmospheres

[![Build Status](https://github.com/barrettp/StellarAtmospheres.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/barrettp/StellarAtmospheres.jl/actions/workflows/CI.yml?query=branch%3Amain)

A Julia implementation of the non-LTE model-atmosphere program TLUSTY (Hubeny and Lanz), to be extended with the
spectrum-synthesis program Synspec.

## Physical constants

The code uses one set of physical constants, `constants()`, a `Constants` with uppercase fields (`K.PLANCK`, `K.BOLTZMANN`,
`K.EH`, ...). The default is CODATA 2022 from PhysicalConstants.jl. `Constants(:tlusty)` has the rounded values that TLUSTY 208
hard-wires, in the single precision that its literals have, and the tests use it to reproduce the Fortran program:

```julia
constants()                                   # Constants(CODATA 2022)
constants(Constants(:tlusty)) do                        # a scoped change; `constants!(Constants(:tlusty))` changes it for good
    solve(spec, atoms, abund, freq)
end
Constants(PhysicalConstants.CODATA2018)       # another CODATA set
```

All other numbers of the code (fit coefficients, tolerances, iteration limits) are uppercase constants named in the file that uses them.

## Behaviour where TLUSTY slips

Apart from the constants, `behaviour()` says what the code does where TLUSTY 208 departs from what it evidently means to
compute: `Corrected()`, the default, or `Tlusty208()`, which reproduces the program. The tests compare with TLUSTY under
`Tlusty208()` and `Constants(:tlusty)`.

```julia
behaviour(Tlusty208()) do                     # a scoped change; `behaviour!(Tlusty208())` changes it for good
    constants(Constants(:tlusty)) do
        solve(spec, assemble(spec), compose(spec), freq)
    end
end
```

| `Tlusty208()` | `Corrected()` |
| --- | --- |
| Sc II has the partition-function table of Ca III | its own table (at 5000 K: 23 instead of 1) |
| cross-sections and scattering and molecular opacities are rounded to single precision | double precision |
| the middle Simpson weight of the frequency grid uses the single-precision `4./3.` | double precision |
| a merged superline has its first point twice and its ends at its limits, because `0.99999999` is a single-precision literal (`sample`) | just inside its limits |
| on a frequency grid without edges or lines (`ntail ≤ 0`), Simpson's correction of the weights goes over the grid twice and one point past its end | once |
| the lower pressure point of the convective derivatives is displaced by `dift` | by `difp` |
| a continuum without a threshold takes the cross-section of the one before it, scaled for the charge again | unscaled |
| the hydrogen pseudo-continuum decays from the third level, to an edge read with the wrong index | above the third level, to its own edge |
| the linearized equations (`integrate`, `differentiate`) have a Klein-Nishina correction of the electron scattering, which the formal solutions of the lambda iterations and the sums of the iterations that reuse a matrix (`converge`) do not | Thomson scattering in all |
| the hydrostatic equilibrium at the surface leaves out how the radiative force changes with the density (`linearize`), because `BHE` never sets two of its switches | included |
| the test for negligible mean intensities (`radzer`) takes the k-th frequency of the whole grid for the k-th linearized one | the frequency of that point |
| from the 19th iteration on, one that follows an extrapolation reuses the matrix (`converge`) | every such iteration is complete |
| the collisional ionization of the merged level of H I has Boltzmann factors of 1, computed with `EH/(1/kT)` (`collide`) | with `EH/kT`: a few percent less |
| collisional excitation into that level also counts as ionization of the lower level | counted once: ionization of the levels below is smaller, for n = 8 by a factor of 50 |
| the collisional rate into an averaged n = 2 level of He I is the ground state's, whatever the lower level | from the lower level |
| the derivatives of the rates upward out of a continuum leave out the occupation probability of the upper level (`linearize` in non-LTE) | they keep it, as the rate matrix does |
| the approximate Stark profile of a He II line with a narrow Doppler core takes the crossover to its wings from whatever was computed before it (`DIVSTR`, `tabulate`): up to 60 per cent in a few profiles, 2 per cent in the mean intensity | its own crossover |
| the van der Waals width of a Voigt line takes the number of the atom among the explicit ones for its atomic number | the atomic number |
| the opacity distribution functions of the merged superlines of hydrogen are stored with an index that is never set (`ODFHYD`, `tabulate`), so these lines neither absorb nor emit: with the index corrected, TLUSTY's converged `hhe35nl` model is 516 K (1.6%) hotter at the surface, a difference that falls to 0.1% at a column mass of 0.06 g cm⁻² | stored |

The atomic model, the frequency grid and a table of cross-sections (`tabulate`) keep the behaviour they were built with.
Coefficients and parameters that TLUSTY writes as single-precision literals are data, and keep that precision in both.
The line profiles are stored in single precision under `Tlusty208()`, as TLUSTY keeps them.

## Status

The input side of the port is complete (the specification of a run, the explicit atomic model and the model container),
as are the LTE-grey starting model of a star without molecules, the solution of the transfer equation for it and the
iterations of complete linearization to a converged model without convection, in LTE and in non-LTE with continua.
The formal solution includes the opacity of explicit lines, chosen as TLUSTY chooses them, and the radiative rates and
statistical equilibrium include lines that are not in detailed balance. So do the sums over frequency of their
linearized equations; solving those equations, and so iterating to a converged model, is not implemented. In LTE the
linearized equations include the opacity of the lines on the grid and its derivatives.

```julia
using StellarAtmospheres

spec, kw = read("hhe35nl.5", Spec)    # a TLUSTY standard-input file (compatibility reader) and its keywords
spec.object                           # Star(35000.0, 4.0)
tabulate(spec)                          # level numbering of the explicit ions
kw                                    # (τ₁ = 1.0e-8, nd = 50, …): the keywords that the keyword file sets
parse(Keywords, "IFRYB=1 TAUFIR=1e-8")     # the same from text: (rybicki = 1, τ₁ = 1.0e-8)
data = read("data/h1.dat", AtomicData; nlevels = 9)   # levels and transitions of one ion, as in the file
model_atoms = assemble(spec; dir = ".", kw...)  # all explicit levels and transitions, numbered and with TLUSTY's defaults applied
abund = compose(spec; kw...)         # elements, abundances and highest ionization stages (STATE, MODE = 0)
neutralize(abund, 1, 30000.0, 1e15)     # electron density from the LTE Saha equations (ELDENS)
populate(model_atoms, abund, 1, 1e12, 30000.0, 1e15)  # LTE level populations (WNSTOR, SABOLF, STEQEQ)
model = read("hhe35nl.7", Model)      # a TLUSTY model file
write("copy.7", model)                # byte-identical to the Fortran output
```

## Keywords

The functions take the TLUSTY keywords as keyword arguments, by their Julia names, and each function declares only
the keywords that it uses, with the defaults and the adjustments of subroutine `NSTPAR` applied inside. Keywords that a
function does not use are ignored, so the keywords of a keyword file can be passed on to every call:

```julia
spec, kw = read("model.5", Spec)
assemble(spec; kw...); compose(spec; kw...)
solve(spec, a, abund, freq; kw..., τₙ = 100.0)    # a keyword of the file can be overridden
```

`KEYWORDS` is the table of the 236 keywords of `NSTPAR`: Fortran keyword, Julia name, type, default and meaning. It is
used by the reader of keyword files (`parse(Keywords, text)`), which recognizes a Fortran keyword by its leading characters,
as the Fortran code does. `src/keywords.jl` is generated with
`julia --project=. scripts/genkeywords.jl [path/to/tlusty208.f]` from the keyword table of the Fortran source (names,
order, defaults) and from `scripts/keywords.tsv` (Julia name and meaning of each keyword; Greek letters and subscripts
are used where the physics notation has them, e.g. `τ₁` for `TAUFIR`). Rows marked `?` in the table are keywords that the
TLUSTY guides do not describe. The keywords of the routines that are not yet ported are in the table but no function
uses them yet.

The data of each element are in one file in `data/`, named after it
(`data/hydrogen.jl` to `data/einsteinium.jl`): its weight, abundances, ionization energies and
Verner fits, and for some elements tables and fit coefficients of their own. `scripts/genelements.jl` generates the
files from the Fortran source, and the partition-function tables of hydrogen through zinc, which are in `src/partition/`
(one file per element, with the routines that are for that element only above the generated part).
Literals in Fortran `DATA` statements keep the precision of the literal (a literal without a
`D` exponent is single precision), and the generator reproduces that, because the results agree with TLUSTY to
machine precision only if the tables do.

The equation of state (`compose`, `partition`, `balance`, `neutralize`) covers atmospheres without molecules: above
9000 K only the ionization of the atoms, below it also H⁻, H₂ and H₂⁺ in the balance of hydrogen (needs the Irwin tables
of `data/irwin_bc.dat`). It uses the standard partition functions of hydrogen through zinc and the Irwin ones below
16000 K; Fe IV to IX and Ni IV to IX have their own tables (`partition(Iron(), …)`, `partition(Nickel(), …)`). Not implemented yet: the molecular
equilibrium of `ifmol > 0`, elements above zinc, and the Opacity Project fractions.

The level populations (`occupy`, `weigh`, `balance`, `populate`) give the Hummer-Mihalas occupation
probabilities, the Saha-Boltzmann factors with the upper sums, and the LTE populations of the explicit levels;
they agree with TLUSTY to 1e-12 on the hhe test case. Levels of iron-peak superlevels (`Superlevel`) are not handled yet.

The continuum opacity (`absorb`, `correct`, `fit`, `average`) gives the absorption,
emission and scattering coefficients at a set of frequencies and the Rosseland and Planck means, as `OPACF0` and
`MEANOP` do for the LTE-grey model. On the hhe case they agree with TLUSTY to 2e-12: hydrogenic and He I
bound-free with the pseudo-continuum dissolution, merged levels, free-free, Thomson and Rayleigh scattering and He⁻.
The bound-free cross-sections, except those of merged levels, do not depend on depth: `tabulate(atoms, ν)` computes them
once, and `absorb(atoms, table, T, …)` uses the table, as `solve` does at all its depth points.
The H⁻ bound-free and free-free opacity below 20000 K (`absorb(Anion(), …)`, `iophmi`) agrees with TLUSTY to 2e-13 in the model of
an 11500 K atmosphere, and the H₂⁺ opacity (`absorb(MolecularIon(), …)`) below 9000 K, with the cool equation of state, agrees to 1e-12 in
models of a 7000 K atmosphere, radiative and convective. The photoionization cross-sections cover every standard
switch of the data files, which the reader turns into subtypes of `XSection`: `Hydrogenic` (`ibf` 0 and 1) and `Werner` (7), `Peach` (2),
`Henry` (3), `Butler` (4), `Verner` (5), `Detailed` (6), `Tabular` Opacity Project points (`ibf` > 100), H⁻, `Helium` (10, 11, 13) and
`Koester` (21, 23); they agree with `SIGK` to 3e-14 on 300000 calls. Not yet covered: CH, OH and
collision-induced opacities, the Opacity Project fits of `ibf` 9 (they need the file `RBF.DAT`), the inner-shell
cross-sections (`InnerShell`, `ibf` 15) and the iron superlevels (`Precomputed`, `ibf` 50 to 99); evaluating one of these, or a user-defined or unknown switch, throws.
The level dissolution (`IFWOP`) is `nothing`, `Occupation()`, `Superlevel()` or `MergedLevel()`, the line profile `Doppler()`, `Voigt`, `Stark()`,
`Lemke()` or `Tremblay()`, and the collision target `Electron()`, `Proton()` or `Hydrogen()`.

The frequency grid (`sample`, a `Frequencies`) has the continuum points that `INIFRC` sets up and then the points of
each explicit line: of the classical lines as `LINSET` places them, and of the merged superlines of hydrogen (`ODFHYS`).
It holds the frequencies, the quadrature weights of `SRTFRQ`, the edge points, the range of each continuum and line,
the order of the points in frequency and the part of that order that each line covers, which gives the overlaps.
`linearize(atoms, freq)` includes the line points that the data files select. The continuum grid of the hhe case
reproduces TLUSTY's exactly, and the grid with lines, of 3146 points, its frequencies to 1e-15 and its weights to
1e-12. Lines with opacity distribution functions (`|mode| = 3` or `4`), the grids of opacity-table and opacity-sampling
models (`ioptab > 0`, `ispodf ≥ 1`) and of accretion disks, and lines with Compton scattering are not implemented.

The line profiles of a model (`tabulate(spec, atoms, abund, model, freq)`, a `LineProfiles`) are those of Doppler,
Voigt and approximate Stark broadening (`LINPRO`, `LINSET`) and the opacity distribution functions of the merged
superlines of hydrogen, sums of the Stark components up to level 80 (`ODFFR`, `ODFHYD`). Each line has them at its own
points and, interpolated in frequency, at the points of the lines that overlap it.
`select(Feautrier(), spec, atoms, model, freq, profiles)` then chooses as `LINSEL` does: a line whose depth in the
surface flux is below `strength1` is dropped, one below `strength2` loses three points at each end, and the quadrature
weights and the profiles are returned without those points. As TLUSTY does, `tabulate(atoms, freq)` interpolates the
cross-sections of the continua and of Rayleigh scattering at the points of lines from the continuum points
(`bfinterp = 1`; `0` evaluates them there). On the hhe case, with the model that the non-LTE line iterations start from,
the profiles, extinction, emissivity and mean intensities agree with TLUSTY to 1e-7, and the lines and weights selected
are TLUSTY's, also with thresholds raised so that lines are dropped. The superline profiles agree to 1e-4 with those of a
TLUSTY whose index is corrected. Tabulated Stark profiles (`Lemke`, `Tremblay`), user profiles, quasi-molecular
satellites, partial redistribution and opacity sampling are not implemented.

`solve(spec, atoms, abund, freq)` computes the LTE-grey starting model of a run (`LTEGR`) in memory and returns
a `Model` with the LTE level populations: the grey temperature law with the Hopf function (`approximate`, `integrate`), the
hydrostatic equation integrated by predictor-corrector steps on the Rosseland-depth scale, and the interpolation
(`interpolate`) to the depth scale of the run. On the hhe case it agrees with TLUSTY to 1e-10, the limit set by
differences in `exp` and `log` between the two languages.

With `hmix0 > 0` the temperature of the convectively unstable layers is corrected with the mixing-length theory, as
`CONTMP` does: `evaluate` (energy, entropy and density of the LTE gas, with `energize`), `differentiate` (the
thermodynamic derivatives of `TRMDER`), `mix` (`CONVEC`) and `solve` (`CUBIC`). Below 16000 K this needs the
Irwin partition functions, read from `data/irwin_bc.dat` (or `irwin_orig.dat` for `irwtab = 0`) in the `dir` given to
`compose` and `assemble`. The convective model agrees with TLUSTY to about 3e-5 in the column mass and 1e-5 in the
temperature: the cubic for the gradient is ill conditioned, and two gfortran builds of TLUSTY differ from each other by
the same amount. Turbulent pressure, molecules (`ifmol`), the given mass scale
(`idgrey = 3`), external irradiation and cool atmospheres are not implemented.

`solve(Feautrier(), spec, atoms, model, freq)` solves the radiative transfer equation of a model at all the frequencies
of the grid, from the opacity of its continua and lines, as `RTEFR1` does with its default settings: a `Radiation` with the mean intensity, the Eddington factor and
the diagonal approximate lambda operator at every frequency and depth, and the flux at the surface. The angle points are
`Angles(nμ)`. For the model that the LTE stage of the hhe case starts from, it agrees with TLUSTY to 1e-8. That is the
accuracy of the method itself: the Feautrier system is ill conditioned at small optical depths, and both programs differ
from a high-precision solution by a few times 1e-9. Other formal solvers, external irradiation and disks are not
implemented.

`integrate(Feautrier(), spec, atoms, abund, model, freq)` sums over the frequencies that the approximate lambda operator
treats, as `ALIST2` and `ALIFR1` do in TLUSTY's first iteration of an LTE model: an `Equilibrium` with the net cooling
of the integral form of the radiative equilibrium, the flux of its differential form, the radiative force, their
derivatives with respect to the temperature, the electron density and the populations of the linearized levels, and the
Rosseland depth that divides the two forms. `linearize(atoms)` gives those levels and `linearize(atoms, freq)` the
frequencies whose mean intensities stay linearization variables. The derivatives of the opacity at one depth are
`differentiate(atoms, table, T, …)`, a `Gradient`; `relate` gives how the other level populations follow the linearized
ones. On the hhe case the derivatives agree with TLUSTY to 6e-13 and the sums to 3e-8. Lines with points on the grid
count in all of these, with the profiles of the model unless `profiles` gives them; as in TLUSTY, the derivatives
neglect how the profiles depend on the temperature and the electron density. The tridiagonal operator is not
implemented.

`linearize(Feautrier(), spec, atoms, abund, model, freq)` assembles the linearized equations, as `MATGEN` does: a
`Linearization` with a `BlockTridiagonal` matrix, the right-hand side and the values of the variables, which are at each
depth the mean intensities at the linearized frequencies, the total particle density, the temperature, the electron
density and the linearized populations. `solve` of it returns a `Correction`: the solution, the relative changes and the
new variables, limited as in `SOLVE`. On the hhe case the blocks agree with TLUSTY to 2e-9 in the first iteration. The
system is ill conditioned at small optical depths, so that the two solutions differ by up to 1e-5 of the variables,
though each solves its own blocks to 5e-10.

For a non-LTE `spec`, `linearize` takes the total populations of the level groups as variables and their rate equations
in the place of the Saha-Boltzmann relations, as `BPOP` does. It needs the radiative rates and the populations of the
lambda iterations before it:

```julia
l = linearize(Feautrier(), spec, atoms, abund, model, freq; previous = radiative, reference = previous.popul)
solve(l)                       # 31 variables at each depth in the hhe case: 9 J, N, T, nₑ and 19 level groups
```

On the hhe case the blocks of the first iteration agree with TLUSTY, apart from elements and right-hand sides that are
only rounding, and the corrected variables agree to 3e-5.

```julia
result = converge(Feautrier(), spec, atoms, abund, freq; keywords...)   # from the LTE-grey model
result.model                        # the converged Model
result.history                      # the largest relative change of each iteration
```

`converge` iterates from the LTE-grey model, or from a given one, until no variable changes by more than `Δmax`, on
TLUSTY's schedule: after the fourth iteration the matrix is reused (Kantorovich), except in the seventh and every fourth
one after it, whose variables are first extrapolated from the four latest (Ng). The hhe case converges in 11 iterations
as in TLUSTY, with the same largest changes to the three digits of its log, and its model agrees with TLUSTY's in
temperature and densities to 8e-7, the precision of the model file, and in the populations to 2e-5. Convection and
microturbulence are not implemented. Non-LTE is described below.

```julia
rates = collide(atoms, ne, T)       # collisional rates of every transition at one depth, s⁻¹
rates.up, rates.down                # per particle in the lower and in the upper level
```

`collide` is `COLIS` for H⁻, H I, He I and He II, with the collision codes of the data files that TLUSTY's He and H
model atoms use (including the Berrington-Kingston fits and the averaged levels of He I). On the hhe case all rates
agree with TLUSTY to 4e-13. Other ions, the special formulas of negative collision codes, tabulated rates and the
hydrogen options `hcollisions` = 1 and 2 are not ported.

```julia
radiative = irradiate(Feautrier(), spec, atoms, model, freq)    # radiative rates, (transition, depth)
pop = populate(atoms, abund, model, radiative)                  # statistical equilibrium, (level, depth)
```

`irradiate` solves the transfer equation for the populations of the model and gives the radiative rates that are
preconditioned with the diagonal approximate lambda operator, as `RATSP1` does, or the plain ones with `precond = 0`.
`populate` solves the rate equations of each element with the conservation of its atoms, as `STEQEQ` does, and leaves
out the ions that are negligible at a depth. Passing the rates of the iteration before to `irradiate` (`previous`)
repeats TLUSTY's lambda iteration. Lines with points on the frequency grid have rates too, from `profiles`, or else from
the profiles of the model; for those that TLUSTY takes, pass the grid and profiles that `select` returns. On the hhe case
the rates and populations of two iterations agree with TLUSTY to 1e-7, the accuracy of its radiation field, both with
its lines in detailed balance, from the LTE model, and with all 137 of them, from the model that the line iterations
start from. Levels forced to LTE and the other choices of reference level (`refmode`) are not implemented.

For a non-LTE `spec`, `integrate` takes as variables the total populations of the level groups of `lump(atoms)`, which
are the levels of an ion with the same group code in its data file (19 groups of the 39 levels in the hhe case). The
result also has `kinetics`, the sums of the rate equations: the radiative rates in the radiation field of the
linearization, the temperature derivative of the downward ones and the derivatives that come through the approximate
lambda operator.

```julia
result = integrate(Feautrier(), spec, atoms, abund, model, freq; previous = radiative, reference = previous.popul)
result.kinetics.rates          # radiative rates without preconditioning, (transition, depth)
result.kinetics.B              # derivatives of the rate equations, (variable, level group, depth)
```

Here `radiative` are the rates of the last lambda iteration and `previous` the model that it started from, whose
populations choose the reference level of each element, as in TLUSTY. On the hhe case all these sums agree with TLUSTY
to 5e-7 or better.

With lines that are not in detailed balance, pass the frequencies and profiles that `select` returns to `integrate`, as
to `irradiate`. On the hhe case with its 137 lines, from the model that the line iterations start from, the rates of
the linearization agree with TLUSTY to 2e-7 and the other sums to 1e-5. `linearize` and `converge` do not take such
lines yet.

```julia
spec, kw = read("hhe35nc.5", Spec)     # LTE = F, LTGRAY = F
result = converge(Feautrier(), spec, atoms, abund, freq; kw...)
result.model                           # the non-LTE model
result.start.model                     # the LTE model that it started from, made on the way
```

For a non-LTE `spec`, `converge` runs the usual chain in memory: the LTE-grey model, the LTE iterations (unless
`spec.ltgrey`, which starts from the grey model as TLUSTY does) and then the non-LTE ones, with no model files between
them. It also iterates from a given model: `converge(Feautrier(), spec, atoms, abund, model, freq)`. Every iteration
brings the populations into statistical equilibrium with the radiation of the model (twice, and once when no
temperature changes by more than 1 per cent), linearizes, and takes the temperature, densities and group totals of the
solution, with the levels of a group sharing its total as before. After the first iteration the levels that are
negligible at every depth are emptied (`PZERT`), and the choice of negligible levels is kept from then on.

On the hhe case the run from TLUSTY's LTE model takes 20 iterations as in TLUSTY, with the same largest changes to the
three digits of its log. Its model agrees with TLUSTY's to 5e-6 in temperature and densities and 7e-5 in the
populations. The chain from the grey model, with its own LTE stage of 11 iterations, agrees as well. With a cutoff
`popzero` that empties levels, the first 30 iterations follow TLUSTY's. The acceleration of the lambda iterations
(`iacpp`, which TLUSTY's default of two lambda iterations does not reach) is not implemented.

The optional records of an input file (level mapping for an old model, albedo tables, depth grid of the LTE-grey model)
are read into `spec.changes`, `spec.blanketing` and `spec.grid`. The hydrogen-line limits of the Fortran routine
`OPAHST` have no counterpart: their switches are not keywords in version 208.

The tests use only the small files in `test/reference/`: input files of the TLUSTY test cases and model files
produced by a gfortran build of TLUSTY 208.
