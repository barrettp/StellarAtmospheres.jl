# StellarAtmospheres

[![Build Status](https://github.com/barrettp/StellarAtmospheres.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/barrettp/StellarAtmospheres.jl/actions/workflows/CI.yml?query=branch%3Amain)

A Julia implementation of the non-LTE model-atmosphere program TLUSTY (Hubeny and Lanz), to be extended with the
spectrum-synthesis program Synspec.

## Physical constants

The code uses one set of physical constants, `constants()`, a `Constants` with uppercase fields (`K.PLANCK`, `K.BOLTZMANN`,
`K.EH`, ...). The default is CODATA 2022 from PhysicalConstants.jl. `tlusty()` has the rounded values that TLUSTY 208
hard-wires, in the single precision that its literals have, and the tests use it to reproduce the Fortran program:

```julia
constants()                                   # Constants(CODATA 2022)
constants(tlusty()) do                        # a scoped change; `constants!(tlusty())` changes it for good
    ltegrey(spec, atoms, chem, freq)
end
Constants(PhysicalConstants.CODATA2018)       # another CODATA set
```

All other numbers of the code (fit coefficients, tolerances, iteration limits) are uppercase constants named in the file that uses them.

## Status

Phase 1 of the port (input side) is complete: the specification of a run, the explicit atomic model, and the model container.

```julia
using StellarAtmospheres

spec = read("hhe35nl.5", Spec)        # a TLUSTY standard-input deck (compatibility reader)
spec.object                           # Star(35000.0, 4.0)
levels(spec)                          # level numbering of the explicit ions
r = resolve(spec)                     # keyword defaults and consistency rules of TLUSTY's NSTPAR

opts = Options(rybicki = 1, ngstart = 40, τ₁ = 1e-8)  # the 236 TLUSTY keywords in 16 typed groups
opts.solver.rybicki, opts.rybicki, opts.ifryb   # the same value: group path, Julia name, Fortran keyword
data = read("data/h1.dat", AtomicData; nlevels = 9)   # levels and transitions of one ion, as in the file
model_atoms = atoms(spec; dir = ".")  # all explicit levels and transitions, numbered and with TLUSTY's defaults applied
chem = chemistry(spec)                # elements, abundances and highest ionization stages (STATE, MODE = 0)
electrons(chem, 1, 30000.0, 1e15)     # electron density from the LTE Saha equations (ELDENS)
populations(model_atoms, chem, 1, 1e12, 30000.0, 1e15)  # LTE level populations (WNSTOR, SABOLF, STEQEQ)
model = read("hhe35nl.7", Model)      # a TLUSTY model file
write("copy.7", model)                # byte-identical to the Fortran output
```

`src/options_generated.jl` is generated with `julia --project=. scripts/genoptions.jl [path/to/tlusty208.f]` from the
keyword table of the Fortran source (names, order, defaults) and from `scripts/options.tsv` (group, Julia name and
meaning of each keyword; Greek letters and subscripts are used where the physics notation has them, e.g. `τ₁` for
`TAUFIR`). Keyword files still use the Fortran names. Rows marked `?` in the table are keywords that the TLUSTY guides
do not describe; they keep their Fortran names. The hydrogenic
oscillator strengths in `src/hydrogenic_generated.jl` are generated with `scripts/genhydrogenic.jl`, and the
element and partition-function tables in `src/elements_generated.jl` and `src/partf_generated.jl` with
`scripts/gentables.jl`. Literals in Fortran `DATA` statements keep the precision of the literal (a literal without a
`D` exponent is single precision), and the generators reproduce that, because the results agree with TLUSTY to
machine precision only if the tables do.

The equation of state (`chemistry`, `partition`, `saha`, `electrons`) covers atmospheres without molecules: above
9000 K only the ionization of the atoms, below it also H⁻, H₂ and H₂⁺ in the balance of hydrogen (needs the Irwin tables
of `data/irwin_bc.dat`). It uses the standard partition functions of hydrogen through zinc and the Irwin ones below
16000 K; Fe IV to IX and Ni IV to IX have their own tables (`pffe`, `pfni`). Not implemented yet: the molecular
equilibrium of `ifmol > 0`, elements above zinc, and the Opacity Project fractions.

The level populations (`occupation`, `weights`, `sabolf`, `populations`) give the Hummer-Mihalas occupation
probabilities, the Saha-Boltzmann factors with the upper sums, and the LTE populations of the explicit levels;
they agree with TLUSTY to 1e-12 on the hhe test case. Levels of iron-peak superlevels (`ifwop > 1`) are not handled yet.

The continuum opacity (`photoionization`, `gaunt`, `hephot`, `gfree`, `continuum`, `means`) gives the absorption,
emission and scattering coefficients at a set of frequencies and the Rosseland and Planck means, as `OPACF0` and
`MEANOP` do for the LTE-grey model. On the hhe case they agree with TLUSTY to 2e-12: hydrogenic and He I
bound-free with the pseudo-continuum dissolution, merged levels, free-free, Thomson and Rayleigh scattering and He⁻.
The H⁻ bound-free and free-free opacity below 20000 K (`hminus`, `iophmi`) agrees with TLUSTY to 2e-13 in the model of
an 11500 K atmosphere, and the H₂⁺ opacity (`h2plus`) below 9000 K, with the cool equation of state, agrees to 1e-12 in
models of a 7000 K atmosphere, radiative and convective. The photoionization cross-sections cover every standard
switch of the data files: hydrogenic (`ibf` 0, 1 and 7, with `werner`), Peach (2, `peach`), Henry (3, `henry`), Butler
(4), Verner et al. (5, `verner`), DETAIL (6), tabulated Opacity Project points (`ibf` > 100), H⁻ and He I, with Koester's
fits (`koester`) as well as the Opacity Project fits; they agree with `SIGK` to 3e-14 on 300000 calls. Not yet covered: CH, OH and
collision-induced opacities, the Opacity Project fits of `ibf` 9 (they need the file `RBF.DAT`), the inner-shell
cross-sections (`ibf` 15) and the iron superlevels (`ibf` 50 to 99).

The continuum frequency grid (`frequencies`, a `Frequencies` with the frequencies, Simpson weights, edge points and
the range of each continuum, as `INIFRC` sets up) reproduces TLUSTY's grid of the hhe case exactly. The grids of
opacity-table and opacity-sampling models (`ioptab > 0`, `ispodf ≥ 1`) and of accretion disks are not implemented.

`ltegrey(spec, atoms, chem, frequencies)` computes the LTE-grey starting model of a run (`LTEGR`) in memory and returns
a `Model` with the LTE level populations: the grey temperature law with the Hopf function (`hopf`, `expint`), the
hydrostatic equation integrated by predictor-corrector steps on the Rosseland-depth scale, and the interpolation
(`interpolate`) to the depth scale of the run. On the hhe case it agrees with TLUSTY to 1e-10, the limit set by
differences in `exp` and `log` between the two languages.

With `hmix0 > 0` the temperature of the convectively unstable layers is corrected with the mixing-length theory, as
`CONTMP` does: `thermodynamics` (energy, entropy and density of the LTE gas, with `entene`), `gradients` (the
thermodynamic derivatives of `TRMDER`), `mixinglength` (`CONVEC`) and `cubic` (`CUBIC`). Below 16000 K this needs the
Irwin partition functions, read from `data/irwin_bc.dat` (or `irwin_orig.dat` for `irwtab = 0`) in the `dir` given to
`chemistry` and `atoms`. The convective model agrees with TLUSTY to about 3e-5 in the column mass and 1e-5 in the
temperature: the cubic for the gradient is ill conditioned, and two gfortran builds of TLUSTY differ from each other by
the same amount. Turbulent pressure, molecules (`ifmol`), the given mass scale
(`idgrey = 3`), external irradiation and cool atmospheres are not implemented.

The optional records of a deck (level mapping for an old model, albedo tables, depth grid of the LTE-grey model)
are read into `spec.changes`, `spec.blanketing` and `spec.grid`. The hydrogen-line limits of the Fortran routine
`OPAHST` have no counterpart: their switches are not keywords in version 208.

The tests use only the small files in `test/reference/`: input decks of the TLUSTY test cases and model files
produced by a gfortran build of TLUSTY 208.
