# StellarAtmospheres

[![Build Status](https://github.com/barrettp/StellarAtmospheres.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/barrettp/StellarAtmospheres.jl/actions/workflows/CI.yml?query=branch%3Amain)

A Julia implementation of the non-LTE model-atmosphere program TLUSTY (Hubeny and Lanz), to be extended with the
spectrum-synthesis program Synspec.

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

The equation of state (`chemistry`, `partition`, `saha`, `electrons`) covers T > 9000 K with the standard
partition functions of hydrogen through zinc. Not implemented yet: the Irwin partition functions, H⁻, H₂ and
molecules (cooler atmospheres), Fe and Ni stages 4-9, elements above zinc, and the Opacity Project fractions.

The optional records of a deck (level mapping for an old model, albedo tables, depth grid of the LTE-grey model)
are read into `spec.changes`, `spec.blanketing` and `spec.grid`. The hydrogen-line limits of the Fortran routine
`OPAHST` have no counterpart: their switches are not keywords in version 208.

The tests use only the small files in `test/reference/`: input decks of the TLUSTY test cases and model files
produced by a gfortran build of TLUSTY 208.
