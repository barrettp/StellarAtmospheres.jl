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

opts = Options(ifryb = 1, iacc = 40)  # all 236 TLUSTY keyword parameters, as typed fields
data = read("data/h1.dat", AtomicData; nlevels = 9)   # levels and transitions of one ion, as in the file
model_atoms = atoms(spec; dir = ".")  # all explicit levels and transitions, numbered and with TLUSTY's defaults applied
model = read("hhe35nl.7", Model)      # a TLUSTY model file
write("copy.7", model)                # byte-identical to the Fortran output
```

`src/options_generated.jl` is generated from the keyword table of the Fortran source with
`julia --project=. scripts/genoptions.jl [path/to/tlusty208.f]`, and `src/hydrogenic_generated.jl` (hydrogenic
oscillator strengths) with `scripts/genhydrogenic.jl`.

The optional records of a deck (level mapping for an old model, albedo tables, depth grid of the LTE-grey model)
are read into `spec.changes`, `spec.blanketing` and `spec.grid`. The hydrogen-line limits of the Fortran routine
`OPAHST` have no counterpart: their switches are not keywords in version 208.

The tests use only the small files in `test/reference/`: input decks of the TLUSTY test cases and model files
produced by a gfortran build of TLUSTY 208.
