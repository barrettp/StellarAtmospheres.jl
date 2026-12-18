# StellarAtmospheres

[![Build Status](https://github.com/barrettp/StellarAtmospheres.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/barrettp/StellarAtmospheres.jl/actions/workflows/CI.yml?query=branch%3Amain)

A Julia implementation of the non-LTE model-atmosphere program TLUSTY (Hubeny and Lanz), to be extended with the
spectrum-synthesis program Synspec.

## Status

Phase 1 of the port: the specification of a run, the atomic data of the ions, and the model container.

```julia
using StellarAtmospheres

spec = read("hhe35nl.5", Spec)        # a TLUSTY standard-input deck (compatibility reader)
spec.object                           # Star(35000.0, 4.0)
levels(spec)                          # level numbering of the explicit ions
r = resolve(spec)                     # keyword defaults and consistency rules of TLUSTY's NSTPAR

opts = Options(ifryb = 1, iacc = 40)  # all 236 TLUSTY keyword parameters, as typed fields
data = read("data/h1.dat", AtomicData; nlevels = 9)   # levels and transitions of one ion
model = read("hhe35nl.7", Model)      # a TLUSTY model file
write("copy.7", model)                # byte-identical to the Fortran output
```

`src/options_generated.jl` is generated from the keyword table of the Fortran source with
`julia --project=. scripts/genoptions.jl [path/to/tlusty208.f]`.

The tests use only the small files in `test/reference/`: input decks of the TLUSTY test cases and model files
produced by a gfortran build of TLUSTY 208.
