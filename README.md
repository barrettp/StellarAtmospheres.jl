# StellarAtmospheres

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://barrettp.github.io/StellarAtmospheres.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://barrettp.github.io/StellarAtmospheres.jl/dev/)

[![Build Status](https://github.com/barrettp/StellarAtmospheres.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/barrettp/StellarAtmospheres.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![codecov](https://codecov.io/gh/barrettp/StellarAtmospheres.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/barrettp/StellarAtmospheres.jl)

A Julia implementation of the non-LTE model-atmosphere program TLUSTY (Hubeny and Lanz), to be extended with the
spectrum-synthesis program Synspec.

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/barrettp/StellarAtmospheres.jl")
```

## Example

A non-LTE model of a hydrogen-helium atmosphere, from the data of the tests:

```julia
using StellarAtmospheres

dir = joinpath(pkgdir(StellarAtmospheres), "test", "reference")
spec, kw = read(joinpath(dir, "hhe", "hhe35nc.5"), Spec)    # a TLUSTY input file and its keywords
atoms = assemble(spec; dir, kw...)
abund = compose(spec; dir, kw...)
freq = sample(spec, atoms; kw...)

result = converge(Feautrier(), spec, atoms, abund, freq; kw...)
result.model                                                # the converged model
```

## Status

On the hydrogen-helium test case, models in LTE, and in non-LTE with continua, converge and agree with TLUSTY. Non-LTE
lines have their opacity, rates and linearized equations, but iterating to a model with them is not implemented yet.
Nor are convection in the linearized equations, accretion disks and spectrum synthesis.

## Documentation

- [Usage](docs/src/usage.md)
- [Design](docs/src/design.md)
- [Bugs and limitations](docs/src/bugs.md)
- [Validation](docs/src/validation.md)
- [Performance](docs/src/performance.md)

`julia --project=docs -e 'using Pkg; Pkg.instantiate(); include("docs/make.jl")'` builds them as a site in `docs/build`
(Julia 1.11 or later).
