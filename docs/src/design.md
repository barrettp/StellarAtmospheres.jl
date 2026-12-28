# Design

## Goals

- **One program, in memory.** TLUSTY is run three times to reach a non-LTE model with lines (LTE, non-LTE continua,
  non-LTE lines), and each run reads the model file of the one before. Here the stages pass `Model`s to each other, and
  files are read or written only when asked for.
- **Inputs are arguments.** What a run computes is a `Spec`, and the settings are keyword arguments of the functions
  that use them. Reading TLUSTY's input, keyword and model files is a compatibility layer.
- **The same results as TLUSTY**, part by part, before anything is changed. [Validation](validation.md) lists how close
  each part is.
- Spectrum synthesis, after Synspec, works from a converged model in memory (`synthesize`).

## Conventions

- Functions have one-word verb names, and the types of their arguments say what they act on: `solve(spec, …)` makes the
  LTE-grey model, `solve(Feautrier(), …)` solves the transfer equation.
- TLUSTY's integer switches are types where they choose a method, such as the subtypes of `XSection` or of the level
  dissolution, so that a new case is a new type with its own methods.
- Names use the Greek letters and subscripts of the physics, such as `τ₁` and `λ`.
- Numbers in the code (fit coefficients, tolerances, iteration limits) are uppercase constants named in the file that
  uses them.

## Physical constants

The code uses one set of physical constants, `constants()`, a `Constants` with uppercase fields (`K.PLANCK`,
`K.BOLTZMANN`, `K.EH`, ...). The default is CODATA 2022 from PhysicalConstants.jl; `Constants(PhysicalConstants.CODATA2018)`
is another CODATA set. `Constants(:tlusty)` has the rounded values that TLUSTY 208 hard-wires, in the single precision
that its literals have, and the tests use it to reproduce the Fortran program.

## Behaviour where TLUSTY slips

Apart from the constants, `behaviour()` says what the code does where TLUSTY departs from what it evidently means to
compute: `Corrected()`, the default, `Tlusty302()`, which reproduces TLUSTY 3.02 (and SYNSPEC 2.01), or `Tlusty208()`,
which reproduces TLUSTY 208. The port is moving from 208 to 3.02: most tests still compare with 208 under `Tlusty208()`,
and those of the models of 3.02 under `Tlusty302()`, both with `Constants(:tlusty)`. The slips of 3.02 are
[listed with the bugs](bugs.md).

The atomic model, the frequency grid and a table of cross-sections (`tabulate`) keep the behaviour they were built with.
Coefficients and parameters that TLUSTY writes as single-precision literals are data, and keep that precision in both.
The line profiles are stored in single precision under `Tlusty208()`, as TLUSTY keeps them.

## Data from the Fortran source

The data of each element are in one file in `data/`, named after it (`data/hydrogen.jl` to `data/einsteinium.jl`): its
weight, abundances, ionization energies and Verner fits, and for some elements tables and fit coefficients of their own.
`scripts/genelements.jl` generates the files from the Fortran source, and the partition-function tables of hydrogen
through zinc, which are in `src/partition/` (one file per element, with the routines that are for that element only above
the generated part). Literals in Fortran `DATA` statements keep the precision of the literal (a literal without a `D`
exponent is single precision), and the generator reproduces that, because the results agree with TLUSTY to machine
precision only if the tables do. `scripts/genmolecules.jl` generates `data/molecular.jl`, the tables of the H₂⁻, CH and
OH opacities, in the same way.

`src/keywords.jl` is generated with `julia --project=. scripts/genkeywords.jl [path/to/tlusty208.f]` from the keyword
table of the Fortran source (names, order, defaults) and from `scripts/keywords.tsv` (Julia name and meaning of each
keyword). Rows marked `?` in the table are keywords that the TLUSTY guides do not describe. The keywords of the routines
that are not yet ported are in the table but no function uses them yet.

## Tests

The tests use only the small files in `test/reference/`: input files of the TLUSTY test cases, model files produced by a
gfortran build of TLUSTY 208, values printed by instrumented builds of it, and small data files of its distribution
(atomic data, molecule and collision-induced absorption tables).
