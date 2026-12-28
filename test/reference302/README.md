# Reference files of TLUSTY 3.02

Models computed with TLUSTY 3.02 as released (gfortran `-O2 -fno-automatic`), from the inputs of the same names in
`../reference/hhe`. Like the results of 208 there, they are **not covered by the MIT license of this repository**: see
`../reference/README.md`.

- `hhe/grey.7`: the LTE-grey model that `hhe35lt.5` starts from (`NITER=0`).
- `hhe/hhe35lt.7`: the converged LTE model.
- `hhe/hhe35nc.7`: the converged non-LTE continuum model, which the tests do not compare yet.
