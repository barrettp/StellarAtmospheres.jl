# Reference files of TLUSTY 3.02

Models computed with TLUSTY 3.02 as released (gfortran `-O2 -fno-automatic`), from the inputs of the same names in
`../reference/hhe`. Like the results of 208 there, they are **not covered by the MIT license of this repository**: see
`../reference/README.md`.

- `hhe/grey.7`: the LTE-grey model that `hhe35lt.5` starts from (`NITER=0`).
- `hhe/cool.7`: the LTE-grey model of `hhe35lt.5` with an effective temperature of 15000 K.
- `hhe/hhe35lt.7`: the converged LTE model.
- `hhe/hhe35nc.7`: the converged non-LTE continuum model, which the tests do not compare yet.
- `hhe/occupation.txt`: occupation probabilities that `WNSTOR` computes at two depths of the grey model of an A star,
  written by a copy of 3.02 with print statements added to that routine; its model is that of 3.02 as released.
