# Reference files of TLUSTY 3.02

Models computed with TLUSTY 3.02 as released (gfortran `-O2 -fno-automatic`), from the inputs of the same names in
`../reference`, and a spectrum of SYNSPEC 2.01. Like the results of 208 there, they are **not covered by the MIT license of this repository**: see
`../reference/README.md`.

- `cwd/t100g80l.7`: the converged LTE model of a convective white dwarf of 10000 K.
- `cwd/grey.7`: its grey model after the hydrostatic step of the Rybicki scheme (`NITER = 0`), without the refinement
  of the convective layers (`ICONRS = 1000`).
- `cwd/lyman.7`: the converged model of the same white dwarf with Koester's tables of Lyα and Lyβ (`IHYDDK = 1`,
  `CHMAX = 1e-6`). The tables are those of `../reference/data/dkdata`: not Koester's, but synthetic ones in their format,
  with numbers of our own.
- `cwd/satellites.7`: the converged model of the same white dwarf with Allard's quasi-molecular satellites
  (`IQUASI = 2`, `NUNBET = 1`, `IHYDPR = 0`, `CHMAX = 1e-6`). The tables are `../reference/data/l?quasi.dat`: not
  Allard's, but synthetic ones in their format, with numbers of our own.
- `satellites/profiles.txt`: the upper level, wavelength, densities (H, protons) and cross-section at points where
  `ALLARD` of 3.02 was called on those tables by a main program of our own.
- `satellites/alpha.spec`, `beta.spec`, `alone.spec`: spectra of SYNSPEC 2.01 on `cwd/satellites.7` with those tables
  (`NUNALP`, `NUNBET`, `NUNGAM` = 1), from 1150 to 1750 A and from 960 to 1150 A with `IHYDPR = 22` and the Stark table
  `../reference/data/tremblay.dat`, and the first window again without one. `alpha.lines` and `beta.lines` are its line
  lists. It ends the spectra at 1650 and 1100 A, where the middle line of each list is.
- `lyman/profiles.txt`: the upper level, wavelength, temperature, densities (electrons, protons, H, H₂) and
  cross-section at points where `LALPDK` and `LBETDK` of 3.02 were called on those tables by a main program of our own.
- `lyman/alpha.spec`, `beta.spec`, `alone.spec`: spectra of SYNSPEC 2.01 on `cwd/lyman.7` with those tables, from 1100
  to 1225 A and from 960 to 1030 A with the Stark table `../reference/data/tremblay.dat` as its `data/tremblay.dat`
  (`IHYDPR = 22`), and the first window again without a Stark table (`IHYDPR = 0`). `alpha.lines` and `beta.lines` are
  its line lists, of three lines of our own each. With so few, it ends a spectrum short of the end asked for (1350 and
  1100 A).
- `optab/g55l.7`, `optab/g55nryb.7`: the converged models of a star of 5500 K with the opacity table, in LTE and with H, Mg
  and Ca out of LTE.
- `hhe/grey.7`: the LTE-grey model that `hhe35lt.5` starts from (`NITER=0`).
- `hhe/cool.7`: the LTE-grey model of `hhe35lt.5` with an effective temperature of 15000 K.
- `hhe/cool.cont`: the continuum that SYNSPEC 2.01 (`-O0 -fno-automatic`) computes for `cool.7` from 3660 to 3700 Å. Its
  line list had strong Fe II lines across that window, which SYNSPEC needs to compute it and which the file leaves out.
- `hhe/helium.spec`: every twentieth point of the spectrum that SYNSPEC 2.01 computes from 6550 to 6575 Å, in vacuum
  wavelengths, for `../reference/hhe/hhe35nl.7` with the lines of `ha.list` and the table profiles of He II (`IHE2PR = 1`).
- `hhe/points.spec`: the spectrum that SYNSPEC 2.01 computes from 1400 to 1410 Å for `../reference/hhe/hhe35nl.7` with
  the lines of `hhe35nl.list`.
- `hhe/hhe35lt.7`: the converged LTE model.
- `hhe/hhe9convr.7`: the model of the input of that name in `../reference`, converged to `CHMAX = 1e-7`. At the default
  of 1e-3, 3.02 stops while the flux of the deepest layers is 1% off.
- `hhe/hhe35nc.7`: the converged non-LTE continuum model.
- `hhe/hhe35nl.7`: the converged non-LTE model with lines, from `hhe35nc.7`. `hhe35nlng.7` is the model of its seventh
  iteration (`NITER = 7`), whose populations Ng's extrapolation gives.
- `turb`, `iron`, `metals`, `molecules`, `optab/rybicki.7` and `radiative.7`: the models of the inputs of the same names,
  run as for 208. 3.02 overflows an array where a run has more frequencies than its opacity table, so that the two table
  models are those of a copy that only allocates it larger.
- `metals/toyfixed.7`, `toysampfixed.7`: the models of `toyline.5` and `toysamp.5` with every line of `toyline.dat` and
  `toyline2.dat` given a Voigt profile that does not vary with depth (`LCOMP = F`, `IFANCY = 1`, damping `1.e12`), from
  `toylt.7`.
- `turb/hhe35nc.7`, `hhe35nl.7`: the converged non-LTE continuum model with `VTB = 10`, and the model with lines that
  seven iterations from it give (`NITER = 7`). The eighth iteration of 3.02 swings: the line of hydrogen from n = 7 to
  8 is inverted there, and a change of 1e-5 in the starting model moves the converged model by 1e-3 to 5e-3.
- `dwarf/grey.7`, `dwarf.7`: those of a copy that adds the far Lyman wings only to the levels that hydrogen has; 3.02
  itself reads past its arrays with the three levels of this input.
- `hhe/surface.txt`: the row of the radiative equilibrium at the surface in the first iteration of `hhe35nc.5` from
  `hhe35lt.7` with `TAUDIV = 0.` and `IDLST = 70`, which give it the differential form alone, written by a copy of 3.02
  with print statements added to `SOLVE`. 3.02 itself diverges with these.
- `hhe/derivatives.txt`: four calls of `TRMDER` in runs of the two convective H-He inputs, written by a copy of 3.02
  that prints at every depth.
- `hhe/occupation.txt`: occupation probabilities that `WNSTOR` computes at two depths of the grey model of an A star,
  written by a copy of 3.02 with print statements added to that routine; its model is that of 3.02 as released.
