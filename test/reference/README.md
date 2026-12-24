# Reference files

The tests compare this package with TLUSTY 208, the model-atmosphere program of I. Hubeny and T. Lanz. Much of what is
in this folder comes from TLUSTY, and **those files are not covered by the MIT license of this repository**. The copy of
TLUSTY that they come from holds no license file or terms, so the rights to them remain with its authors and with the
authors of the data that it distributes. Hubeny, TLUSTY's developer, has confirmed that the program has no license and
that he has no objection to this Julia port.

## Copied unchanged from TLUSTY's distribution

- Data: `data/CIA_H2H.dat`, `CIA_H2H2.dat`, `CIA_H2He.dat`, `CIA_HHe.dat` (collision-induced absorption), `h1.dat`,
  `h1s16.dat`, `he1.dat`, `he2.dat` (model atoms), `hmin.dat` (TLUSTY's `hm.dat`), `irwin_bc.dat` (partition functions,
  Irwin 1981) and `tsuji.molec_bc2` (molecules).
- Inputs of its test cases: `bstar/BGA20000g400v2a.5` and `nst`; `cwd/t100g80l.5`, `t100g80n.5`, `cwd.flag` and
  `cwdn.flag`; `disk/d1lt.5`, `d1nl.5` and `param`; `hhe/hhe35lt.5`, `hhe35nc.5` and `hhe35nl.5`; `optab/g55l.5`,
  `g55l.param`, `g55nres.5`, `g55nryb.5`, `nres.param` and `nryb.param`; `molecules/cwd.5` and `cwd.flag`, which are
  copies of those of `cwd`.
- A saved result of its test cases: `optab/g55l.7`.

## Excerpts of TLUSTY's data

- `hhe/hhe35nl.list`: the lines between 1390 and 1420 Å of the line list `linelist.test`.
- `data/tremblay.dat`: the hydrogen profiles of the lines 1–2, 1–3 and 2–3 from the table of the same name.
- `data/he2prf.dat`: the profile of the He II line 4–6 from the table of Schoening and Butler of the same name.
- `hhe/lya.list` and `ha.list`: a few lines of `hhe35nl.list` moved to the regions of Lyα and Hα.
- `optab/table.dat`: every 2000th frequency of the opacity table `optab11_7f.dat`.
- `optab/hmc.dat`: every 2000th frequency of the opacity table `optab11_7hmc.dat`.

## Produced by running TLUSTY

- Every other `.7` file: models that TLUSTY computed.
- Every `.txt` file: values that TLUSTY printed, some of them from copies changed to print more. `data/pffeni.txt` holds
  its partition functions of iron and nickel.
- Every `.cont` file: the continuum flux that Synspec 54 computed for a model.
- Every `.lines` file: the lines that Synspec 54 selected for a model, one per line: ion, frequency, excitation
  energies over k, ln gf, three damping parameters and the reach of the profile. A copy of Synspec with print
  statements added wrote them.
- `molecules/spectrum.list` and `spectrum.molecules`: the records between 499.75 and 500.06 nm of the line lists
  `gfATO.dat` (without the elements above zinc) and `gfMOL.dat`, of Kurucz, and `data/EXOMOL/*.pf`: the lines at the
  temperatures of the cool model, and the last, of the ExoMol partition functions that come with TLUSTY.
  `molecules/spectrum.spec` is the flux that Synspec 54 computed with them.
- Every `.spec` file: opacities at one depth and the spectrum that Synspec 54 computed for a model with lines, from a
  copy changed to print the frequencies and the opacities; `hhe35nl.spec` with a line list without the lines of carbon,
  nitrogen and oxygen, `ha.spec` with the excerpt of `tremblay.dat`; `molecules/spectrum.spec` has the flux alone.

## Written for these tests

- The other `.5`, `.flag` and `.param` inputs, in TLUSTY's formats, many of them edited copies of its test cases.
- The made-up atoms and line lists, `data/toy*`.
- The small He I model atoms `data/he1mean.dat` and `he1split.dat`.
