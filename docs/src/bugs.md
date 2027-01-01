# Bugs and limitations

Bugs of this package belong in its [issue tracker](https://github.com/barrettp/StellarAtmospheres.jl/issues). This page
lists what is known about the program that it ports, and what the port does not do yet.

## Slips of TLUSTY

Each row is something that TLUSTY 3.02, or for spectra SYNSPEC 2.01, does, and what the code does by default
(`Corrected()`); see [Design](design.md). The rows come from reading their sources, and most of the sizes quoted have
not been measured with them.

`Tlusty302()` does what the left column says, as far as the port goes: the converged convective model of a pure-hydrogen
white dwarf of 10000 K and log g 8 agrees with TLUSTY 3.02 to 1e-4 in temperature and column mass and 3e-4 in electron
density. A star of 5500 K with an opacity table agrees to 1e-4 in temperature, column mass and density, and to 1e-3 in
the populations except neutral Mg and Ca in the Rybicki scheme, which are 1.2% apart: 3.02's own scheme for a held
structure agrees there with this package. H-He LTE-grey models from 10000 K to 35000 K agree with TLUSTY 3.02 to
1e-5. The converged models of 35000 K in LTE and out of LTE, with and without lines, and those of the made-up metals
agree to 1e-5 in the structure and 1e-4 in the populations, and those of the made-up iron to 1e-4 and 2e-3, in 3.02's
numbers of iterations. With Koester's tables of Lyα and Lyβ (`IHYDDK = 1`) the white dwarf of
10000 K agrees to 3e-5 in temperature and 2e-4 in electron density, and its spectra around Lyα and Lyβ to 5e-4 with SYNSPEC 2.01. With Allard's quasi-molecular satellites (`IQUASI = 2`) it agrees to 4e-5 and 3e-4, and its
spectra to 2e-3. The continuum spectrum of the model of 15000 K from 3660 to 3700 Å agrees with SYNSPEC 2.01 to
1e-4. The damping widths of He I lines agree with 3.02 to 1e-15, the populations of a non-LTE model with Mg lines before
its first iteration to 1e-3, and the He II 4 → 6 line with SYNSPEC 2.01 to 2e-4. The changes to the collisional rates of
hydrogen, the Rayleigh scattering of a model with a table, H₂⁻, the H₂-H absorption of spectra and the choice of lines
were checked against the source alone.

The model of 35000 K with lines out of LTE and 10 km/s of microturbulence agrees to 1e-4 through seven iterations and to
1e-3 converged. 3.02's eighth iteration swings, as the line of hydrogen from n = 7 to 8 is inverted there, and a change
of 1e-5 in its starting model moves its own converged model by 1e-3 to 5e-3.

Other models of the inputs of the tests agree with 3.02 to 2e-3 or better in the structure: those with molecules at
3500 K, those with the reduced opacity table, and the white dwarf of 20000 K with three levels. A star of 6000 K
without molecules agrees to 1e-4, and a convective star of 9000 K in the Rybicki scheme to 1e-3 once both are converged
to 1e-7: at the default, 3.02 stops with the flux of its deepest layers 1% off. The white dwarf of 10000 K out of LTE
still differs by 4e-2 (neither converges to `CHMAX = 1e-8`). The number of iterations can differ from 3.02's by a few.
In the Rybicki scheme 3.02 does not converge for the H-He models of 35000 K, where this package does, nor for the cool
models with molecules, where neither does. On some other inputs 3.02 stops with a segmentation fault.

The grey model of the white dwarf of 10000 K, as 3.02 writes it after the hydrostatic step of the Rybicki scheme, agrees
to 1e-4 when 3.02 leaves out its refinement of the convective layers (`ICONRS` beyond `NITER`), which is not ported. With
the refinement the temperatures differ by 1e-3 and the electron densities by 8e-3.

| TLUSTY 3.02 | `Corrected()` |
| :--- | :--- |
| a model atmosphere leaves out what lies above its first depth point, by the new default `IUBC = -1`: in a white dwarf of 10000 K the surface is 500 K cooler than with 208 | counted (`iubc = 0`) |
| the far wings of the Lyman lines to the levels 4 to 9 are added outside the frequencies of those lines, with oscillator strengths of their own, of which that to the level 8 is `3.183e03` for `3.183e-3` (`LUPPER`): in that white dwarf it is most of the opacity at 885 Å, and raises the Rosseland mean at depth by 2% | no wings outside the lines; with the right strength they would add about 1e-5 of the opacity |
| in the Rybicki scheme the derivatives of the convective flux take the changes of ∇ad and of the radiative losses in terms that lack the factor 3F/2Δ of the flux and divide by the temperature step twice, which changes the iterations and not the converged model (`RYBENE`) | no such terms |
| `STARK0` divides the shifts of the Stark components by Z⁵, and `LINPRO` still takes the field of He II for them, so that Z⁵ comes in twice: the approximate wings of the He II lines of a model atmosphere are 181 times weaker | Z⁵ once |
| above 10⁵ K, the exponential integral in the collisional ionization of He II is divided by the temperature where its argument is meant (`SZIRC`): at 1.3×10⁵ K the rate from the ground state is 20 times too large, that from n = 5 by 14% | by its argument |
| the linearization takes the derivative of the whole source function, scattering included, with a Λ* from the solution that keeps the scattering in its matrix, which at the deepest depth lacks a division by the diagonal element (`RTEFR1`, `ALIFR1`) | the derivative of the thermal source, corrected for the scattering |
| the derivatives of the radiative equilibrium have the terms from the density only at the deepest depth (`F0`, `F0M` of `ALIFR1`) | at every depth |
| at the surface, the derivative of the radiative force in the hydrostatic equation is that of the thermal source and is counted twice for the density, and the differential form of the radiative equilibrium lacks the Eddington factor (`ALIFR1`, `BHE`) | of the whole source, once, with the factor |
| at the lower boundary, the derivatives with respect to the depth above take the Eddington factor of that depth, and those of the hydrostatic equation the opposite sign | the factor of the deepest depth |
| the smaller number of Λ iterations for a temperature that has settled is set and never taken (`NITLAM`) | taken |
| the cross-sections of the iron lines are never made again: the call of `IROSET` after the iterations 7, 11 and 15 is commented out | made again where the temperature has changed |
| the convective grey model never sets the radiation pressure, so that all of the total pressure but the turbulent one is gas pressure (`CONTMP`) | with radiation pressure |
| in the Rybicki scheme the gas pressure between two depths is the mean of theirs, not the total pressure less that of radiation, and at the deepest depth the radiation pressure is multiplied by 4π/c twice (`RYBENE`) | total less radiation pressure |
| above 16000 K the internal energy and entropy of the convective derivatives take the partition functions of `PARTF`, with the last bound level at 2.154e4 √(T/nₑ), where it goes as the fourth root elsewhere (`ENTENE`): up to 0.2% in the specific heat and the adiabatic gradient of a hot atmosphere | the ground-state weights, where Irwin's tables end |
| He I has no Rayleigh scattering above 8×10¹⁴ Hz at the explicit frequencies of a model atmosphere (`OPADD0`) | at every frequency |
| the neutral atoms that dissolve the upper levels are those of H I alone, where SYNSPEC 2.01 counts He I too (`WNSTOR`) | H I and He I |
| the radius of the level n of every ion, which those neutrals may not come into, is that of hydrogen's, n² (`WNSTOR`, `WN`, also SYNSPEC 2.01) | n²/z |
| the density of those neutrals is that of the populations before the ones that are computed, and zero at the start of a model | that of the populations computed |
| the pseudo-continua of a spectrum take no correlation of the plasma, whose parameter is put to zero (`DWNFR0` of SYNSPEC 2.01): up to 1% in the flux of an A or B star redward of the Balmer edge | the parameter of the structure, as in TLUSTY and Synspec 54 |
| Sc II has the partition-function table of Ca III | its own table (at 5000 K: 23 instead of 1) |
| the temperature derivative of an Irwin partition function is zero, because `PARTF` tests `dut`, which it has just set to zero, in place of `du0`. It enters the linearization, not the converged model | from d ln U / d ln T of the table |
| line profiles (`PRFLIN`), iron cross-sections (`SIGFE`) and the 4π/c of the heights of a disk (`PZEVLD`) are rounded to single precision | double precision |
| the middle Simpson weight of the frequency grid uses the single-precision `4./3.` | double precision |
| a merged superline has its first point twice and its ends at its limits, because `0.99999999` is a single-precision literal (`sample`) | just inside its limits |
| on a frequency grid without edges or lines (`ntail ≤ 0`), Simpson's correction of the weights goes over the grid twice and one point past its end | once |
| the lower pressure point of the convective derivatives is displaced by `dift` | by `difp` |
| the tabulated profiles of hydrogen are interpolated in temperature and electron density with a three-point formula of which two points are set (`INTHYD`), which interpolates the logarithm of the profile divided by the temperature, or density, in place of the logarithm: in a white dwarf of 20000 K the cross-sections of the Lyman and Balmer lines are off by about 1%, and by up to 5.5%. The third point is what the compiler leaves in it | linear in the logarithm of the profile |
| a line whose profile does not vary with depth has none unless it is the Doppler profile (`LINSET`, `LINPRO`) | computed at every depth |
| beyond the frequencies of an opacity table, the logarithm of its opacity is put to zero in place of the opacity, which leaves 1 cm²/g (`TABINT`) | no opacity |
| `RAYLEIGH` takes 2.78 for the 2.784 of the Rayleigh cross-section of hydrogen that the rest of TLUSTY has | 2.784 |
| a continuum without a threshold takes a cross-section of 1 cm², times the factor for the charge | that of the one before it, unscaled |
| the hydrogen pseudo-continuum decays from the third level, to an edge read with the wrong index | above the third level, to its own edge |
| the test for negligible mean intensities (`radzer`) takes the k-th frequency of the whole grid for the k-th linearized one | the frequency of that point |
| from the 19th iteration on, one that follows an extrapolation reuses the matrix (`converge`) | every such iteration is complete |
| complete linearization stops once the largest change of a population at the surface is at most 10 `CHMAX`, whatever the other changes: a model with the made-up Mg stops after 6 iterations, at changes of 0.28 (`SOLVE`) | only once every change is at most `CHMAX` |
| the collisional ionization of the merged level of H I has Boltzmann factors of 1, computed with `EH/(1/kT)` (`collide`) | with `EH/kT`: a few percent less |
| collisional excitation into that level also counts as ionization of the lower level | counted once: ionization of the levels below is smaller, for n = 8 by a factor of 50 |
| the collisional rate into an averaged n = 2 level of He I is the ground state's, whatever the lower level | from the lower level |
| excitation to the levels above the explicit ones is never counted as ionization: `COLH` has its `NHL=N1Q` commented out for hydrogen without a merged level, and for other elements `COLIS` leaves out the loop over them when `N1Q ≥ 0`, and the loop is empty when `N1Q < 0` | counted, with those levels bound by the square of the ion's charge |
| above level 10, `COLH` replaces the collisional ionization factor i³ of hydrogen by a polynomial whose coefficients it reads past the end of their table | i³ |
| a line of a heavier element with collision code 0 gets no upward rate, and a downward rate left over from the transition before it; none of the light-element data files of the B-star test has one | Van Regemorter's formula with ḡ = 0.25 |
| where a line has been dropped, Simpson's correction of the quadrature weights carries on through its points (`LINSEL`): 6×10⁻⁵ in the temperature of one iteration of a model with Mg II lines | it ends at them |
| the approximate Stark profile of a He II line with a narrow Doppler core takes the crossover to its wings from whatever was computed before it (`DIVSTR`, `tabulate`): up to 60 per cent in a few profiles, 2 per cent in the mean intensity | its own crossover |
| the profiles of the lines are computed once, from the model that the iterations start with (`converge`): recomputing them changes the converged `hhe35nl` model by up to 0.5% in temperature and densities and 33% in some populations | from every model |
| the van der Waals width of a Voigt line takes the number of the atom among the explicit ones for its atomic number, and gives the second explicit atom, whatever it is, none (`DOPGAM`) | the atomic number |
| for a disk, the largest line frequency (`frlmax`) is set, and the H₂⁺ and other molecular opacities of hot stars are kept, as if its effective temperature were 0, which it is until `INPDIS` has run; lines above 3.288×10¹⁵ Hz, such as the Lyman lines of He II, are left out | set from the disk's temperature, which makes the midplane of the converged `d1nl` model 0.7% hotter |
| the excess of the convective gradient over that of the elements is the difference of two nearly equal numbers (`CONVEC`), which is round-off, or zero, where the elements carry nearly all the flux (a flux error of order 1e-4 in a few layers of a model with turbulent pressure) | the stable form of the same root |
| the collision strength of two superlevels of an iron ion takes the lines of the pair (even, odd) only where the even one comes first, in the order of their energies; where an odd superlevel is the lower, only the strength from all the levels counts (`INKUL`, `LEVCD`): 233 of the 1225 pairs of Fe III in the B-star test | the lines count in both orders |
| on the grid of opacity sampling, the first point is linearized for a continuum whose linearized points reach point 100 or begin at 0, because `INIFRC` counts from a point that it has not set (`takes`) | not linearized |
| heights of a disk that do not increase upwards are replaced from the first such depth, counted from the central plane, up to the last one before the second, or to the surface if there is no second (`PZEVLD`) | up to the first |
| for a disk, the radiative force of lines is measured against a gravity that is not set before the first linearization and afterwards is that between the two deepest points (`RADPRE`), which leaves out more lines | the gravity at each depth |
| the points of lines left out of the radiative force (`RADPRE`) come from the populations that the last Λ iteration started from (`converge`) | from the populations it ended with |
| in an atom with lumped levels, a level group that is left out of the rate equations but still holds atoms is not pinned to them (`RATMAT`): its linearized equation is nearly singular, and the first iteration of a carbon model at 20000 K changes such a group by a factor of 257000 before the change is limited | pinned to its population |
| a line with inverted populations has a negative opacity until the 100th iteration (`itlas`, after which `LASER` drops the line). Where the total opacity of a depth then comes close to zero, the source function there is meaningless and the iterations jump (`OPACFD`, `OPACF1`) | it neither absorbs nor amplifies, and keeps its spontaneous emission |
| the charge balance of the molecular equilibrium leaves out the positive molecular ions, which it sums and does not use, and counts a doubly ionized atom as one charge (`RUSSEL`): 7×10⁻⁵ in the electron density at 3500 K | both counted |
| the Irwin table's VO has the partition function of CrO, the row below its own (`MPARTF`): three times too large at 3000 K. Synspec takes the right row | its own row |
| Synspec adds the positive molecular ions to the electron balance of its molecular equilibrium without the electron pressure that the others have (`RUSSEL`): 0.2% in the electron density at the surface of the 3500 K model | with it |
| above 2500 K, Synspec takes the absorption induced by H₂-H collisions at the highest temperature of its table | zero, as in the structure |
| Synspec sets the strength of the weakest line that it keeps from a continuum without the tables of detailed cross-sections, which it has not read by then, and, unless He I is explicit, without the free-free absorption of He⁻ and the collision-induced absorption with helium | from the whole continuum |
| Synspec takes the detailed cross-sections of its tables (`PHTX`) linearly in frequency and cross-section, and as those of levels in equilibrium, which emit their absorption times the Planck function, also in a non-LTE model | interpolated as in TLUSTY, and emitting by the populations |
| Synspec ends a pseudo-continuum of H I or He II at the limit of the level three higher, or two higher from the eighth level on, which it finds by its place among all the levels: every level of He II counts as one | the eighth by its quantum number |
| Synspec multiplies the spacing of the points of a spectrum by a single-precision 0.1 (`INIBL0`): where two lines are a whole number of spacings apart, it sets one point fewer between them (1196 against 1201 points from 1400 to 1410 Å) | by 0.1 (the grid of `Corrected()` is its own) |
| Synspec leaves out the outermost depth of a Kurucz model, as the format with which `INKUR` reads it skips one line too many | every depth |
| where the line list ends within the window, Synspec starts its spectrum at the first line that it keeps and ends it just short of the last but one | not reproduced in any setting: the whole window |
| Synspec chooses the lines of a list by their wavelength in it, in air beyond 2000 Å, against the limits of the spectrum in vacuum, so that lines near one end of the window are left out and others beyond the other taken | not reproduced in any setting: by the vacuum wavelength |
| the doubly ionized atoms are not among the particles and nuclei of the molecular equilibrium: `MOLEQ` computes them and nothing reads them (`ANION2`), though they are most of some elements at 8000 K (`associate`) | counted |
| the entropy of the molecular equilibrium multiplies d ln u / d ln T of each species by k T² (`MOLEQ`) | d ln u / d ln T |
| the electron takes the mass of uranium in the partition function from which molecules without Irwin data take theirs (`MOLEQ`), which changes their entropy | the mass of the electron |
| the molecular equilibrium takes the abundances of its first call, and the helium of the first depth, for every depth | those of the depth |
| the CH opacity is always zero: `SBFCH` assigns the cross section to a variable of another name | the cross section |
| the OH opacity is the cross section times the partition function of OH times the number of OH molecules (`SBFOH`, `OPADD`): the function is that of ATLAS9, which has the number of molecules over the partition function. The opacity is some hundred to some thousand times too large | the cross section times the number of molecules, for CH too |
| below about 2520 K the H₂⁻ free-free absorption at wavelengths beyond its table is read from outside it (`h2minus`) | zero outside the table |
| above 2500 K the H₂-H collision-induced absorption returns without setting its result (`cia_h2h`), so that the H₂-He absorption is added again | zero |
| above the highest temperature and wavenumber of a collision-induced absorption table the value is read from past its end (the `cia_` routines) | negligible |
| the hydrogen and helium of an element without explicit levels are missing from the sources of their atoms, among them the He⁻ free-free absorption and the Rayleigh scattering of He I (without molecules, and above `TMOLIM` with them): `STATE` leaves a number of the order of the abundance where the density per cm³ belongs | the neutral atoms |
| the LTE-grey model of a star without convection is left on its integration grid, not interpolated onto the optical depths asked for, when `IDEPTH = 0`, the default (`LTEGR`): in the H-He models of 35000 K this changes the temperature by up to 8% and the density by up to 22% | interpolated |
| `SABOLF` leaves every sum over the levels above the explicit ones zero, by a test that always holds (`if(ion.ge.0)`): in the H-He models of 35000 K up to 0.2% in the density and 0.8% in a population | summed |
| a hydrogenic continuum has no Gaunt factor from 10 times its edge on (`SIGK`), where the fit still holds: for the ground state of hydrogen the cross-section is 6% too large at 10 times the edge and a third too large at 30 times | the factor at every frequency, as in SYNSPEC; beyond some 40 times the Lyman edge the fit fails |
| between 0.95 of its edge and the edge, a hydrogenic continuum takes the Gaunt factor of the edge twice (`SIGK`) | once |
| SYNSPEC takes the Doppler width of the lines of molecules, to choose them, at the start of the spectrum | at each line |
| the LTE-grey model with molecules takes the mean mass and the abundances at a point of its depth grid from the point of the same number of its integration grid (`LTEGR`): 4% in the electron density at 3500 K | the equilibrium at the temperature and density of the point |
| with convection, the LTE-grey model keeps the total particle density of before the convective correction of the temperature (`LTEGR`) | that of the corrected temperature |
| the iterations of complete linearization with a matrix of their own add the Rayleigh scattering of an opacity table to the scattering and not to the extinction (`OPACFD`), so their transfer equations do not have the source function of the formal solutions | in neither |
| the table of solar abundances has 9.99 for actinium, a lost minus sign, which would give it a third of all the heavy elements; Synspec's table has -9.99 | -9.99, as Synspec has |
| Synspec's partition functions of carbon, nitrogen and oxygen from the sixth stage on are far too large where the density is low, up to 1e8 for O VI in place of 2, and the ionization then puts most of the element there: `PARTF` reads its table `INDEX0(5,30)` past the first bound and takes those of the elements that follow, for C VI that of N I, for O VI that of F I and for the bare C VII that of N II | not reproduced in any setting: the lines of these three elements differ from Synspec's |
| Synspec looks for the point of an interval nearest to the center of a line by every second point after the first step, and counts the reach of the line from there | not used: each line is counted by its distance in wavelength |
| in placing the points of a spectrum, `INISET` takes a wavelength step from a frequency, so whether a point is beyond the reach of the lines is judged at the start of each stretch between two lines | points between all line centers |
| Synspec takes the speed of light in single precision (`CNM`, `CAS`), so that the wavelength of a point is 3.5e-8 too long: 4e-5 Å at Lyα, which changes the flux near the core of a narrow line by 0.1% | the wavelength of the point |
| Synspec leaves the table of the He II line 3 → 5 unused, by a test of `j > 5` | used |
| SYNSPEC 2.01 takes 227.9384 Å for the He II limit of 227.838 Å, and in vacuum wavelengths for the series from 3 and beyond too, for which it takes 227.7776 Å only when it writes air wavelengths: the tabulated line at 1640.4 Å is put at 1641.2 Å, that at 6560 Å at 6564.6 Å | 227.838 Å for every series; 227.7776 Å, which Synspec 54 takes from 3 on, is the value in air |
| SYNSPEC 2.01 extrapolates the H₂-H collision-induced absorption below the 1000 K of its table, linearly in the temperature | zero, as in Synspec 54 |
| SYNSPEC 2.01 chooses among the atomic lines whose exponent gf − E/kT is above −50 (`INILIN`) | above −30, as in Synspec 54 and `INMOLI` |
| a natural width of a Voigt line from −1.1 to 0 is that of a classical oscillator (`DOPGAM`) | only 0 is |
| a negative first Stark parameter of a Voigt line, which `RDATA` no longer takes as a logarithm, is a factor on the approximate width from the effective quantum number, and 0 is no Stark broadening (`DOPGAM`) | it is a logarithm, and 0 asks for the approximation |
| a line whose profile the data file does not make depend on depth (`LCOMP = F`) and which asks for another than the Doppler one (`IFANCY ≠ 0`) has no profile on an explicit grid, where `LINSET` sets the Doppler one only and returns at once when called again with the model, and the Doppler profile on the grid of opacity sampling (`LINSPL`). TLUSTY 208 gives it its own; no data file distributed with it has such a line | its own profile |
| the derivative of the radiation pressure with temperature, in those of convection, is its value deep in the atmosphere at every depth: the line with the factor 1 − e^(−τ) is overwritten (`TRMDER`, `TRMDEP`) | with that factor at every depth; TLUSTY 208 takes zero from τ = 50 on and, having no optical depth for it yet, at every depth of the LTE-grey model |
| the H₂⁺ opacity is cut off above 9000 K (`OPADD`, `OPACTR`): a model with a depth at that temperature may have no solution, as that of the white dwarf of 10000 K from TLUSTY's grey model, where 19% of the opacity at 1399 Å goes at once | it fades out linearly from 9000 to 9100 K |
| the H₂⁻ free-free absorption is zero above the highest temperature of its table, where 208 stops (`h2minus`) | an error |
| above the highest temperature of a He II table Synspec keeps the measure of the Doppler width of the point it computed before (`INTHE2`) | that of the depth |
| Synspec takes the last explicit level of hydrogen from local thermodynamic equilibrium with the protons, whether or not it is a merged level (`HYDLIN`) | the population of the model, unless the level is merged |
| Synspec moves the start of a spectrum up to the first line of the list, less four Doppler widths, if that is beyond the wavelength asked for, and so leaves out what the hydrogen lines do there | not reproduced in any setting: the spectrum begins where asked |
| `STATE` of Synspec has 2.145e4 in the principal quantum number of the last bound level, where TLUSTY has 2.154e4 | 2.154e4, as TLUSTY has |
| with molecules, the grey model of the Rybicki scheme and its iterations, and complete linearization with a held structure, keep the mean mass of the atoms: without particle conservation (`INPC = 0`) `MOLEQ` puts the old value back, though the electron density and the abundances stay those of the molecules. At 3500 K the densities of the upper layers are low by up to 45% | the mean mass of the gas with its molecules |
| the Rybicki scheme takes the molecules for its derivatives at the displaced temperature and leaves them there (`OPACTR`), so that the radiative equilibrium and the radiation field are those of molecules 1% hotter: at 3500 K the model carries 1.7% too much flux in the upper layers | the molecules of the temperature of the depth |
| the Rybicki scheme solves for the temperature corrections without scaling the rows of its matrix (`LINEQS`), which differ by some 20 orders of magnitude: in the first iteration of the H-He model out of LTE those of the outer 14 depths are round-off, up to 9 times the temperature, in place of -5% | not reproduced in any setting: rows and columns are scaled |
| out of LTE, the Rybicki scheme starts an iteration with radiative rates left from an earlier step: `INILAM` has its call of `RATES1` commented out | not reproduced in any setting: rates from the opacities of the model |
| out of LTE, the Rybicki scheme takes the collisional rates of an iteration from the model before its first hydrostatic step (`COLRAT`, which `INILAM` sets), through the lambda iterations and the closing `RYBHEQ`: after one iteration of the H-He model densities differ by 1% and populations by 10%, after three temperatures by 8% | not reproduced in any setting: those of the current model. With TLUSTY's choice the 10000 K white dwarf takes 74 iterations in place of 50, and does not converge without molecules |
| with Koester's tables of Lyα and Lyβ (`IHYDDK`), their far wings take the protons of the deepest depth, in the opacity and in the derivatives of the Rybicki scheme (`OPADD` and `OPACTR` pass on an `ANP` that another routine left): 7% in the temperature of that white dwarf | the protons of each depth |
| `DKPROF` takes the densities of a table in the order of its file, and `ly_alpha_hp2026.tab` has 18.5 before 18.0 | in order |
| SYNSPEC 2.01 reads Koester's tables only when it reads Stark tables as well (`IHYDPR`): without them the electrons alone broaden Lyα and Lyβ | the tables |
| `quasim` weighs Allard's satellites of Lyβ (`IQUASI` = 2) with the populations of Lyα | those of Lyβ |
| the grey model takes its opacity from `OPACF0`, which has no satellites, and the profiles of the lines are computed from that model | the satellites in it |
| SYNSPEC 2.01 adds Allard's satellites to the whole of a Stark table, which counts the broadening by protons twice; TLUSTY halves the table | half of it |
| SYNSPEC 2.01 adds Allard's satellites to Koester's tables, which have their own | Koester's alone |

Not reproduced, of 3.02 and SYNSPEC 2.01: `VOIGT` takes π and √π in single precision, which shows only where the
damping parameter is so small (4e-9 for a He I line without natural width) that the function is mostly round-off: 23% in
one population, 12% with the same constants. `IQUASI` = 2 without `NUNBET` halves the wings of Lyβ and reads none of its
satellites (`satellites = :lyβ` reads them). SYNSPEC 2.01 opens the tables of Lyγ and Hα on the unit of that of Lyα, and
its `lhquasi.dat` of Hα is not in the format that it reads: the satellites of Hα are not ported. With
approximate profiles for He II and He I (`IFHE2 > 0`, `IHE1PR = IHE2PR = 0`) SYNSPEC 2.01 stops with a segmentation
fault, as `HE2LIN` reads `ILHE2(0)` of an array that is not allocated; the port computes those lines. 3.02 adds the far
Lyman wings to the levels 4 to 9 even where hydrogen has fewer levels, reading past its arrays: with three levels the
column mass of a white dwarf of 20000 K is 20% off the one with the loop bounded, which the port matches. With more
frequencies than its opacity table holds, it writes past the table, and `CORRWM` writes `lskip` at a depth beyond the
last. With `IHYDDK` and no Stark table (`IHYDPR = 0`) 3.02 stops, reading a file that it has not opened; the port runs.
Where H₂ is below 1e-10 of the hydrogen, `LALPDK` keeps its profile of an earlier call (1e-5 in the electron density of
that white dwarf); the port leaves it out.

Not reproduced: the iterations of complete linearization with a matrix of their own leave out an opacity table beyond its
highest frequency, where the formal solutions take its 1 cm²/g (5e-7 of the opacity there). `MOLEQ` leaves out molecules with a pressure below 1e-20 dyn cm⁻², and keeps for them the densities of an
earlier call; `associate` gives zero. In the convection stage of the grey model of the white dwarf of TLUSTY's distribution
the surface thus absorbs with the CH and OH of deeper layers, 7% more at 1050 Å, and the electron density there is lower
by 0.1%; out of LTE, where CH and OH are a larger part of the heating, its temperature differs by 3e-4 and its electron
density by 2e-3 at the surface. TLUSTY's LTE levels are tied to the protons in one rate matrix, and where protons
are fewer than about 1e-10 of the hydrogen their number, and with it the excited levels, is lost to rounding (up to 9% at
3500 K, in levels that hold next to nothing); `populate` follows the Saha equation.

## Convergence with `Corrected()`

The LTE models with the iron lines (the B star's Fe III to V, and the made-up Fe III) diverge from the grey model, which
`Tlusty208()` does not. From a saved LTE model they converge. The made-up Fe III also converges from the grey model with
the temperature corrections of Unsöld and Lucy (`nlucy = 2`); the B star has not been tried with them.

In the Rybicki scheme with molecules, and with an opacity table, the exact temperature derivatives overshoot from the grey
model, and the iterations diverge. `Corrected()` therefore keeps TLUSTY's divisor for such models. It sets only the
matrix of an iteration, not the model that the iterations converge to.

Out of LTE with molecules, TLUSTY takes the temperature derivative of the emissivity from the Planck function, as in LTE
(`OPACTR`). With the derivative of the displaced populations the iterations diverge, or with an opacity table converge in
30 iterations in place of 8, so `Corrected()` keeps the Planck function too.

With the CODATA constants the Rybicki scheme of the 5000 K model with molecules does not reach a relative change of
1e-3: the change stays a little above it, at the depth where the temperature jumps. With TLUSTY's constants it
converges in 14 iterations.

## Cool models without convection

A radiative model of a cool star jumps in temperature by a factor of 4 within a few depth points, where hydrogen starts
to ionize. Its place depends on the model that the iterations start from, with or without molecules and in both
behaviours. With `Corrected()` the 3500 K models from the grey model and from TLUSTY's converged one differ by 0.2% in
the upper layers and by a factor of up to 1.6 in the jump, and each carries the flux of the star to 0.3%. Such layers are unstable to convection, with which and with molecules the Rybicki scheme
diverges, here as in TLUSTY.

## Cool models in a spectrum

Without `molecules = true`, the lines of a spectrum of a model cooler than 3000 K fail: the partition functions of Fe IV to
IX do not reach there.

## Not yet ported

| Part | Missing |
| :--- | :--- |
| Model atoms | He II levels above 15 in gas above 10⁵ K, where TLUSTY's formula for the collisional ionization is the logarithm of a negative number (an error here, NaN there) |
| Equation of state | the original molecule table (`moltab = 0`), elements above zinc, the Opacity Project fractions |
| Cross-sections | the Opacity Project fits of `ibf` 9 (they need the file `RBF.DAT`), the inner-shell cross-sections (`InnerShell`, `ibf` 15); evaluating one of these, or a user-defined or unknown switch, throws |
| Opacity tables | their use outside the Rybicki scheme and complete linearization with a held structure (no lambda iterations, and beside explicit levels no LTE-grey model), Rayleigh scattering from a table (`ifrayl < 0`), tables whose densities depend on the temperature, tables in binary form, reading every n-th temperature, density or frequency, and taking `IFMOL` and `TMOLIM` from the table as TLUSTY does (`molecules` is as the input or the call has it) |
| Frequency grid | lines with opacity distribution functions in the grids of other than opacity sampling (mode 3 or 4: without sampling they have no points, as in TLUSTY), opacity sampling with a table, lines with Compton scattering |
| Line profiles | the Xenomorph tables (`ihxenb`), user profiles, the quasi-molecular satellites of Hα and the temperature-dependent ones of Lyα, `IGCOMB` with Koester's tables, the approximate Stark profile of a line to no higher principal quantum number (an error here; between equal ones 3.02 writes NaN), partial redistribution, the selection of lines by their strength (`LINSEL`) and more than one line per grid point (`sampling = :dense`) in opacity sampling; the iron lines of opacity sampling at other depths than the default three (`jidn`) and their occupation probabilities with `iwsup` 3 |
| LTE-grey model | the iron lines of opacity sampling in its Rosseland mean (TLUSTY computes their cross-sections before there is a model), the given mass scale (`idgrey = 3`), external irradiation |
| Molecules | in complete linearization that solves for the structure and the lambda iterations (TLUSTY's complete linearization diverges with them) and in disks; the hydrogen and helium of elements without explicit levels in the opacity of the iterations of models without molecules |
| Radiative transfer | other formal solvers, external irradiation, disks without symmetry about the central plane |
| Accretion disks | the corrections of the heights with `hydrocorr = true`, relativistic disks (`mstar < 0`), `αvisc ≤ 0`, convection, external irradiation; in the grey model the other depth scales (`depthmode` other than `:rosseland`), `dmfix = :surface`, `dm1 ≤ 0`, `nnewd`, `nconv < 0` and the opacity of lines |
| Collisional rates | the special formulas of the collision codes below -2, and of any negative code for an ionization, the ionization codes 4 and 5, charge transfer (codes of 10 and more), tabulated rates and dielectronic recombination, the hydrogen options `hcollisions` = 1 and 2 |
| Rates and statistical equilibrium | the other choices of reference level (`refmode`) |
| Linearized equations | the tridiagonal operator, the derivatives of the Saha ratios of levels in LTE (only with a held structure), levels that follow another |
| Rybicki scheme | the extended scheme (`ifryb` 2 and 3), microturbulence, the iron lines of opacity sampling, convection with `icentr ≠ 0`, the refinement of the convective layers (`conref`, `iconre > 0`), which 3.02 makes in its first iteration and so in a model of `NITER = 0` (up to 0.14% in the temperature of a convective white dwarf), disks, an external flux or irradiation, the other lower boundaries and the splines of `isplin`, the iterations of the lambda operator that `RYBENE` adds (`REIT`, `REDT`, which vanish in the LTE case tried), and `converge(Rybicki(), spec)` from the grey model (it takes the model to start from) |
| Frequency sums | linearizing further frequencies of strong lines where the radiative force is large (`RADPRE` with a negative `xgrad` other than -1 and -2) |
| Iterations | the acceleration of the lambda iterations in complete linearization (`iacpp`, which the default of two lambda iterations does not reach), and repeated acceleration (`iacdp`) |
| Temperature correction (`nlucy`) | the hydrostatic correction of the densities (`ihecor`), the transitions left out of the heating (`fort.2`), disks, molecules |
| Spectrum synthesis | the single-precision constants with which the wavelengths of a spectrum of SYNSPEC 2.01 come out 1e-4 Å long at 1600 Å; everything but the spectrum of a star from a model with populations, with its continuum, the lines of hydrogen and He II, and metal lines: the special profiles of He I lines and of the He II lines of the list, the satellites of the Lyman and Balmer lines and the Lyα wing with helium, the Stark tables of Gomez and, for hydrogen, of Schoening and Butler, the lines of hydrogen beyond 50 µm that have a list of their own, in non-LTE the levels given by the list, the matching of superlevels by their parity and the special profiles and escape probabilities of non-LTE lines, lines of the elements above zinc, the partition functions that Synspec has for the highest ions of carbon, nitrogen and oxygen, binary molecular line lists, disks, models without populations other than Kurucz's, spectra at air wavelengths and angle-dependent intensities |
