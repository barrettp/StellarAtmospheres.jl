# Bugs and limitations

Bugs of this package belong in its [issue tracker](https://github.com/barrettp/StellarAtmospheres.jl/issues). This page
lists what is known about the program that it ports, and what the port does not do yet.

## Slips of TLUSTY

Each row is something that TLUSTY 208 does, and what the code does by default (`Corrected()`). `Tlusty208()` reproduces
the program; see [Design](design.md).

| `Tlusty208()` | `Corrected()` |
| :--- | :--- |
| Sc II has the partition-function table of Ca III | its own table (at 5000 K: 23 instead of 1) |
| the temperature derivative of an Irwin partition function is zero, because `PARTF` tests `dut`, which it has just set to zero, in place of `du0`. It enters the linearization, not the converged model | from d ln U / d ln T of the table |
| cross-sections, scattering and molecular opacities and the 4π/c of the heights of a disk (`PZEVLD`) are rounded to single precision | double precision |
| the middle Simpson weight of the frequency grid uses the single-precision `4./3.` | double precision |
| a merged superline has its first point twice and its ends at its limits, because `0.99999999` is a single-precision literal (`sample`) | just inside its limits |
| on a frequency grid without edges or lines (`ntail ≤ 0`), Simpson's correction of the weights goes over the grid twice and one point past its end | once |
| the lower pressure point of the convective derivatives is displaced by `dift` | by `difp` |
| the tabulated profiles of hydrogen are interpolated in temperature and electron density with a three-point formula of which two points are set (`INTHYD`), which interpolates the logarithm of the profile divided by the temperature, or density, in place of the logarithm: in a white dwarf of 20000 K the cross-sections of the Lyman and Balmer lines are off by about 1%, and by up to 5.5% | linear in the logarithm of the profile. The third point is what the compiler leaves in it: zero in the build that the tests compare with |
| a tabulated profile of a line that does not vary with depth is empty (`PROFIL` has none) | computed at every depth |
| beyond the frequencies of an opacity table, the logarithm of its opacity is put to zero in place of the opacity, which leaves 1 cm²/g (`TABINT`) | no opacity |
| in a model with an opacity table, He I and H₂ have no Rayleigh scattering: it is computed from a variable that is never set (`RAYLEIGH`), which is about 1% of that by hydrogen for He I, and for H₂ up to 3 times it in a gas of 3200 K and 5e17 particles per cm³ | included |
| a continuum without a threshold takes the cross-section of the one before it, scaled for the charge again | unscaled |
| the hydrogen pseudo-continuum decays from the third level, to an edge read with the wrong index | above the third level, to its own edge |
| the linearized equations (`integrate`, `differentiate`) have a Klein-Nishina correction of the electron scattering, which the formal solutions of the lambda iterations and the sums of the iterations that reuse a matrix (`converge`) do not | Thomson scattering in all |
| the hydrostatic equilibrium at the surface leaves out how the radiative force changes with the density (`linearize`), because `BHE` never sets two of its switches | included |
| the test for negligible mean intensities (`radzer`) takes the k-th frequency of the whole grid for the k-th linearized one | the frequency of that point |
| from the 19th iteration on, one that follows an extrapolation reuses the matrix (`converge`) | every such iteration is complete |
| the collisional ionization of the merged level of H I has Boltzmann factors of 1, computed with `EH/(1/kT)` (`collide`) | with `EH/kT`: a few percent less |
| collisional excitation into that level also counts as ionization of the lower level | counted once: ionization of the levels below is smaller, for n = 8 by a factor of 50 |
| the collisional rate into an averaged n = 2 level of He I is the ground state's, whatever the lower level | from the lower level |
| the excitation of an ion of a heavier element to the levels above the explicit ones, counted as ionization, binds those levels as in a neutral atom (`COLIS`, `collide`) | by the square of the ion's charge: in a converged Mg II model populations change by up to 1.7%, and in a Si II-IV model the temperature by up to 1.6% and some populations fourfold |
| a line of a heavier element with collision code 0 gets no upward rate, and a downward rate left over from the transition before it; none of the light-element data files of the B-star test has one | Van Regemorter's formula with ḡ = 0.25; `Tlusty208()` throws |
| where a line has been dropped, Simpson's correction of the quadrature weights carries on through its points (`LINSEL`): 6×10⁻⁵ in the temperature of one iteration of a model with Mg II lines | it ends at them |
| the derivatives of the rates upward out of a continuum leave out the occupation probability of the upper level (`linearize` in non-LTE) | they keep it, as the rate matrix does |
| the approximate Stark profile of a He II line with a narrow Doppler core takes the crossover to its wings from whatever was computed before it (`DIVSTR`, `tabulate`): up to 60 per cent in a few profiles, 2 per cent in the mean intensity | its own crossover |
| the profiles of the lines are computed once, from the model that the iterations start with (`converge`): recomputing them changes the converged `hhe35nl` model by up to 0.5% in temperature and densities and 33% in some populations | from every model |
| the van der Waals width of a Voigt line takes the number of the atom among the explicit ones for its atomic number | the atomic number |
| the opacity distribution functions of the merged superlines of hydrogen are stored with an index that is never set (`ODFHYD`, `tabulate`), so these lines neither absorb nor emit: with the index corrected, TLUSTY's converged `hhe35nl` model is 516 K (1.6%) hotter at the surface, a difference that falls to 0.1% at a column mass of 0.06 g cm⁻² | stored |
| for a disk, the largest line frequency (`frlmax`) is set, and the H₂⁺ and other molecular opacities of hot stars are kept, as if its effective temperature were 0, which it is until `INPDIS` has run; lines above 3.288×10¹⁵ Hz, such as the Lyman lines of He II, are left out | set from the disk's temperature, which makes the midplane of the converged `d1nl` model 0.7% hotter |
| the hydrostatic equilibrium leaves out how the turbulent pressure changes with the density, in the equation between two depths and, at the surface, in the radiative force (`BHE` never sets its switches `GN` and `GP`): the first iteration of a model with `ξ = 2` km/s differs by 1.7e-4 in temperature and 6.6e-4 in density | included |
| the excess of the convective gradient over that of the elements is the difference of two nearly equal numbers (`CONVEC`), which is round-off, or zero, where the elements carry nearly all the flux (a flux error of order 1e-4 in a few layers of a model with turbulent pressure) | the stable form of the same root |
| the collision strength of two superlevels of an iron ion takes the lines of the pair (even, odd) only where the even one comes first, in the order of their energies; where an odd superlevel is the lower, only the strength from all the levels counts (`INKUL`, `LEVCD`): 233 of the 1225 pairs of Fe III in the B-star test | the lines count in both orders |
| on the grid of opacity sampling, the first point is linearized for a continuum whose linearized points reach point 100 or begin at 0, because `INIFRC` counts from a point that it has not set (`takes`) | not linearized |
| the grey disk model divides the surface Eddington factor
 by 0.57753 where the other terms have 0.57735 for 1/√3 | 1/√3 in all |
| the grey disk model corrects its temperatures although `Tdisk` gives them, and ends in not-a-numbers | isothermal |
| the linearized height equation of a disk has no derivatives with respect to the densities, because `BHED` never sets two of its switches (`linearize`) | included |
| in the first iteration the surface row of a disk has no derivative with respect to the height, because `BHED` sets the place of that column after the row | included |
| the viscosity of a disk takes the law (`zeta0` or `zeta1`) of the depth, evaluated halfway to the depth above (`VISINI`) | the law of that halfway point |
| where the surface of a disk is at or below the height of its radiative force, `BHED` takes the value of the column function for its derivative | the derivative, -1 |
| heights of a disk that do not increase upwards are replaced from the first such depth, counted from the central plane, up to the last one before the second, or to the surface if there is no second (`PZEVLD`) | up to the first |
| the temperature derivatives of the opacities of the Rybicki scheme (`OPACTR`) are divided by the temperature of the deepest depth point, which the displacement loop leaves in `T`, at every depth | by the temperature of the depth, except with molecules or an opacity table (see below) |
| in the iterations that keep the matrix of an earlier one, the surface of a disk ignores the height of its radiative force: `RHSGEN` uses a variable that it never sets (`linearize` with `reused`) | the height of the force, as in the other iterations |
| the net cooling of the other iterations leaves only electron scattering out of the extinction, so that Rayleigh scattering counts as absorption (`ALIFR1`) | all scattering left out, as in the rest of TLUSTY: 2×10⁻⁶ in the `hhe35nl` model |
| for a disk, the radiative force of lines is measured against a gravity that is not set before the first linearization and afterwards is that between the two deepest points (`RADPRE`), which leaves out more lines | the gravity at each depth |
| the points of lines left out of the radiative force (`RADPRE`), the mean intensities that Ng's extrapolation takes (`RESOLV`) and the shares of the levels in an extrapolated level group (`INILAM`) come from the populations that the last Λ iteration started from (`converge`) | from the populations it ended with |
| in an atom with lumped levels, a level group that is left out of the rate equations but still holds atoms is not pinned to them (`RATMAT`): its linearized equation is nearly singular, and the first iteration of a carbon model at 20000 K changes such a group by a factor of 257000 before the change is limited | pinned to its population |
| a line with inverted populations has a negative opacity until the 100th iteration (`itlas`, after which `LASER` drops the line). Where the total opacity of a depth then comes close to zero, the source function there is meaningless and the iterations jump (`OPACFD`, `OPACF1`) | it neither absorbs nor amplifies, and keeps its spontaneous emission |
| the charge balance of the molecular equilibrium leaves out the positive molecular ions, which it sums and does not use, and counts a doubly ionized atom as one charge (`RUSSEL`): 7×10⁻⁵ in the electron density at 3500 K | both counted |
| the Irwin table's VO has the partition function of CrO, the row below its own (`MPARTF`): three times too large at 3000 K. Synspec takes the right row | its own row |
| Synspec adds the positive molecular ions to the electron balance of its molecular equilibrium without the electron pressure that the others have (`RUSSEL`): 0.2% in the electron density at the surface of the 3500 K model | with it |
| Synspec takes all particles but the electrons, over those of all elements per hydrogen nucleus, for the hydrogen atoms of the absorption induced by H₂-H and H-He collisions | the neutral atoms |
| above 2500 K, Synspec takes the absorption induced by H₂-H collisions at the highest temperature of its table | zero, as in the structure |
| Synspec sets the strength of the weakest line that it keeps from a continuum without the tables of detailed cross-sections, the free-free absorption of He⁻ and the collision-induced absorption with helium, which it has not read or set by then | from the whole continuum |
| Synspec takes the detailed cross-sections of its tables (`PHTX`) linearly in frequency and cross-section, and as those of levels in equilibrium, which emit their absorption times the Planck function, also in a non-LTE model | interpolated as in TLUSTY, and emitting by the populations |
| Synspec ends a pseudo-continuum of H I or He II at the limit of the level three higher, or two higher from the eighth level on, which it finds by its place among all the levels: every level of He II counts as one | the eighth by its quantum number |
| Synspec leaves out the outermost depth of a Kurucz model, as the format with which `INKUR` reads it skips one line too many | every depth |
| `rotin` leaves the value of the spectrum at its two ends, unless at the far end another point lies within the reach of the kernel | these points are convolved like the others |
| where a kernel that widens with wavelength reaches past the end of the spectrum, `rotin` reads beyond its arrays | not reproduced, also with `Tlusty208()`: the value at the end |
| where the line list ends within the window, Synspec starts its spectrum at the first line that it keeps and ends it just short of the last but one | not reproduced, also with `Tlusty208()`: the whole window |
| Synspec chooses the lines of a list by their wavelength in it, in air beyond 2000 Å, against the limits of the spectrum in vacuum, so that lines near one end of the window are left out and others beyond the other taken | not reproduced, also with `Tlusty208()`: by the vacuum wavelength |
| the doubly ionized atoms are not among the particles and nuclei of the molecular equilibrium: `MOLEQ` computes them and nothing reads them (`ANION2`), though they are most of some elements at 8000 K (`associate`) | counted |
| the entropy of the molecular equilibrium multiplies d ln u / d ln T of each species by k T² (`MOLEQ`) | d ln u / d ln T |
| the electron takes the mass of uranium in the partition function from which molecules without Irwin data take theirs (`MOLEQ`), which changes their entropy | the mass of the electron |
| the molecular equilibrium takes the abundances of its first call, and the helium of the first depth, for every depth | those of the depth |
| the CH opacity is always zero: `SBFCH` assigns the cross section to a variable of another name | the cross section |
| the OH opacity is the cross section times the partition function of OH times the number of OH molecules (`SBFOH`, `OPADD`): the function is that of ATLAS9, which has the number of molecules over the partition function. The opacity is some hundred to some thousand times too large | the cross section times the number of molecules, for CH too |
| the H₂⁻ free-free absorption below 3505 Å reads past the end of its table (`h2minus`), up to a thousand times the absorption at the edge | zero outside the table |
| above 2500 K the H₂-H collision-induced absorption returns without setting its result (`cia_h2h`), so that the H₂-He absorption is added again | zero |
| above the highest temperature and wavenumber of a collision-induced absorption table the value is read from past its end (the `cia_` routines) | negligible |
| the hydrogen and helium of an element without explicit levels are all its nuclei, ionized ones too, in the sources of their atoms (`OPADD`, without molecules) | the neutral atoms |
| the LTE-grey model with molecules takes the mean mass and the abundances at a point of its depth grid from the point of the same number of its integration grid (`LTEGR`): 4% in the electron density at 3500 K | the equilibrium at the temperature and density of the point |
| with convection the LTE-grey model leaves the total particle density unset, and the model file has zeros (`LTEGR`) | set |
| the LTE-grey model of a star takes its Rosseland mean over the continuum points only (`MEANOP`), with the weights of the whole grid, so that the integral has gaps where lines have points: 20% in the column mass of a white dwarf of 20000 K | the mean over all points |
| the iterations of complete linearization with a matrix of their own add the Rayleigh scattering of an opacity table to the scattering and not to the extinction (`OPACFD`), so their transfer equations do not have the source function of the formal solutions | in neither |
| the table of solar abundances has 9.99 for actinium, a lost minus sign, which would give it a third of all the heavy elements; Synspec's table has -9.99 | -9.99, as Synspec has |
| Synspec takes the Rayleigh cross-section of hydrogen times all the hydrogen nuclei, protons too; in an O star this is 70% of the Thomson scattering at 1400 Å, and lowers the continuum there by 15% | times the neutral hydrogen |
| Synspec takes the Doppler width of every line, to choose the lines of a spectrum, at the wavelength where the spectrum starts | at the wavelength of the line |
| Synspec's partition functions of carbon, nitrogen and oxygen from the sixth stage on are far too large where the density is low, up to 1e8 for O VI in place of 2, and the ionization then puts most of the element there: `PARTF` reads its table `INDEX0(5,30)` past the first bound and takes those of the elements that follow, for C VI that of N I, for O VI that of F I and for the bare C VII that of N II | not reproduced, also with `Tlusty208()`: the lines of these three elements differ from Synspec's |
| Synspec looks for the point of an interval nearest to the center of a line by every second point after the first step, and counts the reach of the line from there | not used: each line is counted by its distance in wavelength |
| in placing the points of a spectrum, `INISET` takes a wavelength step from a frequency, so whether a point is beyond the reach of the lines is judged at the start of each stretch between two lines | points between all line centers |
| Synspec takes the wavelength of a point from its frequency with a speed of light in single precision, 3.5e-8 too long: 4e-5 Å at Lyα, which changes the flux near the core of a narrow line by 0.1% | the wavelength of the point |
| Synspec takes 1/i² and 1/j² in single precision for the center of a He II line that has a table (`HE2LIN`) | in double precision |
| Synspec leaves the table of the He II line 3 → 5 unused, by a test of `j > 5` | used |
| `STARKIR` takes the impact broadening of the far wings of the higher series from a variable that it never sets | set |
| above the highest temperature of a He II table Synspec keeps the measure of the Doppler width of the point it computed before (`INTHE2`) | that of the depth |
| Synspec takes the last explicit level of hydrogen from local thermodynamic equilibrium with the protons, whether or not it is a merged level (`HYDLIN`) | the population of the model, unless the level is merged |
| Synspec moves the start of a spectrum up to the first line of the list, less four Doppler widths, if that is beyond the wavelength asked for, and so leaves out what the hydrogen lines do there | not reproduced, also with `Tlusty208()`: the spectrum begins where asked |
| `STATE` of Synspec has 2.145e4 in the principal quantum number of the last bound level, where TLUSTY has 2.154e4 | 2.154e4, as TLUSTY has |
| with molecules, the grey model of the Rybicki scheme and its iterations, and complete linearization with a held structure, keep the mean mass of the atoms: without particle conservation (`INPC = 0`) `MOLEQ` puts the old value back, though the electron density and the abundances stay those of the molecules. At 3500 K the densities of the upper layers are low by up to 45% | the mean mass of the gas with its molecules |
| the Rybicki scheme takes the molecules for its derivatives at the displaced temperature and leaves them there (`OPACTR`), so that the radiative equilibrium and the radiation field are those of molecules 1% hotter: at 3500 K the model carries 1.7% too much flux in the upper layers | the molecules of the temperature of the depth |
| the Rybicki scheme solves for the temperature corrections without scaling the rows of its matrix (`LINEQS`), which differ by some 20 orders of magnitude: in the first iteration of the H-He model out of LTE those of the outer 14 depths are round-off, up to 9 times the temperature, in place of -5% | not reproduced, also with `Tlusty208()`: rows and columns are scaled |
| out of LTE, the Rybicki scheme starts an iteration with radiative rates from the opacities of the model before the last correction, with the Boltzmann factors of the new temperatures (`INILAM` calls `RATES1` without `OPAINI`): after one iteration of the H-He model the densities differ by 2% and some populations by a factor of up to 3.5 | not reproduced, also with `Tlusty208()`: the opacities of the model |
| out of LTE, the Rybicki scheme takes the collisional rates of an iteration from the model before its first hydrostatic step (`COLRAT`, which `INILAM` sets), through the lambda iterations and the closing `RYBHEQ`: after one iteration of the H-He model densities differ by 1% and populations by 10%, after three temperatures by 8% | not reproduced, also with `Tlusty208()`: those of the current model. With TLUSTY's choice the 10000 K white dwarf takes 74 iterations in place of 50, and does not converge without molecules |
| the temperature correction of Unsöld and Lucy (`LUCY`, `itlucy`) sets no optical depth scale of its own, so every frequency is solved on that of the last one whose opacities were computed: in the H-He models the surface goes from 28,000 to 43,000 K in LTE and from 26,000 to 212,000 K out of LTE, further iterations reach 960,000 K, and the model with lines stops in an error | each frequency on its own |
| the same correction leaves Rayleigh scattering out of the extinction, though not out of the scattering (`OPACFL`) | in both |
| it integrates the error of the flux over the interval below each depth point, for fluxes of the interval above | over the interval above |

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
| Opacity tables | their use outside the Rybicki scheme and complete linearization with a held structure (no lambda iterations, and beside explicit levels no LTE-grey model), Rayleigh scattering from a table (`ifrayl < 0`), tables whose densities depend on the temperature, tables in binary form, and reading every n-th temperature, density or frequency |
| Frequency grid | lines with opacity distribution functions in the grids of other than opacity sampling (mode 3 or 4: without sampling they have no points, as in TLUSTY), opacity sampling with a table, lines with Compton scattering |
| Line profiles | the Xenomorph tables (`ihxenb`), user profiles, quasi-molecular satellites, partial redistribution, the selection of lines by their strength (`LINSEL`) and more than one line per grid point (`sampling = :dense`) in opacity sampling; the iron lines of opacity sampling at other depths than the default three (`jidn`) and their occupation probabilities with `iwsup` 3 |
| LTE-grey model | the opacity of lines in its Rosseland mean (TLUSTY computes their profiles for it and, by a slip, adds no opacity), the given mass scale (`idgrey = 3`), external irradiation |
| Molecules | in complete linearization that solves for the structure and the lambda iterations (TLUSTY's complete linearization diverges with them) and in disks; the hydrogen and helium of elements without explicit levels in the opacity of the iterations of models without molecules |
| Radiative transfer | other formal solvers, external irradiation, disks without symmetry about the central plane |
| Accretion disks | the corrections of the heights with `hydrocorr = true`, relativistic disks (`mstar < 0`), `αvisc ≤ 0`, convection, external irradiation; in the grey model the other depth scales (`depthmode` other than `:rosseland`), `dmfix = :surface`, `dm1 ≤ 0`, `nnewd`, `nconv < 0` and the opacity of lines |
| Collisional rates | the special formulas of the collision codes below -2, and of any negative code for an ionization, the ionization codes 4 and 5, charge transfer (codes of 10 and more), tabulated rates and dielectronic recombination, the hydrogen options `hcollisions` = 1 and 2 |
| Rates and statistical equilibrium | the other choices of reference level (`refmode`) |
| Linearized equations | the tridiagonal operator, the derivatives of the Saha ratios of levels in LTE (only with a held structure), levels that follow another |
| Rybicki scheme | the extended scheme (`ifryb` 2 and 3), microturbulence, the iron lines of opacity sampling, convection with `icentr ≠ 0`, the refinement of the convective layers (`conref`, `iconre > 0`), disks, an external flux or irradiation, the other lower boundaries and the splines of `isplin`, the iterations of the lambda operator that `RYBENE` adds (`REIT`, `REDT`, which vanish in the LTE case tried), and `converge(Rybicki(), spec)` from the grey model (it takes the model to start from) |
| Frequency sums | linearizing further frequencies of strong lines where the radiative force is large (`RADPRE` with a negative `xgrad` other than -1 and -2) |
| Iterations | the acceleration of the lambda iterations in complete linearization (`iacpp`, which the default of two lambda iterations does not reach), and repeated acceleration (`iacdp`) |
| Temperature correction (`nlucy`) | the hydrostatic correction of the densities (`ihecor`), the transitions left out of the heating (`fort.2`), disks, molecules |
| Spectrum synthesis | everything but the spectrum of a star from a model with populations, with its continuum, the lines of hydrogen and He II, and metal lines: the special profiles of He I lines and of the He II lines of the list, the satellites of the Lyman and Balmer lines and the Lyα wing with helium, the Stark tables of Gomez and, for hydrogen, of Schoening and Butler, the lines of hydrogen beyond 50 µm that have a list of their own, in non-LTE the levels given by the list, the matching of superlevels by their parity and the special profiles and escape probabilities of non-LTE lines, lines of the elements above zinc, the partition functions that Synspec has for the highest ions of carbon, nitrogen and oxygen, binary molecular line lists, disks, models without populations other than Kurucz's, spectra at air wavelengths and angle-dependent intensities |
