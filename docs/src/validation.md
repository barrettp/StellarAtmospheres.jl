# Validation

Each part is compared with TLUSTY 208 under `Tlusty208()` and `Constants(:tlusty)`. The figures are the largest relative
differences. The hhe case is a hydrogen-helium atmosphere with an effective temperature of 35000 K and log g = 4.

## Input, data and equation of state

| Part | Agreement |
| :--- | :--- |
| Model files | written byte for byte as TLUSTY writes them |
| Level populations in LTE | 1e-12 on the hhe case |
| Molecular equilibrium | 4e-12 in the 9604 calls of `MOLEQ` of the LTE white dwarf of TLUSTY's distribution (6000 to 9000 K) and in 450 of a model of 3500 K with 30 elements (2800 to 8600 K), in their order; with `Corrected()`, charge is conserved to 1e-6 and the abundances of the first 30 elements to 1e-5 |
| Continuum opacity | 2e-12 on the hhe case |
| Molecular opacities | 1e-10 for H₂ Rayleigh, H₂⁻, OH and the four collision-induced sources at 140 depths and frequencies of a model of 3500 K; CH against a driver of `SBFCH` with its slip put right |
| LTE-grey model with molecules | the seven digits of TLUSTY's model file (5e-6 in the electron density) at 3500 K with and without convection, with `Tlusty208()`; the excited levels where protons are more than 1e-10 of the hydrogen. 4e-7 at 6000 K without molecules and without levels of helium |
| H⁻ opacity | 2e-13 in the model of an 11500 K atmosphere |
| H₂⁺ opacity, with the cool equation of state | 1e-12 in models of a 7000 K atmosphere, radiative and convective |
| Photoionization cross-sections | 3e-14 with `SIGK` on 300000 calls |
| Collisional rates | 4e-13 on the hhe case |
| Collisional rates of heavier elements | 2e-15 for every formula, on a made-up atom, and on the Mg II, Si II-IV and C I-IV atoms of TLUSTY |

## Frequency grid and line profiles

The continuum grid of the hhe case reproduces TLUSTY's exactly, and the grid with lines, of 3146 points, its frequencies
to 1e-15 and its weights to 1e-12.

With the model that the non-LTE line iterations start from, the profiles, extinction, emissivity and mean intensities
agree to 1e-7, and the lines and weights selected are TLUSTY's, also with thresholds raised so that lines are dropped.
The superline profiles agree to 1e-4 with those of a TLUSTY whose index is corrected.

For opacity sampling (a silicon atom with its lines, 28420 points with TLUSTY's constants) the grid, the 1321 nodes, the
range and centre of every line and the linearized points are TLUSTY's, the frequencies to 1e-15 and the weights to
1e-11; the line profiles and the extinction, emissivity and scattering at ten depths agree to 1e-4.

The iron lines of a B star (the three ions of the `g2` model, 767,068, 81,215 and 5,073 lines selected at the first model, 7489
points in the grid, 273 of them continuum) have the lines, the sampled depths and the points of each pair of superlevels
of TLUSTY, the occupation probabilities of the superlevels to 4e-14 and the line parameters to 2e-7. The cross-sections are
TLUSTY's, which keeps them in single precision, to one unit of its last digit (8e-6 of their logarithms, 2e-7 in the
median). A made-up Fe III with 14 levels and 50 lines in 4 superlevels does the same in the tests. The routine `blanket`
of the survey takes 1.4 s in the full model.

## Opacity tables

For a table of TLUSTY's distribution (99,729 frequencies) on a grid of 30,000, the frequencies and weights are TLUSTY's
and the opacities at temperatures and densities in and beyond the table agree to 1e-14. A table of 50 of its frequencies
does the same in the tests. With the table, the electron density, the absorption, the scattering and the Rosseland and
Planck means of seven layers from 3200 to 30000 K, with molecules in the cooler five, agree to 1e-12. The LTE-grey model
of a star of 5500 K with a table agrees to 1e-13 without convection and to 3e-11 with it, with the excerpt of the table
and with all of it. The iterations of the Rybicki scheme that follow reach TLUSTY's model in as many iterations: to 5e-6
in temperature and column mass with molecules, with and without convection (5 and 14 iterations), where the largest
change of each iteration is TLUSTY's, and to 2e-5 without molecules and convection, next to the jump of the temperature.
After a first iteration alone the top depths can differ by 4e-4 in temperature: TLUSTY solves the system of the
corrections without scaling its rows, which loses figures.

With the table beside explicit levels, the test case `g55nryb` of TLUSTY (H⁻, H, Mg and Ca out of LTE, 112 levels,
40762 frequencies, with molecules and convection) converges in 8 iterations as in TLUSTY, to 8e-6 in temperature, 1e-4
in the densities and 2.4e-4 in the populations. A smaller case in the tests, with H⁻ and H alone and an excerpt of the
table, takes 9 iterations as TLUSTY and agrees to 6e-6 in temperature. With `Corrected()` the full case differs by 4e-3
in temperature at the surface, and the smaller one by 14%: its excerpt ends at 10 µm, beyond which TLUSTY takes an
opacity of 1 cm²/g.

With the structure held, the test case `g55nres` (the same atoms and table, `IFIXMO=1`) converges in 28 iterations as
TLUSTY does. The structure is that of the starting model, and all but one of the 1585 populations above 1e-10 of the
largest at their depth agree to 1e-3; the one is Ca III at the surface, by 1.1%. The largest changes of the first six
iterations are TLUSTY's to 3 figures; the paths differ from the seventh on, after its first extrapolation. In TLUSTY the
excited levels of hydrogen deep in the model keep an offset of 4e-4 through its complete iterations, which the port does
not have and whose cause is not known, and the extrapolation takes it up. A smaller case in the tests, with H⁻ and H alone
and the excerpt of the table, converges to the same populations within 6e-4, in 9 iterations in place of TLUSTY's 20.
With `Corrected()` the full case converges in 16 iterations and its populations differ from TLUSTY's by up to 10%.

## Spectrum synthesis

The continuum of the model `hhe35nl` between 1400 and 1410 Å agrees with Synspec 54 to 1.6e-6, which is the precision of
the file that Synspec writes. Each of the two transfer solvers, given Synspec's opacities, agrees with it to 1e-7 or
better. With `Corrected()` the flux is 16% to 17% higher, because Synspec lets the protons scatter as neutral hydrogen
does; it then agrees with TLUSTY's formal solution of the same model to 0.6%.

The reference is a build of Synspec without optimization: with `-O1` or `-O2`, gfortran's program writes NaN for the
spectrum with lines, from an overflow in its hydrogen lines.

Of the lines of `linelist.test` between 1390 and 1420 Å, `select` with `Tlusty208()` keeps the 1054 that Synspec keeps
for `hhe35nl`, in the same order, all but one line of gallium, which is above zinc. Their parameters agree to 6e-8, the
single precision in which Synspec keeps them, and the reach of their profiles to 1.3e-6, except for nitrogen (1e-4),
for whose highest ions Synspec has other partition functions.

The spectrum of that model with lines was compared with a build of Synspec, without the lines of carbon, nitrogen and
oxygen in the list. With `Tlusty208()` the 1199 wavelengths are Synspec's to 2e-15, the opacity of the lines of the list
at every depth agrees to 2e-6, which is the single precision of Synspec's line data, and the flux to 4e-6, which is the
precision of the file that Synspec writes. With those three elements in the list the flux differed by up to 0.14% (in a
comparison without hydrogen lines), since Synspec's partition functions of their highest ions are not those used here
(below).

The lines of hydrogen and He II were compared in three runs, at the frequencies of Synspec and at every depth, where
their opacity is above 1e-20 cm⁻¹:

| Run | Profiles | Opacity and emissivity | Flux |
| :--- | :--- | :--- | :--- |
| 1400–1410 Å | approximate, hydrogen | 1e-6 | 4e-6 |
| 1210–1220 Å, Lyα and He II | approximate | 1.3e-6 | 5e-6 |
| 6550–6575 Å, Hα and He II 4 → 6 | tables of Tremblay & Bergeron and of Schoening & Butler | 1e-5 | 4e-5 |

Far weaker than that the absorption and the stimulated emission of He II can cancel, and the relative differences are
up to 3%.

With molecules, the 3500 K model was compared between 5000 and 5010 Å in vacuum, with 518 lines of atoms up to zinc and
2585 of molecules, and `Tlusty208()` with TLUSTY's constants. The electron and mass densities of the equilibrium agree
to 3e-7 and the densities of the molecules to 3e-5. The 1087 wavelengths are Synspec's, the opacity of the lines of
molecules is within 4% of it wherever it matters (median 2e-7), that of the atoms within 1.1%, and the flux within 6e-5.
With records of nine fields, which have the broadening by H₂ and helium, the flux is within 2.4e-4. The tests keep
5000–5001 Å of it.

At the deepest points of that model, above 9000 K, the continuum at 5000 Å is up to 16% above Synspec's (at 13700 K),
with or without molecules. It does not show in the flux, and its cause is not known.

Lines in non-LTE were compared in a model of a B star (`BGA20000g400v2`, 20000 K) between 1400 and 1410 Å: the 659 lines
that take populations of levels are assigned to the levels of Synspec, and with `Tlusty208()` the flux at the 1319
wavelengths is Synspec's to 9e-6. In LTE it differs by up to a factor of 3.4.

The continuum of that model, with H, He and Mg II explicit, was compared in 17 windows of 6 Å from 925 to 15000 Å: with
`Tlusty208()` the flux agrees to 1.3e-5 or better. This rests on the pseudo-continua of H I and He II, which Synspec sets
itself; with those of the data files, as TLUSTY takes them, the flux differs by 2% at 1000 Å, 0.4% at 15000 Å and 1.2e-4
at 4480 Å. The absorption itself agrees to 3e-5 at every depth at 4478 Å. What remains is in the sources besides the
explicit levels, of which Synspec counts H⁻ also above 20000 K, where the port leaves it out as TLUSTY does.

For a Kurucz model of 9750 K between 1400 and 1410 Å, with molecules and 1482 lines, the flux agrees to 2e-5.

`broaden` was compared with `rotin`, from a copy that writes more digits, in nine runs. The flux agrees to 6e-7,
except at one point near the end of a spectrum of 50 Å, where `rotin` reads beyond its arrays.

## Models and radiation

| Part | Agreement |
| :--- | :--- |
| LTE-grey model | 1e-10, the limit set by differences in `exp` and `log` between the two languages |
| Convective LTE-grey model | about 3e-5 in the column mass and 1e-5 in the temperature |
| Radiation field | 1e-8 for the model that the LTE stage of the hhe case starts from |
| Disk: quantities of the annulus and frequency grid | 1e-10 on the disk case (`d1lt`) |
| LTE-grey disk model | 1e-10 in the model; all 11 passes of its temperature correction agree to 1e-8 |
| Linearized blocks of the first iteration of the disk case | 5e-7 of each column's size; the corrected variables to 2e-9 |

The cubic for the convective gradient is ill conditioned, and two gfortran builds of TLUSTY differ from each other by the
same amount. The accuracy of the radiation field is that of the method: the Feautrier system is ill conditioned at small
optical depths, and both programs differ from a high-precision solution by a few times 1e-9.

## Rates and linearized equations

| Part | Agreement |
| :--- | :--- |
| Rates and populations of two lambda iterations | 1e-7, the accuracy of the radiation field, both with the lines in detailed balance, from the LTE model, and with all 137 of them |
| Derivatives of the opacity, LTE | 6e-13 |
| Frequency sums, LTE | 3e-8 |
| Frequency sums, non-LTE continua | 5e-7 |
| Frequency sums with lines | 2e-7 in the rates, 1e-5 in the other sums |
| Linearized blocks of the first iteration, LTE | 2e-9 |
| Linearized blocks of the first iteration, non-LTE | agree, apart from elements and right-hand sides that are only rounding; the corrected variables to 3e-5 |
| Linearized blocks of the first iteration with lines, LTE | 2e-9; the corrected variables to 1e-6 |
| Linearized blocks of the first iteration with lines, non-LTE | 2e-7; the corrected variables to 1e-5 |

The linearized system is ill conditioned at small optical depths, so that in LTE the two solutions differ by up to 1e-5
of the variables, though each solves its own blocks to 5e-10.

## Converged models

The LTE run of the hhe case converges in 11 iterations as in TLUSTY, with the same largest changes to the three digits of
its log, and its model agrees with TLUSTY's in temperature and densities to 8e-7, the precision of the model file, and in
the populations to 2e-5.

The non-LTE run from TLUSTY's LTE model takes 20 iterations as in TLUSTY, with the same largest changes to the three
digits of its log. Its model agrees with TLUSTY's to 5e-6 in temperature and densities and 7e-5 in the populations. The
chain from the grey model, with its own LTE stage of 11 iterations, agrees as well. With a cutoff `popzero` that empties
levels, the first 30 iterations follow TLUSTY's.

With a microturbulence the H-He chain (`ξ = 10` km/s) takes 11, 20 and 29 iterations as TLUSTY, a disk (`ξ = 2` km/s) 10,
10 and 13, and silicon with its lines 28; the models agree to 4e-7 in temperature and densities and 5e-6 in the
populations. With opacity sampling the H-He chain takes 11, 30 and 28, and agrees to 4e-7 in temperature and densities
and 4e-6 in populations; silicon with its lines takes 29 iterations, with `ξ = 2` too, and agrees to 3e-6 in temperature
and densities and 2e-5 in the populations.

The Rybicki scheme (`converge(Rybicki(), …)`) on the LTE H-He model from the grey model, with `ifryb = 1` in TLUSTY,
reproduces the rows of the radiative equilibrium of TLUSTY's first iteration at the depths 1, 35 and 69 to 1e-4. The
iterations do not follow TLUSTY's: its first step changes the temperature by a factor of 12.5 at the surface, where the
grey start has no temperature structure, and its changes then fall in 20 iterations, while this code, which scales the
rows of the system before solving it, takes 4 iterations to a change of 3e-4 and 6 to 1e-6. The converged models agree
to 3e-4 in temperature and densities, which is the distance of TLUSTY's own model (it stops at a change of 5e-4) from the
solution that this code reaches at 1e-9 after 10 iterations. The run takes about 0.1 s once compiled (TLUSTY 0.4 s).

With the 137 lines of H and He in LTE, from the LTE model without lines and `chmax = 1e-5`, TLUSTY takes 13 iterations
and this code, with `Tlusty208()`, 12; the models agree to 3e-6 in temperature, 7e-6 in the densities and 1e-4 in the
populations. The first change is TLUSTY's and the second is within 2% of it; later ones differ more, as TLUSTY solves
the system unscaled. With `xgrad = 0.02`, which leaves every point of a line out of the radiative force and changes the
densities by 17%, they agree to 1e-5 in temperature and densities. With `Corrected()` the model differs by 3.5e-3 in
temperature and 5e-3 in the densities: it keeps the merged superlines of hydrogen, which have no opacity in TLUSTY
(1.5e-3 in temperature by themselves), and computes the profiles of each model where TLUSTY holds those of the first. On
4 threads and once compiled, the run takes about 2 s with `Tlusty208()` and 7 s with `Corrected()` (TLUSTY 6 s).

Out of LTE, TLUSTY's scheme (`ifryb` 1, 2 and 3) diverges on the H-He models of the continua and of the lines, even
from the models that its complete linearization converged, so these have not been compared. It converges on the white
dwarf of its distribution (below).

With convection (`hmix0 = 1`, H-He at 9000 K, where the convective flux is 0.3% of the total) the rows of TLUSTY's first
iteration agree to 1e-3 or better in the convective layers (diagonal and neighbouring elements, residual and flux), the
Rosseland opacities and total pressures to 1e-5, and the convective fluxes to 1e-5. The iterations of TLUSTY, which
takes 23 of them to a change of 2e-4, do not follow; the converged models agree to 5e-4 in temperature (3.6e-3 in the
electron density, which changes steeply with temperature in the ionization zone) when this code converges to 1e-5, in 11
iterations with `Corrected()`. At 7000 K TLUSTY itself fails with the Rybicki scheme and convection (a temperature falls
below 1000 K).

The tabulated profiles of hydrogen (`hydrogenprofile = :lemke` or `:tremblay`) reproduce 8874 cross-sections of an
instrumented run of TLUSTY to 1e-13 with `Tlusty208()`. On a white dwarf of pure hydrogen (20000 K, log g = 8, nine
levels) with the Rybicki scheme, from TLUSTY's grey model, the converged models agree to 3e-6 in temperature and 7e-6 in
the densities with the tables of Lemke, of Tremblay and with the approximate profiles, each in 11 iterations; the tables
change the densities by up to 0.25%. The LTE-grey model of this star agrees to 5e-7: TLUSTY takes its Rosseland mean
over the continuum points only and adds no opacity of lines. With `Corrected()` the mean is over all points, and the
column masses differ by 20%.

The white dwarf of TLUSTY's distribution (`tests/tlusty/cwd`: 10000 K, log g = 8, pure hydrogen, 16 levels, with
molecules, convection and the profiles of Tremblay) has been compared in LTE. Without the absorption of CH and OH the
LTE-grey model is TLUSTY's to 2e-9 as it leaves `LTEGR` (the model file differs by 4e-7 in column mass and temperature,
and by 1e-3 in the densities of the deepest points, which TLUSTY computes again before writing it); with them the
electron density at the surface differs by 1e-3 (see [Bugs and limitations](bugs.md)). The converged model
(`chmax = 1e-6`), from the grey model of this code, takes 14 iterations and agrees at equal column mass to 2e-5 in
temperature and mass density and 2e-4 in the electron density. With `Corrected()` it differs by 1.5% in temperature
and 18% in the electron density, because TLUSTY keeps the line profiles of the grey model: started four times again
from its own result, TLUSTY comes to within 0.08% in temperature and 0.7% in the electron density of the corrected
model.

Its non-LTE model (`t100g80n`) takes the Rybicki scheme from the converged LTE model, with 8 Λ iterations in each
iteration. NLTE changes the temperature at the surface by 21%. To a change of 1e-6, TLUSTY takes 62 iterations and
this code, with `Tlusty208()`, 54. Without the absorption of CH and OH the models, converged to 1e-8, agree to 8e-6 in
temperature, 9e-5 in the electron density and 2e-4 in the densities and populations; with them they differ at the
surface by 3e-4 in temperature and 2e-3 in the electron density. With `Corrected()` the model differs from TLUSTY's
by 0.8% in temperature and 7% in the electron density, because TLUSTY keeps the line profiles of the model that it
starts from: started five times again from its own result, TLUSTY comes to within 0.08% in temperature and 0.7% in the
electron density of the corrected model. On 4 threads and once compiled, the run with `Tlusty208()` takes about 40 s
and allocates 12 GiB, nearly all of it in the opacities and formal solutions of the Λ iterations (TLUSTY 160 s).

With molecules (30 elements, `molecules = true`), from the grey model with `Tlusty208()`: at 3500 K TLUSTY takes 21 iterations and
this code 21, at 5000 K 25 and 24; the models agree to 2e-5 in temperature, 3e-5 in the mass density and 2e-4 in the
electron density. With convection both diverge, with the same changes in the first three iterations. TLUSTY's complete
linearization diverges with molecules at both temperatures. With `Corrected()` the model of 3500 K carries the flux of
the star to 0.3% and differs from TLUSTY's by up to 0.5% in the temperature of the upper 30 depths, and by up to 80% in
their density, which has the mean mass of the molecules.

The LTE model of the B star with the sampled lines of iron (`sampling = :opacity`) takes 21 iterations as TLUSTY, with the same
change at each, among them the rises after the cross-sections are made again (TLUSTY does this after iterations 7, 11 and
15 if the temperature changed by more than `Δmaxtemp` since the last time), and agrees to 4e-7 in temperature, densities
and mass, and 3e-6 in the populations. The made-up Fe III takes 23 iterations and agrees to 4e-7.

Out of LTE, the continuum stage of the B star (`g2nc`: 24 iterations, with the cross-sections of iron made again after the
7th, 11th and 15th) has the same change at every iteration as TLUSTY, with 8e-7 in temperature and densities and 8e-6 in
the populations at the end, in 55 s (TLUSTY takes 72 s). The collision strengths of all 2989 pairs of superlevels agree to
5e-15, the collision rates of all 3379 transitions to 1e-13 and the radiative rates of the first iteration to 7e-6. The
made-up Fe III takes 27 iterations out of LTE and agrees to 5e-7. With the `Corrected` behaviour, which makes the
profiles of the other lines for each model but holds the cross-sections of iron, as TLUSTY does, the toy takes 19
iterations and differs from TLUSTY by 6e-3 in temperature. The cross-sections made for each model do not converge out of
LTE: the selection of the lines follows the populations of the iron ions, and the iterations stall at changes of 0.5.
The LTE chain of the B star with the `Corrected` behaviour takes 16 iterations and differs from TLUSTY by 3e-3 in temperature.

The full B star of the TLUSTY distribution (`tests/tlusty/bstar`: H, He, C, N, O, Ne, Mg, Al, Si, S and Fe II to V, 1127
levels, 123396 frequencies, the lines out of detailed balance with opacity sampling, `ξ = 2` km/s), from the model that
comes with it, takes 24 iterations as TLUSTY, with the same change at each, and agrees to 1.4e-6 in temperature and
densities and 1.6e-7 in the median population. 14 of the levels differ by more than 1e-4, by 0.2% at most, and the worst of
them hold less than 5e-8 of their ion. Without iterations (`niter = 0`, as the distribution runs it) the temperature and
densities are those of the result that it ships, and the populations of the levels that hold more than a hundredth of their
element agree to 4e-3, where a gfortran build of TLUSTY differs from that result by 5e-3. The tests run it at `niter = 0` if
`TLUSTY_FULL` and `TLUSTY_DATA` are set.

With `Corrected()` the B star converges in 20 iterations and differs from TLUSTY by at most 2.3e-3 in temperature and
densities, 2e-4 in the median, and by up to 12% in the high levels of H I. In its outer layers H I has more atoms per state
in the level 6 than in the level 5, among others, so that their lines have a negative opacity, which `Corrected()` does not
count (see [Bugs and limitations](bugs.md)). With that opacity counted the iterations jump from time to time, and the model
just before one of the jumps differs from the converged one by 1e-3 in temperature and 6e-3 in the populations that hold
more than a hundredth of their element, which bounds what the rule changes.

With Fe III to V at 20000 K (the superlevels with pre-calculated cross-sections, 175 levels), the LTE stage takes 19
iterations as TLUSTY, with the same largest changes to three digits, and its model agrees to 5e-7 in temperature, densities
and populations. The cross-sections agree with TLUSTY's to 2e-7, its single precision, and the Rosseland opacity to 3e-9.

The run with all 137 lines takes 28 iterations
 as in TLUSTY, with the same largest changes to the three digits of its
log. From the specification alone, `converge` runs the three stages in 11, 20 and 28 iterations, and the model with
lines agrees with TLUSTY's to 6e-6 in temperature and densities and 1e-4 in the populations.

With one heavier element beside hydrogen and helium (35000 K, log g = 4), the three stages take TLUSTY's numbers of
iterations: 11, 20 and 28 with Mg II, and 14, 20 and 28 with Si II-IV. With C I-IV at 20000 K they take 21, 23 and 30,
and with C, Mg II and Si together 19, 23 and 30. The models agree with TLUSTY's to 7e-7 in temperature and densities
and 6e-6 in the populations, except in the line stages at 20000 K, which do not converge in 30 iterations in either
program: with the three elements they still agree to 7e-7 in temperature and densities and 2e-5 in the populations,
with carbon alone to 2e-4 in temperature and densities and 0.4% in populations that are about 1e-10 of the largest.
These runs need TLUSTY's atom data, which the tests do not have; made-up atoms take their place there.

In LTE with these lines, from a saved model, the first three iterations agree to 1.3e-6; TLUSTY's own iterations
diverge on that input.

From the specification of the disk case with lines (`d1nl`), `converge` runs the three stages in 9, 9 and 13 iterations
as TLUSTY's three runs do, with the same largest changes to the three digits of their logs, except 1% in the last one of
the continuum stage, which TLUSTY starts from a rounded file. The models agree with TLUSTY's to 1.4e-6 in temperature
and densities, 1.1e-5 in the heights and 1.5e-5 in the populations. With the corrected behaviour the stages take 5, 7
and 11 iterations.
