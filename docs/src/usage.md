# Usage

The examples run in order, on the hydrogen-helium test case that comes with the package.

## The whole chain

```julia
using StellarAtmospheres

dir = joinpath(pkgdir(StellarAtmospheres), "test", "reference")   # the input, model and atomic data of the tests
spec, kw = read(joinpath(dir, "hhe", "hhe35nc.5"), Spec)          # LTE = F, LTGRAY = F

atoms = assemble(spec; dir, kw...)    # all explicit levels and transitions, numbered and with TLUSTY's defaults applied
abund = compose(spec; dir, kw...)     # elements, abundances and highest ionization stages (STATE, MODE = 0)
freq = sample(spec, atoms; kw...)     # the frequency grid

result = converge(Feautrier(), spec, atoms, abund, freq; kw...)
result.model                          # the non-LTE model
result.start.model                    # the LTE model that it started from, made on the way
result.history                        # the largest relative change of each iteration
```

For a non-LTE `spec`, `converge` runs the usual chain in memory: the LTE-grey model, the LTE iterations and then the
non-LTE ones, with no model files between them (see *Iterating to a converged model* below). `converge(Feautrier(),
spec; dir, kw...)` makes the atoms, abundances and frequencies itself; with lines it is the call to use (see *Lines*).

## Inputs

A `Spec` says what is computed: the object, whether it is in LTE, its elements and its explicit ions. It is built in
code, or read from a TLUSTY standard-input file.

### Building it in code

List the ions with explicit levels. The highest stage of each element is added, and the standard model atoms of
TLUSTY's test cases go by their names: `HI`, `HeI`, `HeII`, `CIII`, `FeII` and so on, and `H⁻` (or `Hm`).

```julia
model35 = Spec(Star(35000, 4), (HI, HeI, HeII); background = (:C, :N, :O))
model35 = Spec(Star(35000, 4), (HI, Ion(HeI; levels = 14), HeII); background = (:C, :N, :O))   # hhe35nl.5
assemble(model35; dir)
```

The data files are in the `data` folder of `dir`, which is the environment variable `TLUSTY` if it is set and the
current directory otherwise. With `TLUSTY` naming the folder of the TLUSTY distribution, `converge(Feautrier(),
model35)` needs no paths.

An ion is changed by keywords, and one without a name takes its data file:

```julia
Ion(HeI; levels = 14)                                  # fewer levels
Ion(HI; balanced = 1)                                  # the Lyman lines in detailed radiative balance
Ion(:Ar, 0; file = "data/ar1_71lev-jK.dat")            # another model atom
```

The defaults of `Spec` are solar abundances, no elements without explicit levels besides hydrogen, and a non-LTE model
with all its lines. The keywords are

```julia
Spec(Star(20000, 4), (HI, HeI, HeII, CII, CIII);
     abundance = (He = 0.15, C = Solar(2)),            # relative to hydrogen, or to the solar value
     background = :all,                                # every other element up to zinc
     solar = :asplund2009, lte = false, frequencies = 2000)
```

TLUSTY's formula for the collisional ionization of He II from level 16 on fails in gas above 10⁵ K, so `HeII` has 14
levels unless told otherwise. The iron lines of `FeII` to `FeV` need opacity sampling (`sampling = :opacity`, passed to
`converge`).

### Reading an input file

The reader also returns the keywords that the file's keyword file sets.

```julia
spec.object                           # Star(35000.0, 4.0)
kw                                    # the keywords that the keyword file sets; none here
tabulate(spec)                        # level numbering of the explicit ions
read(joinpath(dir, "data", "h1.dat"), AtomicData; nlevels = 9)   # levels and transitions of one ion, as in the file
```

The optional records of an input file (level mapping for an old model, albedo tables, depth grid of the LTE-grey model)
are read into `spec.changes`, `spec.blanketing` and `spec.grid`. The hydrogen-line limits of the Fortran routine
`OPAHST` have no counterpart: their switches are not keywords in version 208.

### Keywords

The functions take the TLUSTY keywords as keyword arguments, by their Julia names, and each function declares only
the keywords that it uses, with the defaults and the adjustments of subroutine `NSTPAR` applied inside. Keywords that a
function does not use are ignored, so the keywords of a keyword file can be passed on to every call:

```julia
parse(Keywords, "IFRYB=1 TAUFIR=1e-8")             # (rybicki = :simple, τ₁ = 1.0e-8)
solve(spec, atoms, abund, freq; kw..., τₙ = 100.0)  # a keyword of the file can be overridden
```

Where TLUSTY has a number that switches something on or off, the keyword is `true` or `false` (`molecules`, `hminus`,
`turbpressure`); where the number picks among several things, it is their name, or `nothing` for none
(`mltype = :ml2`, `table = :hybrid`, `precond = nothing`). Numbers stay where they are numbers: counts, indices and
values. A keyword file is written with TLUSTY's numbers, which `parse` translates, and the meanings in `KEYWORDS` list
the names with their numbers. Keywords that no function takes yet keep their numbers.

`KEYWORDS` is the table of the 236 keywords of `NSTPAR`: Fortran keyword, Julia name, type, default and meaning. It is
used by the reader of keyword files (`parse(Keywords, text)`), which recognizes a Fortran keyword by its leading
characters, as the Fortran code does.

## Model files

```julia
model = read(joinpath(dir, "hhe", "hhe35lt.7"), Model)   # a TLUSTY model file
write("copy.7", model)                                   # byte-identical to the Fortran output
```

## Equation of state and level populations

```julia
neutralize(abund, 1, 30000.0, 1e15)          # electron density from the LTE Saha equations (ELDENS)
populate(atoms, abund, 1, 1e12, 30000.0, 1e15)   # LTE level populations (WNSTOR, SABOLF, STEQEQ)
```

Without molecules (`molecules = false`) the equation of state (`compose`, `partition`, `balance`, `neutralize`) has above
9000 K only the ionization of the atoms, below it also H⁻, H₂ and H₂⁺ in the balance of hydrogen (needs the Irwin tables
of `data/irwin_bc.dat`). It uses the standard partition functions of hydrogen through zinc and the Irwin ones below
16000 K; Fe IV to IX and Ni IV to IX have their own tables (`partition(Iron(), …)`, `partition(Nickel(), …)`).

### Molecules

```julia
abund = compose(spec; dir, molecules = true)        # reads data/tsuji.molec_bc2 and data/irwin_bc.dat of `dir`
gas = associate(abund, 1, 3500.0, 1e17, 1e12)    # depth, T, total particle density, guess of the electron density
gas.elec, gas.dens, gas.molecules                # in the order of `abund.moleculetable`
```

`associate` solves the equilibrium of the 92 elements, their ions and the molecules of TLUSTY's table (`MOLEQ`), and
gives the electron and mass densities, the densities of the neutral, once and twice ionized atoms and of the molecules,
and the internal energy and entropy. With `molecules = true` (`ifmol`), `neutralize` and the LTE-grey model of a star use
it at temperatures below `Tmolecules` (9000 K):

```julia
spec, kw = read("cool.5", Spec)                       # 3500 K, log g = 4.5; its keyword file has IFMOL=1
abund = compose(spec; dir, kw...)
atoms = assemble(spec; dir, kw...)
model = solve(spec, atoms, abund, sample(spec, atoms; kw...); kw...)
```

The mean mass per particle and the abundances of the explicit atoms then change with depth, the model carries the total
particle density, and the opacity has the sources of cool atmospheres: Rayleigh scattering by H₂ (`rayleighH2`), H₂⁻
free-free (`h2minus`), CH and OH (`ch`, `oh`) and the absorption induced by collisions (`ciah2h2`, `ciah2he`, `ciah2h`,
`ciahhe`, whose tables are the `data/CIA_*.dat` of `dir`). The [Rybicki scheme](#The-Rybicki-scheme) converges such a
model, and so does complete linearization with a [held structure](#A-held-structure); the other iterations do not take
molecules, and throw.

As in TLUSTY, the particles of the gas add up to the given density only approximately (to 1% at 2500 K), because the
pressure of hydrogen is estimated from hydrogen and helium alone. With `Tlusty208()` the iterations stop early and the
result depends on where they start, so TLUSTY's calls are reproduced only in their order, with the pressures that each
leaves passed to the next (`pressures`).

The level populations (`occupy`, `weigh`, `balance`, `populate`) give the Hummer-Mihalas occupation probabilities, the
Saha-Boltzmann factors with the upper sums, and the LTE populations of the explicit levels.

## Opacity

The continuum opacity (`absorb`, `correct`, `fit`, `average`) gives the absorption, emission and scattering coefficients
at a set of frequencies and the Rosseland and Planck means, as `OPACF0` and `MEANOP` do for the LTE-grey model:
hydrogenic and He I bound-free with the pseudo-continuum dissolution, merged levels, free-free, Thomson and Rayleigh
scattering, He⁻, H⁻ below 20000 K (`absorb(Anion(), …)`, `iophmi`) and H₂⁺ below 9000 K, or 9100 K under `Corrected()` (`absorb(MolecularIon(), …)`).
The bound-free cross-sections, except those of merged levels, do not depend on depth: `tabulate(atoms, ν)` computes them
once, and `absorb(atoms, table, T, …)` uses the table, as `solve` does at all its depth points.

The photoionization cross-sections cover every standard switch of the data files, which the reader turns into subtypes
of `XSection`: `Hydrogenic` (`ibf` 0 and 1) and `Werner` (7), `Peach` (2), `Henry` (3), `Butler` (4), `Verner` (5),
`Detailed` (6), `Tabular` Opacity Project points (`ibf` > 100), H⁻, `Helium` (10, 11, 13) and `Koester` (21, 23). The
level dissolution (`IFWOP`) is `nothing`, `Occupation()`, `Superlevel()` or `MergedLevel()`, the line profile
`Doppler()`, `Voigt`, `Stark()`, `Lemke()` or `Tremblay()`, and the collision target `Electron()`, `Proton()` or
`Hydrogen()`.

## Opacity tables

TLUSTY's models of cool stars take their opacities from a table in temperature, density and frequency. A table can be
read, brought to the frequencies of a model and evaluated, gives the opacity and scattering of a gas, takes the place
of the atoms' opacity in the LTE-grey model and in the iterations of the Rybicki scheme, or is the
[background of explicit levels](#A-table-beside-explicit-levels).

```julia
table = read("optab11_7f.dat", OpacityTable)                    # the text form of TLUSTY's tables
grid = StellarAtmospheres.sample(table; nfreqtable = 30000)     # frequencies and their weights
fine = StellarAtmospheres.interpolate(table, grid.ν)            # `TABINT`
κ = absorb!(zeros(length(grid.ν)), fine, 5777.0, 2e-7)          # cm²/g at T and ρ (`OPCTAB`), without scattering
```

The logarithm of the opacity is linear in those of the temperature, the density and the frequency. Below the lowest
temperature or density of the table it has its value there, and above the highest it is extrapolated, as in TLUSTY.

A table has the absorption only. `tabulate` adds the Rayleigh scattering cross-sections of H I, He I and H₂ to it, and
`absorb` then gives the absorption, emission and scattering of a gas in LTE, per cm, with the scattering by electrons.
The gas comes from the equation of state, here for a star whose input file is `spec` with the keywords `kw`:

```julia
abund = compose(spec; dir, kw...)
atoms = assemble(spec; dir, kw...)                   # none: all the opacity is that of the table
sections = tabulate(table, grid.ν)
composition = Composition(abund; conserve = false)   # the mean mass of TLUSTY's Rybicki scheme
id, T, N = 1, 5500.0, 1e17                           # a depth, its temperature and particle density
gas = react!(composition, atoms, id, T, N)
c = absorb(sections, T, gas.ρ, gas.ne, composition.neutrals[id])
rosseland, planck = average(grid.ν, grid.w, c, T)    # mean opacities, per cm
```

The LTE-grey model takes the table's sections where it otherwise takes the frequencies:

```julia
start = solve(spec, atoms, abund, sections; kw...)
result = converge(Rybicki(), spec, atoms, abund, start, sections; kw...)
```

The Rosseland mean of the grey model is over all the frequencies of `sections`. The models have no explicit levels, and
no populations. The iterations need the temperature as the only variable, which the [Rybicki scheme](#The-Rybicki-scheme)
has; its Rosseland depths are those of each iteration's model, as in TLUSTY.

### A table beside explicit levels

With explicit levels a table holds the opacity of everything else (TLUSTY's `ioptab > 0`): its test case `g55nryb`
computes H⁻, H, Mg and Ca out of LTE with a table that leaves them out. `sample` then takes the table with the atoms,
and the model starts from one that has its temperatures and densities:

```julia
table = read("optab11_7hmc.dat", OpacityTable)       # without the opacities of H, Mg and Ca
freq = StellarAtmospheres.sample(spec, atoms, table; kw...)
result = converge(Rybicki(), spec, atoms, abund, start, freq; kw...)
```

The frequencies are those about the edges of the levels, those of the table (`nfreqtable` of them, with a tail below
them) and those of the lines. The absorption of the table and its emission in LTE are added to those of the levels; its
scattering is not used. The sources of opacity that the header of the table lists, such as CH and OH, are left out of
those of the levels unless `keepopacity = true`. The Rybicki scheme takes such a grid, and complete linearization with a
[held structure](#A-held-structure); there is no LTE-grey model on it.

### A held structure

With `fixmodel = true` (`IFIXMO`) complete linearization keeps the total particle density, the temperature and the electron
density of the model that it starts from, and finds only the radiation and the populations: non-LTE for some elements on a
given structure. TLUSTY's test case `g55nres` does this for H⁻, H, Mg and Ca on the model of `g55l`:

```julia
spec, kw = read("g55nres.5", Spec)                    # its keyword file has IOPTAB=1,IFMOL=1,IFIXMO=1
table = read("optab11_7hmc.dat", OpacityTable)
abund = compose(spec; dir, kw...)
atoms = assemble(spec; dir, kw...)
freq = StellarAtmospheres.sample(spec, atoms, table; kw...)
result = converge(Feautrier(), spec, atoms, abund, read("g55l.7", Model), freq; kw...)
```

With the structure held the model may have molecules, an opacity table and levels in LTE, which complete linearization
does not otherwise take.

## Frequency grid

The frequency grid (`sample`, a `Frequencies`) has the continuum points that `INIFRC` sets up and then the points of
each explicit line: of the classical lines as `LINSET` places them, and of the merged superlines of hydrogen (`ODFHYS`).
It holds the frequencies, the quadrature weights of `SRTFRQ`, the edge points, the range of each continuum and line,
the order of the points in frequency and the part of that order that each line covers, which gives the overlaps.
`linearize(atoms, freq)` includes the line points that the data files select.

With `sampling = :opacity` or `:dense` (TLUSTY's `ispodf`) the grid is that of opacity sampling instead: one grid of frequencies,
decreasing in frequency, spaced by `Δνsample` (`ddnu`), whose points have both the continuum and the lines, and no
range of points of its own for a line besides those that it covers. The lines are not selected by strength; the
cross-sections of the continua are interpolated between the nodes `nodes(freq)` (the frequencies of the edges and the
coarse grid). The microturbulence `ξ` (`vtb`, in km/s below 1000, else in cm/s; negative: broadening only) sets the
Doppler widths of the lines and the turbulent pressure `ρ ξ² / 2` of the hydrostatic equilibrium, and of the convective
flux. The lines of iron (mode 3 and 4) have no points of their own: without sampling, as in the LTE-grey model and its chain's first
stage, they have none, as in TLUSTY. With sampling their cross-sections come from the files of Kurucz (the `.gam` file of the
levels and the `.lin` file of the lines, named in the data file of the ion), which `assemble` reads into `atoms.iron` when
`sampling` is set and the iron ions have an `ODFSpec`. `blanket(spec, atoms, model, freq; kw...)` selects the lines by the
strength `gf exp(-E/kT)` at the temperature of one depth, sums them over the superlevels of each pair of parities with the
function of Traving and the Doppler widths and dampings of three depths, and keeps the logarithms of the cross-sections in a
`IronSections`. `tabulate` evaluates the line profile of an iron transition from these, in the logarithm of the column mass,
and `converge` makes them again after iterations 7, 11 and 15 when the temperature has changed by more than `Δmaxtemp`.
Out of LTE `blanket` also gives the occupation probabilities of the superlevels at every depth (`weigh`, with the keywords
`iron` and `depth`; they are 1 in LTE) and the collision strengths between them, which the collision code 9 of the data
file takes (`collide`, keyword `iron`). The `LineProfiles` and the `Kinetics` of a model carry these sections.
The LTE model at the start of a chain has the classical grid, as in TLUSTY.

The sampled lines whose profiles do not change with the model (those of the opacity distribution functions of
hydrogen excepted) are those of 0.75 `Teff`; the superlines are recomputed at depths where the temperature changed by
1e-3.

## Iron

The iron-peak ions of the B-star models have levels that are superlevels, with cross-sections computed beforehand
(`ibf` 50 to 99, `Precomputed`) and read from the file of the ion that the record `nonstd < 0` names
(`ODFSpec`); `assemble` attaches them, and `absorb` evaluates them from their tables, without a cut at the edge of the
level because the tables have their own onset. LTE models of H-He-Fe, Fe III to V, at 20000 K follow TLUSTY.

## The LTE-grey model

```julia
grey = solve(spec, atoms, abund, freq; kw...)
```

`solve(spec, atoms, abund, freq)` computes the LTE-grey starting model of a run (`LTEGR`) in memory and returns a
`Model` with the LTE level populations: the grey temperature law with the Hopf function (`approximate`, `integrate`),
the hydrostatic equation integrated by predictor-corrector steps on the Rosseland-depth scale, and the interpolation
(`interpolate`) to the depth scale of the run.

With `hmix0 > 0` the temperature of the convectively unstable layers is corrected with the mixing-length theory, as
`CONTMP` does: `evaluate` (energy, entropy and density of the LTE gas, with `energize`), `differentiate` (the
thermodynamic derivatives of `TRMDER`), `mix` (`CONVEC`) and `solve` (`CUBIC`). Below 16000 K this needs the Irwin
partition functions, read from `data/irwin_bc.dat` (or `irwin_orig.dat` for `irwtab = 0`) in the `dir` given to
`compose` and `assemble`.

### Disks

For one annulus of an accretion disk the object of the `Spec` is a `Disk(mstar, mdot, rstar, reldst)`: central mass
(M☉), accretion rate (M☉ per year), radius of the star (R☉) and the distance from the center in units of it.

```julia
spec, kw = read(joinpath(dir, "disk", "d1lt.5"), Spec)
atoms = assemble(spec; dir, kw...)
abund = compose(spec; dir, kw...)
freq = sample(spec, atoms; kw...)

annulus = accrete(spec.object; kw...)         # Teff, the gravity coefficient Q (g = Q z) and the column mass
grey = solve(spec, atoms, abund, freq; kw...) # the LTE-grey model, from the surface to the central plane
grey.zd                                       # the height of each depth above the central plane, cm
```

`accrete` follows `INPDIS`, with the estimate of the column mass of `COLUMN` for the viscosity parameter `αvisc`, and
`solve` follows `LTEGRD`: an isothermal first structure, the hydrostatic equilibrium in pressure and height, and `ntemp`
corrections of the temperature with the radiation field, which is symmetric about the central plane.

`linearize` and `solve` give the first correction of this model, with the height as one more variable:

```julia
l = linearize(Feautrier(), spec, atoms, abund, grey, freq; kw...)
l.ψ[end, :]          # the heights above the central plane
c = solve(l)
```

`converge` iterates to the converged model, through the same stages as for a star: here LTE, non-LTE with continua and
non-LTE with lines.

```julia
spec, kw = read(joinpath(dir, "disk", "d1nl.5"), Spec)
result = converge(Feautrier(), spec; dir, kw...)
result.model.zd      # the heights of the converged model
```

Where the radiative force of lines is large compared with gravity, the strongest points of lines are left out of the
hydrostatic equilibrium, as TLUSTY does (`xgrad`, for stars and disks).

## Radiative transfer

```julia
radiation = solve(Feautrier(), spec, atoms, model, freq; kw...)
```

`solve(Feautrier(), spec, atoms, model, freq)` solves the radiative transfer equation of a model at all the frequencies
of the grid, from the opacity of its continua and lines, as `RTEFR1` does with its default settings: a `Radiation` with
the mean intensity, the Eddington factor and the diagonal approximate lambda operator at every frequency and depth, and
the flux at the surface. The angle points are `Angles(nμ)`.

## Rates and statistical equilibrium

```julia
rates = collide(atoms, 1e14, 3e4)       # collisional rates of every transition at one depth (nₑ, T), s⁻¹
rates.up, rates.down                    # per particle in the lower and in the upper level

radiative = irradiate(Feautrier(), spec, atoms, model, freq; kw...)   # radiative rates, (transition, depth)
pop = populate(atoms, abund, model, radiative; kw...)                 # statistical equilibrium, (level, depth)
```

`collide` is `COLIS`. H⁻, H I, He I and He II have formulas of their own, with the collision codes that TLUSTY's He
and H model atoms use (including the Berrington-Kingston fits and the averaged levels of He I). The ions of heavier
elements take the general formula that the data file names for each transition: Seaton, Van Regemorter,
Eissner-Seaton, Allen, the two SIMPLE forms and Van Regemorter with a fitted Gaunt factor (codes -1 and -2).

`irradiate` solves the transfer equation for the populations of the model and gives the radiative rates that are
preconditioned with the diagonal approximate lambda operator, as `RATSP1` does, or the plain ones with `precond = nothing`.
`populate` solves the rate equations of each element with the conservation of its atoms, as `STEQEQ` does, and leaves
out the ions that are negligible at a depth. A level that its data file keeps in LTE, and every level from the depth
`ltedepth` on, has the Saha equation in place of its rate equation. Passing the rates of the iteration before to `irradiate` (`previous`)
repeats TLUSTY's lambda iteration.

## The linearized equations

The sums and the equations below start from the populations of the lambda iterations:

```julia
next = Model(model.dm, model.temp, model.elec, model.dens; totn = model.totn, zd = model.zd, popul = pop)
sums = integrate(Feautrier(), spec, atoms, abund, next, freq; previous = radiative, reference = model.popul, kw...)
sums.kinetics.rates             # radiative rates without preconditioning, (transition, depth)
sums.kinetics.B                 # derivatives of the rate equations, (variable, level group, depth)

equations = linearize(Feautrier(), spec, atoms, abund, next, freq; previous = radiative, reference = model.popul, kw...)
solve(equations)                # 31 variables at each depth in this case: 9 J, N, T, nₑ and 19 level groups
```

Here `radiative` are the rates of the last lambda iteration and `model` the one that it started from, whose populations
choose the reference level of each element, as in TLUSTY.

`integrate(Feautrier(), spec, atoms, abund, model, freq)` sums over the frequencies that the approximate lambda operator
treats, as `ALIST2` and `ALIFR1` do in TLUSTY's first iteration: an `Equilibrium` with the net cooling of the integral
form of the radiative equilibrium, the flux of its differential form, the radiative force, their derivatives with
respect to the temperature, the electron density and the populations of the linearized levels, and the Rosseland depth
that divides the two forms. `linearize(atoms)` gives those levels and `linearize(atoms, freq)` the frequencies whose
mean intensities stay linearization variables. The derivatives of the opacity at one depth are
`differentiate(atoms, table, T, …)`, a `Gradient`; `relate` gives how the other level populations follow the linearized
ones. Lines with points on the grid count in all of these, with the profiles of the model unless `profiles` gives them;
as in TLUSTY, the derivatives neglect how the profiles depend on the temperature and the electron density.

For a non-LTE `spec`, `integrate` takes as variables the total populations of the level groups of `lump(atoms)`, which
are the levels of an ion with the same group code in its data file (19 groups of the 39 levels in the hhe case). The
result also has `kinetics`, the sums of the rate equations: the radiative rates in the radiation field of the
linearization, the temperature derivative of the downward ones and the derivatives that come through the approximate
lambda operator.

`linearize(Feautrier(), spec, atoms, abund, model, freq)` assembles the linearized equations, as `MATGEN` does: a
`Linearization` with a `BlockTridiagonal` matrix, the right-hand side and the values of the variables, which are at each
depth the mean intensities at the linearized frequencies, the total particle density, the temperature, the electron
density and the linearized populations. `solve` of it returns a `Correction`: the solution, the relative changes and the
new variables, limited as in `SOLVE`. For a non-LTE `spec`, `linearize` takes the total populations of the level groups
as variables and their rate equations in the place of the Saha-Boltzmann relations, as `BPOP` does. It needs the
radiative rates and the populations of the lambda iterations before it.

## Iterating to a converged model

`converge` iterates from the LTE-grey model, or from a given one (`converge(Feautrier(), spec, atoms, abund, model,
freq)`), until no variable changes by more than `Δmax`, on TLUSTY's schedule: after the fourth iteration the matrix is
reused (Kantorovich), except in the seventh and every fourth one after it, whose variables are first extrapolated from
the four latest (Ng).

For a non-LTE `spec`, `converge` runs the usual chain in memory: the LTE-grey model, the LTE iterations (unless
`spec.ltgrey`, which starts from the grey model as TLUSTY does) and then the non-LTE ones, with no model files between
them. Every iteration brings the populations into statistical equilibrium with the radiation of the model (twice, and
once when no temperature changes by more than 1 per cent), linearizes, and takes the temperature, densities and group
totals of the solution, with the levels of a group sharing its total as before. After the first iteration the levels
that are negligible at every depth are emptied (`PZERT`), and the choice of negligible levels is kept from then on.

With lines on the grid, `converge` takes the grid as `sample` gives it and selects the lines before the first iteration
(see *Lines*). Every model has its own line profiles; with `Tlusty208()` all have those of the starting model, as in
TLUSTY.

### The temperature correction of Unsöld and Lucy

With `nlucy > 0` (`ITLUCY`) each Λ iteration is followed by that many corrections of the temperature from the radiation
field, after Werner and Dreizler (`LUCY`): from its imbalance of heating and cooling and its error in the flux, with the
electron and mass densities held, the populations following the new temperatures. The corrections do not replace the
linearization: they bring a poor starting model closer before it.

```julia
converge(Feautrier(), spec; dir, nlucy = 1)
```

Use one or two. They help from the LTE-grey model: the H-He model of TLUSTY's distribution converges in 8 to 10
iterations in place of 11, and the made-up iron model that otherwise diverges from the grey one converges. Out of LTE
they gain an iteration or two at most. With four the iterations of the H-He LTE model run far off before they come back.

The correction and the linearization discretize the radiative equilibrium differently, so with the corrections kept on
each undoes the other, and the changes stay at some 1e-3 to 1e-2. `Corrected()` therefore makes them only until a
change of temperature is below `Δmaxtemp`, and in no iteration from `ngstart` on. The converged model is then that of
the iterations without them, to about 1e-5. `Tlusty208()` makes them in every iteration, with TLUSTY's slips, which take
the model far from radiative equilibrium (see *Bugs and limitations*).

A correction changes a temperature by no more than the factor `limittemp`, and from the correction `ngtemp` on, and
every `ngtempstep` after it, the temperatures are extrapolated (Ng). It is for stars, without molecules, and with
`converge(Rybicki(), …)` as well. TLUSTY's hydrostatic correction of the densities within it (`IHECOR`) and its list of
transitions to leave out of the heating (read from `fort.2`) are not ported.

### The Rybicki scheme

`converge(Rybicki(), spec, atoms, abund, model, freq; kw...)` iterates a stellar atmosphere with the
temperatures as the only variables (`ifryb = 1`): at each frequency the radiation field is eliminated from the
equations, which leaves one dense system of the temperature corrections of all depths, and the densities follow from the
hydrostatic equilibrium, with the radiative force of the radiation field and with the force's fourth-power scaling for
the displaced temperature. The derivatives of the opacities with respect to the temperature at constant gas pressure are
finite differences (`differentiate`); `eliminate` gives the matrices of the first iteration. As in TLUSTY, the
temperatures are extrapolated (Ng) in the seventh iteration and every fourth one after. It takes the model to start from,
for example that of the LTE-grey model, and the result has the type of `converge(Feautrier(), …)`.

Out of LTE (`spec.lte = false`) each iteration first brings the populations into statistical equilibrium with the
radiation of the model, in `nλ` Λ iterations, of which the seventh is extrapolated (`iacpp`, `ngformal`). The
temperature corrections are then solved for with the populations held, and their derivatives take the populations
that follow the displaced temperature: without molecules with the departures from LTE of the model, with molecules
in statistical equilibrium with its radiative rates. The iterations start from a model with populations, for
example the converged LTE one:

```julia
spec, kw = read("t100g80n.5", Spec)                  # the non-LTE white dwarf of TLUSTY's distribution
abund = compose(spec; dir, kw...)
atoms = assemble(spec; dir, kw...)
freq = sample(spec, atoms; kw...)
start = read("t100g80l.7", Model)                     # its LTE model
result = converge(Rybicki(), spec, atoms, abund, start, freq; kw...)
```

The lines are selected from the model that the iterations start with, as for `converge(Feautrier(), …)`, and need no
lower stage in detailed balance. Where the radiative force is large compared with
gravity, the strongest points of lines are left out of it (`xgrad`, `RADPRE`). As in TLUSTY, the hydrostatic equilibrium
is solved twice in an iteration from the second one on, first with the points that the last iteration left in.
Microturbulence and the iron lines of opacity sampling are not implemented.

With `hmix > 0` the convective flux of the mixing-length theory is part of the radiative equilibrium (`convect!`, the second
part of `RYBENE`) from the depth `topdepth` on, with its derivatives with respect to the temperatures of a layer and of the
layers next to it. The pressures are those of TLUSTY's grey model with the radiation pressure of the first iteration
(`PTOTAL`, which it keeps), the radiation pressure of the iteration and the Rosseland depth of the first one (with an
opacity table, of each one).

The rows of the system for the temperature corrections differ by some twenty orders of magnitude between the surface and
the deep layers; they and then the columns are scaled to the same largest element before the solution, without which
the iterations of the grey start run away at single depths for some displacements of the derivatives. With `Corrected()`
an extrapolated temperature stays within the factor `limittemp` of the temperature of the iteration, and a gas pressure
stays above a thousandth of the weight of the gas above it.

With `molecules = true` (`ifmol`) the densities, the mean mass and the abundances of every model of the iterations are those
of its equilibrium with molecules (`Composition`, `react!`), and the opacity has the sources of cool atmospheres:

```julia
spec, kw = read("rybicki.5", Spec)                    # 3500 K, log g = 4.5; its keyword file has IFMOL=1,IFRYB=1
abund = compose(spec; dir, kw...)
atoms = assemble(spec; dir, kw...)
freq = sample(spec, atoms; kw...)
start = solve(spec, atoms, abund, freq; kw...)
result = converge(Rybicki(), spec, atoms, abund, start, freq; kw...)
```

The keyword `rybicki` of the file also tells the grey model that the scheme is this one, for which TLUSTY keeps the mean
mass of the atoms. With convection (`hmix > 0`) these iterations diverge, as TLUSTY's do.

## Lines

Lines that are not in detailed balance have points on the frequency grid. Their profiles
(`tabulate(spec, atoms, abund, model, freq)`, a `LineProfiles`) are those of Doppler, Voigt and approximate Stark
broadening (`LINPRO`, `LINSET`) and the opacity distribution functions of the merged superlines of hydrogen, sums of the
Stark components up to level 80 (`ODFFR`, `ODFHYD`). Each line has them at its own points and, interpolated in
frequency, at the points of the lines that overlap it.

The lines of hydrogen can take their profiles from tables: `hydrogenprofile = :lemke` gives those of Lemke to the lines
from the levels 1 to 4, `hydrogenprofile = :tremblay` those of Tremblay & Bergeron to the lines from the levels 1 and 2
up to the level 10. `assemble` reads them from `data/lemke.dat` and `data/tremblay.dat` of its `dir`, which come with
TLUSTY (`IHYDPR` = 1 and 2 of its keyword files):

```julia
atoms = assemble(spec; dir, hydrogenprofile = :tremblay)
```

`select(Feautrier(), spec, atoms, model, freq, profiles)` then chooses as `LINSEL` does: a line whose depth in the
surface flux is below `strength1` is dropped, one below `strength2` loses three points at each end, and the quadrature
weights and the profiles are returned without those points. As TLUSTY does, `tabulate(atoms, freq)` interpolates the
cross-sections of the continua and of Rayleigh scattering at the points of lines from the continuum points
(`bfinterp = true`; `false` evaluates them there).

```julia
lspec, lkw = read(joinpath(dir, "hhe", "hhe35nl.5"), Spec)   # the same run with its 137 lines
latoms = assemble(lspec; dir, lkw...)
labund = compose(lspec; dir, lkw...)
grid = sample(lspec, latoms; lkw...)

start = result.model                                         # the non-LTE model with continua
profiles = tabulate(lspec, latoms, labund, start, grid; lkw...)
grid, profiles = select(Feautrier(), lspec, latoms, start, grid, profiles; lkw...)

rates = irradiate(Feautrier(), lspec, latoms, start, grid; profiles, lkw...)
integrate(Feautrier(), lspec, latoms, labund, start, grid; previous = rates, profiles, lkw...)
```

For the rates and sums that TLUSTY takes, pass the grid and profiles that `select` returns. Without `profiles` those of
the model are computed, with every point of the grid. `linearize` takes `profiles` in the same way.

A converged model with these lines takes three stages, as with TLUSTY: LTE, then non-LTE with every line in detailed
balance, then non-LTE with the lines. One call runs them all, and `start` leads back through them:

```julia
full = converge(Feautrier(), lspec; dir, lkw...)
full.model                  # non-LTE with lines
full.start.model            # non-LTE with the lines in detailed balance
full.start.start.model      # LTE
```

## Spectrum synthesis

`synthesize` computes the emergent spectrum of a model, after Synspec 54. With a line list it gives the spectrum
between two vacuum wavelengths (Å):

```julia
spec, kw = read("hhe35nl.5", Spec)
atoms = assemble(spec; dir, kw...)
model = read("hhe35nl.7", Model)                  # a converged model, with its populations
list = read("linelist.test", LineList; λ = (1390, 1420))     # Å
spectrum = synthesize(spec, atoms, model, (1400, 1410), list; kw...)
spectrum.λ                                         # the wavelengths that were set
spectrum.H                                         # Eddington flux, erg cm⁻² s⁻¹ Å⁻¹ sr⁻¹
```

The flux that leaves the surface is 4πH. The steps can also be taken one at a time:

```julia
lines = select(list, spec, atoms, model, [1400, 1410]; kw...)
grid = sample(lines, model, (1400, 1410); spacing = 0.01)
spectrum = synthesize(spec, atoms, model, grid; kw...)
```

- `select` keeps a line if at its center, at the standard `depth`, its opacity is at least `strength` (10⁻⁴) times that
  of the continuum, and it lies within `cutoff` (10 Å) of the spectrum.
- `sample` sets a `SpectralGrid`: the centers of the lines, and points between them that are no farther apart than
  `spacing` (Å). The default spacing follows the thermal width of the lines.
- `synthesize` adds to the continuum the lines of the list, with Voigt profiles, and the lines of hydrogen (`absorb!`), and finds the mean intensity with the fourth-order Feautrier method (`Hermite`)
  and the emergent flux with short characteristics (`Discontinuous`), as Synspec does.
- The continuum is Synspec's too: every level of H I and He II that is not merged has a pseudo-continuum, whatever its
  data file gives, and `cutlym` and `cutbal` set where those of the first two levels of H I end.

Without a line list `synthesize` gives the continuum, and either form takes wavelengths of your own, which must be
ascending if there are lines:

```julia
λ = range(1400, 1410; length = 11)
continuum = synthesize(spec, atoms, model, λ; kw...)
few = synthesize(spec, atoms, model, λ, list; kw...)
```

The lines of hydrogen are not taken from the list. They are computed with the populations of the model, with Synspec's
approximate Stark profiles or, for `hydrogenprofile = :lemke` or `:tremblay`, with the profiles of those tables, read
from `data/` of `dir`. `ionizedhelium = true` computes the lines of He II in the same way (`heliumprofile = :schoening`
for the tables of Schoening and Butler, `he2prf.dat`), in place of those of the list, and `hydrogen = false` leaves the
hydrogen lines out:

```julia
spectrum = synthesize(spec, atoms, model, (6550, 6575), list;
                      hydrogenprofile = :tremblay, ionizedhelium = true, heliumprofile = :schoening, dir, kw...)
```

### Molecules

In a cool star the molecules take part. With `molecules = true`, as in the model's input, and the data of `dir`,
`synthesize` finds the equilibrium of atoms, ions and molecules again at each depth below `Tmolecules` (9000 K), as
Synspec does, and adds to the continuum the absorption of CH, OH and H₂⁻, that induced by collisions and the scattering
by H₂. The lines of molecules come from a list of their own, in the text format of Synspec's:

```julia
spec, kw = read("cool.5", Spec)
atoms = assemble(spec; dir, kw...)
model = read("cool.7", Model)
list = read("gfATO.dat", LineList; λ = (4990, 5020))
bands = read("gfMOL.dat", MolecularLineList; λ = (4990, 5020))
spectrum = synthesize(spec, atoms, model, (5000, 5010), list; bands, dir, kw...)
```

`merge` puts molecular lists together. Records with the broadening by H₂ and helium of ExoMol are read, and used. The
partition functions of the molecules are those of ExoMol, in `data/EXOMOL` of `dir`, where there is a file for the
molecule, and of Irwin otherwise. `Gas(spec, model; dir, kw...)` makes the equilibrium, which can be given to
`synthesize` and `select` with the keyword `gas` to be found once.

The lines of one ion can also be added to an extinction and an emissivity of your own, matrices of the wavelengths by
the depths:

```julia
hydrogen = StarkLines{1}(spec, atoms, model; kw...)     # StarkLines{2} for He II
absorb!(χ, η, λ, hydrogen)
```

### Lines in non-LTE

In a model that is not in LTE (`spec.lte` false), a line of an ion with explicit levels, other than of hydrogen and
helium, takes the populations of the levels that hold its energies, as Synspec assigns them: a level holds the energies
up to halfway to the next, and the last those up to the ionization energy. Its opacity and its source function are those
of the two populations. The other lines are in local thermodynamic equilibrium, and `nlte = false` puts every line of
the list there:

```julia
lte = synthesize(spec, atoms, model, (1734, 1739), list; nlte = false, kw...)
```

### Kurucz models

A model of Kurucz's grids (ATLAS) gives the temperatures, gas pressures and electron densities, and a `Spec` the
composition and the explicit atoms, whose levels are then in LTE:

```julia
spec, kw = read("k9750.5", Spec; dir)
atoms = assemble(spec; dir, kw...)
deck = read("ap00t9750g40k2.dat", Kurucz)
model = Model(deck, spec, atoms; molecules = true, dir, kw...)
spectrum = synthesize(spec, atoms, model, (1400, 1402), list; molecules = true, dir, kw...)
```

Synspec has molecules unless its input says otherwise, so pass `molecules = true` to compare with it below 9000 K. The
abundances of the file are not read. Its microturbulence, `deck.vturb` in cm/s, is given to `synthesize` as `vturb` in
km/s if it is not the default of 2.

### Rotation and the instrument

`broaden` convolves a spectrum with the profiles of rotation, of radial-tangential macroturbulence and of a Gaussian
instrument, as Synspec's `rotin` does:

```julia
continuum = synthesize(spec, atoms, model, range(1390, 1420; length = 31); kw...)
observed = broaden(spectrum; vsini = 50, vmac = 10, fwhm = 0.05, continuum)     # relative to the continuum
```

`vsini` and `vmac` are in km/s and `fwhm` in Å. The result has its own wavelengths; `spacing` (Å, or `:input` for those
of the spectrum) and `limits` set them.

The wavelengths of a line list beyond 2000 Å are those in air, as in Synspec's lists, and are converted to vacuum when
the list is read. All wavelengths that `synthesize` takes and gives are in vacuum.

The atoms of the lines have the partition functions of Irwin below 16000 K, as in Synspec, when `dir` has
`data/irwin_bc.dat`.

With `Tlusty208()` a `SpectralGrid` is computed as Synspec computes it: in intervals of at most 120 points, with the
continuum and the scattered light interpolated between the ends of each and the emission of the lines taken at its
middle. With `Corrected()` each wavelength is computed on its own.

Not yet included are Synspec's special profiles of He I lines and of the He II lines of its list (they have Voigt
profiles here), the satellites of the Lyman and Balmer lines, and the lines of the elements above zinc.

## Physical constants and TLUSTY's behaviour

One set of physical constants is in use, `constants()`, and `behaviour()` says what the code does where TLUSTY slips.
Both can be changed for a block of code or for good:

```julia
constants()                                   # Constants(CODATA 2022)
constants(Constants(:tlusty)) do              # a scoped change; `constants!(Constants(:tlusty))` changes it for good
    solve(spec, atoms, abund, freq)
end

behaviour(Tlusty208()) do                     # a scoped change; `behaviour!(Tlusty208())` changes it for good
    constants(Constants(:tlusty)) do
        solve(spec, assemble(spec; dir), compose(spec; dir), freq)
    end
end
```

[Design](design.md) says what each of them holds.
