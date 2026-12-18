"""
    StellarAtmospheres

Model stellar atmospheres: a Julia implementation of the non-LTE program TLUSTY (Hubeny and Lanz) and, later,
of the spectrum synthesis program Synspec.

So far the package contains the specification of a run ([`Spec`](@ref), [`Options`](@ref)), readers for the
Fortran input files, and the model-atmosphere container [`Model`](@ref).
"""
module StellarAtmospheres

using Printf: Printf

include("constants.jl")
include("options.jl")
include("spec.jl")
include("input.jl")
include("atomic.jl")
include("irwin.jl")
include("atoms.jl")
include("elements.jl")
include("feni_generated.jl")
include("feni.jl")
include("partition.jl")
include("saha.jl")
include("populations.jl")
include("photo_generated.jl")
include("hminus_generated.jl")
include("hminus.jl")
include("photoion.jl")
include("opacity.jl")
include("frequencies.jl")
include("convection.jl")
include("ltegrey.jl")
include("model.jl")

export OptionGroup, SolverOptions, TransferOptions, FrequencyOptions, GridOptions, StartOptions, GreyOptions, OpacityOptions
export StateOptions, LinesOptions, ConvectionOptions, ComptonOptions, StarOptions, DiskOptions, IrradiationOptions, PrintOptions, LegacyOptions
export Options, Resolved, Spec, Star, Disk, Object, AbundanceSpec, IonSpec, UpperSum, ODFSpec, IonLevels, Model
export LevelChange, WindBlanketing, DepthGrid
export AtomicData, LevelData, ContinuumData, LineData, LineProfile, Damping, Superline, CollisionTable
export FitCrossSection, SixParameterCrossSection, TabulatedCrossSection, InnerShellCrossSection
export Chemistry, chemistry, partition, saha, electrons
export occupation, weights, sabolf, populations
export gaunt, hephot, heliumcross, photoionization, gfree, mergedcross, Continuum, continuum, means
export pffe, pfni, ylintp, sbfhmi, sffhmi, hminus, h2plus, irwinmol
export peach, henry, verner, werner, koester
export Frequencies, frequencies
export expint, hopf, interpolate, ltegrey
export ionization, thermodynamics, gradients, cubic, mixinglength, entene
export with, resolve, gravity, levels, ndepth, nlevel, hasmolecules, isdisk
export Constants, constants, constants!, tlusty
export Level, Transition, Atoms, atoms, isline
export levelenergy, levelweight, levelquantum

"""
    resolve(spec) -> Resolved

Apply the defaulting rules of `NSTPAR` to the options of `spec`. An explicit H⁻ ion switches off the
additional H⁻ opacity (`iophmi = 0`), as `INITIA` does when it reads the ion table; the count `iopadd`, which
`NSTPAR` has already fixed by then, is not changed.
"""
function resolve(s::Spec)
    r = resolve(s.options; lte = s.lte, ltgrey = s.ltgrey,
                teff = s.object isa Star ? s.object.teff : 0.0, disk = s.object isa Disk)
    any(i -> i.ilast == 0 && i.atom == 1 && i.charge == -1, s.ions) || return r
    Resolved(with(r.options; iophmi = 0), r.nitlam, r.iopadd, r.lchc, r.aconml, r.bconml, r.cconml)
end

end # module
