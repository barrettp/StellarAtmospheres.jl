"""
    StellarAtmospheres

Model stellar atmospheres: a Julia implementation of the non-LTE program TLUSTY (Hubeny and Lanz) and, later,
of the spectrum synthesis program Synspec.

So far the package contains the specification of a run ([`Spec`](@ref), [`keywords`](@ref)), readers for the
Fortran input files, and the model-atmosphere container [`Model`](@ref).
"""
module StellarAtmospheres

using Printf: Printf

include("constants.jl")
include("nstpar.jl")
include("spec.jl")
include("input.jl")
include("atomic.jl")
include("irwin.jl")
include("atoms.jl")
include("chemistry.jl")
include("irontables.jl")
include("irongroup.jl")
include("partition.jl")
include("saha.jl")
include("populations.jl")
include("gaunt.jl")
include("hydrogentables.jl")
include("heliumphotoion.jl")
include("hydrogenanion.jl")
include("photoion.jl")
include("opacity.jl")
include("frequencies.jl")
include("convection.jl")
include("ltegrey.jl")
include("model.jl")

export Spec, Star, Disk, Object, AbundanceSpec, IonSpec, UpperSum, ODFSpec, IonLevels, Model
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
export keywords, KEYWORDS, gravity, levels, ndepth, nlevel, hasmolecules, isdisk
export Constants, constants, constants!, tlusty
export Level, Transition, Atoms, atoms, isline
export levelenergy, levelweight, levelquantum

end # module
