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
include("model.jl")

export Options, Resolved, Spec, Star, Disk, Object, AbundanceSpec, IonSpec, UpperSum, ODFSpec, IonLevels, Model
export AtomicData, LevelData, ContinuumData, LineData, LineProfile, Damping, Superline, CollisionTable
export FitCrossSection, SixParameterCrossSection, TabulatedCrossSection, InnerShellCrossSection
export with, resolve, gravity, levels, ndepth, nlevel, hasmolecules, isdisk
export levelenergy, levelweight, levelquantum

"""
    resolve(spec) -> Resolved

Apply the defaulting rules of `NSTPAR` to the options of `spec`.
"""
resolve(s::Spec) = resolve(s.options; lte = s.lte, ltgrey = s.ltgrey,
                           teff = s.object isa Star ? s.object.teff : 0.0, disk = s.object isa Disk)

end # module
