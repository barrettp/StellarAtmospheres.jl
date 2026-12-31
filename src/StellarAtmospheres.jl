"""
    StellarAtmospheres

Model stellar atmospheres: a Julia implementation of the non-LTE program TLUSTY (Hubeny and Lanz) and, later,
of the spectrum synthesis program Synspec.

So far the package contains the specification of a run ([`Spec`](@ref), `parse(Keywords, text)`), readers for the
Fortran input files, and the model-atmosphere container [`Model`](@ref).
"""
module StellarAtmospheres

using LinearAlgebra: BLAS, Diagonal, Tridiagonal, lu, lu!, ldiv!, mul!
using Printf: Printf
using StaticArrays: MVector, SMatrix, SVector

include("constants.jl")
include("behaviour.jl")
include("threads.jl")
include("equality.jl")
include("elements.jl")
include("nstpar.jl")
include("spec.jl")
include("ions.jl")
include("disk.jl")
include("input.jl")
include("broadening.jl")
include("atomic.jl")
include("iron.jl")
include("irwin.jl")
include("exomol.jl")
include("atoms.jl")
include("molecules.jl")
include("abundances.jl")
include("partition.jl")
include("saha.jl")
include("association.jl")
include("populations.jl")
include("../data/molecular.jl")
include("hydrogenanion.jl")
include("photoion.jl")
include("cool.jl")
include("model.jl")
include("composition.jl")
include("opacity.jl")
include("table.jl")
include("frequencies.jl")
include("sampling.jl")
include("convection.jl")
include("ltegrey.jl")
include("profiles.jl")
include("superlines.jl")
include("transfer.jl")
include("slab.jl")
include("derivatives.jl")
include("collisions.jl")
include("equilibrium.jl")
include("tridiagonal.jl")
include("linearization.jl")
include("relaxation.jl")
include("lucy.jl")
include("rybicki.jl")
include("iteration.jl")
include("irradiation.jl")
include("kinetics.jl")
include("statistics.jl")
include("selection.jl")
include("superlevels.jl")
include("gas.jl")
include("kurucz.jl")
include("synthesis.jl")
include("lines.jl")
include("grid.jl")
include("bands.jl")
include("blend.jl")
include("hydrogenic.jl")
include("broaden.jl")

export Annulus, accrete, emit
export Spec, Star, Disk, Object, AbundanceSpec, IonSpec, UpperSum, ODFSpec, IonLevels, Model, Kurucz
export LevelChange, WindBlanketing, DepthGrid
export Ion, Solar, H⁻, Hm
export AtomicData, LevelData, ContinuumData, LineData, Sampling, Damping, Superline, TabularCollision
export Occupation, Superlevel, MergedLevel, Dissolution, Electron, Proton, Hydrogen, Target
export Profile, Doppler, Voigt, Stark, Lemke, Tremblay, Quasimolecular, SatelliteTable, UserProfile, UnknownProfile,
       StarkTable, PerturberTable, LymanTable
export OpacityTable, TableSections, absorb!
export XSection, Hydrogenic, Butler, Detailed, Tabular, InnerShell, OpacityProject, Precomputed, UserDefined, Unknown
export Abundances, compose, partition, balance, neutralize
export Molecule, MoleculeTable, Mixture, associate, Program, Structure, Synthesis, Induced, Neutrals, MolecularAnion,
       Methylidyne, Hydroxyl, MolecularHydrogen
export Composition, react!
export occupy, weigh, populate
export Gaunt, Hephot, Helium, Peach, Henry, Verner, Werner, Koester, Anion, AnionBoundFree, AnionFreeFree, MolecularIon
export Iron, Nickel, CNO, absorb, correct, fit, Continuum, average, CrossSections, LineProfiles
export Frequencies, sample, select
export integrate, approximate, interpolate, solve
export Angles, FormalSolver, Feautrier, Rybicki, Radiation
export Gradient, linearize, lump, relate, Linearized, Equilibrium, Kinetics
export BlockTridiagonal, Linearization, Correction
export Iteration, Convergence, converge
export Rates, collide, irradiate
export ionize, evaluate, differentiate, mix, energize
export Hermite, Discontinuous, Spectrum, synthesize, broaden, SpectralLine, LineList, SelectedLine, SpectralGrid,
       StarkLines, LymanLines, Gas, ExomolTable, MolecularLine, MolecularLineList, SelectedMolecularLine
export Keywords, KEYWORDS, tabulate, Levels, hasmolecules, isdisk
export Constants, constants, constants!
export Behaviour, Tlusty, Tlusty302, Tlusty208, Corrected, behaviour, behaviour!
export Level, Transition, Atoms, assemble, isline
export measure, quantize

end # module
