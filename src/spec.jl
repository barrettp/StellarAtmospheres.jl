"The object whose atmosphere is computed: a [`Star`](@ref) or a [`Disk`](@ref)."
abstract type Object end

"""
    Star(teff, logg)

A stellar atmosphere with effective temperature `teff` (K) and surface gravity `logg` (log10 of cm/s^2).
"""
struct Star{T<:Real} <: Object
    teff::T
    logg::T
    Star{T}(teff, logg) where {T<:Real} = new{T}(teff, logg)
end

# whole numbers become floating-point ones: Star(35000, 4)
Star(teff::Real, logg::Real) = Star{float(promote_type(typeof(teff), typeof(logg)))}(teff, logg)

"""
    Disk(mstar, mdot, rstar, reldst)

An annulus of an accretion disk: central mass `mstar` (solar masses), accretion rate `mdot` (solar masses per
year), central radius `rstar` (solar radii), and the distance from the center `reldst` in units of `rstar`.
"""
struct Disk{T<:Real} <: Object
    mstar::T
    mdot::T
    rstar::T
    reldst::T
    Disk{T}(mstar, mdot, rstar, reldst) where {T<:Real} = new{T}(mstar, mdot, rstar, reldst)
end

function Disk(mstar::Real, mdot::Real, rstar::Real, reldst::Real)
    T = float(promote_type(typeof(mstar), typeof(mdot), typeof(rstar), typeof(reldst)))
    Disk{T}(mstar, mdot, rstar, reldst)
end

"Surface gravity in cgs units, using the value of ln(10) that TLUSTY uses."
weigh(s::Star) = exp(constants().LN10 * s.logg)

"`abn` above this means an abundance that depends on the depth."
const DEPTH_DEPENDENT = 1e6

"""
    AbundanceSpec(mode, abundance, modpf)

How one chemical element (the `i`-th entry is atomic number `i`) is treated.

`mode` is `0` (not considered), `1` (non-explicit) or `2` (explicit); negative values and `3` select variants.
`abundance` is `0` for the solar value, positive for an absolute abundance relative to hydrogen, negative for
`-abundance` times solar. For `abundance > 1e6` the abundance is depth-dependent and given in `profile`.
`modpf` selects the partition-function treatment.
"""
struct AbundanceSpec{T<:Real}
    mode::Int
    abundance::T
    modpf::Int
    profile::Vector{T}
end

"Non-standard upper-level summation data of an ion (`NONSTD > 0`)."
struct UpperSum
    iupsum::Int
    icup::Int
    modeff::Int
    nff::Int
end

"""
    ODFSpec(file1, file2, bfcs)

Opacity-distribution-function data files for an ion (`NONSTD < 0`): the level file, the line file and,
possibly, a file with the bound-free cross sections.
"""
struct ODFSpec
    inodf1::Int
    inodf2::Int
    file1::String
    file2::String
    bfcs::String
end

"""
    IonSpec(atom, charge, nlevels, ilast, ilvlin, nonstd, label, file, extra[, lte])

One record of the ion table. A record with `ilast == 0` is an explicit ion of the element with atomic number
`atom` and charge `charge` (0 = neutral), with `nlevels` levels read from `file`. A record with `ilast > 0`
is the highest ionization stage of an element, a single level whose statistical weight is `ilast`.
`extra` is `nothing`, an [`UpperSum`](@ref) or an [`ODFSpec`](@ref). A negative number of levels in the input file
(`lte = true`) keeps all levels of the ion in LTE.
"""
struct IonSpec{E}
    atom::Int
    charge::Int
    nlevels::Int
    ilast::Int
    ilvlin::Int
    nonstd::Int
    label::String
    file::String
    extra::E
    lte::Bool
end

IonSpec(atom, charge, nlevels, ilast, ilvlin, nonstd, label, file, extra) =
    IonSpec(atom, charge, nlevels, ilast, ilvlin, nonstd, label, file, extra, false)

"""
    LevelChange(iold, mode, nxtold, isinew, isiold, nxtsio, rel)

How the population of one level of the new model is derived from an old model with a different set of
levels (`ICHANG < 0`; one record per level of the new model, see subroutine `CHANGE`). `iold > 0` copies that
level; `iold == 0` selects `mode`: 0 scales the population of level `isiold`, 1 uses the Saha-Boltzmann relation
to the next ion `nxtold`, 2 relates it to the level `isinew` of the new model, and 3 or more computes LTE
populations. `rel` multiplies the result (0 is read as 1).
"""
struct LevelChange{T<:Real}
    iold::Int
    mode::Int
    nxtold::Int
    isinew::Int
    isiold::Int
    nxtsio::Int
    rel::T
end

"""
    WindBlanketing{T}

External radiation or albedo of the surface (`IWINBL`). For the modes `:albedo` and `:irradiation`, `albedo` holds
one value for each frequency point (irradiation intensities in the second). For `:constants` `constants` are the albedo
of the
continuum below and above the He II edge and of the lines, and `ranges` list `(first, last, albedo)` overrides
by frequency index.
"""
struct WindBlanketing{T<:Real}
    mode::Symbol
    albedo::Vector{T}
    constants::NTuple{3,T}
    ranges::Vector{Tuple{Int,Int,T}}
end

"""
    DepthGrid{T}

Optional depth-scale records of the LTE-grey model (`LTGREY = true`, subroutines `LTEGR` and `LTEGRD`).
`mode` is `depthmode` (`IDGREY`) and `values` the numbers read for it: for a stellar atmosphere the Rosseland depths
`(first, last-but-one, last)` for `:limits` or one depth for each point for `:depths`; for a disk a dividing depth
or the first and last depths.
"""
struct DepthGrid{T<:Real}
    mode::Symbol
    values::Vector{T}
end

@compare WindBlanketing DepthGrid

"""
    Spec{T,O}

Complete specification of a TLUSTY run: the object (`Star` or `Disk`), the LTE and grey-start flags, the
chemical elements and the explicit ions. This is what the `.5` input file of the Fortran code contains, without the
keywords, which are arguments of the functions that use them (see `parse(Keywords, text)`). The optional parts of the input file
are `changes` (population mapping from an old model), `blanketing` and `grid`.
"""
struct Spec{T<:Real,O<:Object}
    object::O
    lte::Bool
    ltgrey::Bool
    keywordfile::String          # name of the keyword file as given in the input file ("" if none)
    nfread::Int
    iabset::Int
    pfmode::Int                  # 2 if the number of atoms was given as a negative number, else 0
    abundances::Vector{AbundanceSpec{T}}
    ions::Vector{IonSpec}
    changes::Vector{LevelChange{T}}
    blanketing::Union{Nothing,WindBlanketing{T}}
    grid::Union{Nothing,DepthGrid{T}}
end

function Spec(object::O, lte, ltgrey, keywordfile, nfread, iabset, pfmode,
              abundances::Vector{AbundanceSpec{T}}, ions) where {T<:Real,O<:Object}
    Spec{T,O}(object, lte, ltgrey, keywordfile, nfread, iabset, pfmode, abundances, ions,
              LevelChange{T}[], nothing, nothing)
end

Base.show(io::IO, s::Spec) = print(io, "Spec(", s.object, ", lte = ", s.lte, ", ltgrey = ", s.ltgrey, ", ",
    length(s.abundances), " elements, ", count(i -> i.ilast == 0, s.ions), " explicit ions)")

"""
    IonLevels

Level numbering of an explicit ion, as TLUSTY computes it in `INITIA`.
"""
struct IonLevels
    index::Int
    label::String
    atom::Int
    iz::Int           # ionic charge + 1
    nfirst::Int       # first level
    nlast::Int        # last level
    nnext::Int        # level of the next ionization stage
    iupsum::Int
    icup::Int
    modeff::Int
end

"""
    tabulate(spec) -> Vector{IonLevels}

Number the energy levels of the explicit ions, following `INITIA`: the levels of the ions of one element are
consecutive, and the highest level of an ion is the first level of the next ion.
"""
function tabulate(s::Spec)
    out = IonLevels[]
    ilev = 0
    atomlast = 0
    nion = 0
    for ion in s.ions
        if ion.ilast == 0
            nion += 1
            iupsum, icup, modeff = 0, 16, 1
            if ion.atom == 1 && ion.charge == 0
                iupsum, modeff = -100, 2
            elseif ion.atom == 1 && ion.charge == -1
                iupsum, icup, modeff = 0, 0, 3
            elseif ion.atom == 2 && ion.charge == 1
                modeff, icup = 2, 32
            end
            if ion.extra isa UpperSum
                iupsum, icup, modeff = ion.extra.iupsum, ion.extra.icup, ion.extra.modeff
            elseif ion.extra isa ODFSpec
                iupsum, icup = 1, 0
            end
            if ion.atom == atomlast
                nfirst = ilev
            else
                nfirst = ilev + 1
                atomlast = ion.atom
            end
            nlast = nfirst + ion.nlevels - 1
            ilev = nlast + 1
            push!(out, IonLevels(nion, ion.label, ion.atom, ion.charge + 1, nfirst, nlast, ilev, iupsum, icup, modeff))
        end
    end
    out
end

"""
    Levels

The tag of the energy levels of a model, which `count` takes: `count(spec, Levels())` and `count(model, Levels())`.
"""
struct Levels end

"""
    count(spec, Levels()) -> Int

Number of explicit energy levels, including the continuum level that ends each ion sequence.
"""
Base.count(s::Spec, ::Levels) = (l = tabulate(s); isempty(l) ? 0 : l[end].nnext)
