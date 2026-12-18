"The object whose atmosphere is computed: a [`Star`](@ref) or a [`Disk`](@ref)."
abstract type Object end

"""
    Star(teff, logg)

A stellar atmosphere with effective temperature `teff` (K) and surface gravity `logg` (log10 of cm/s^2).
"""
struct Star{T<:Real} <: Object
    teff::T
    logg::T
end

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
end

"Surface gravity in cgs units, using the value of ln(10) that TLUSTY uses."
gravity(s::Star) = exp(Constants.LN10 * s.logg)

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
    IonSpec(atom, charge, nlevels, ilast, ilvlin, nonstd, label, file, extra)

One record of the ion table. A record with `ilast == 0` is an explicit ion of the element with atomic number
`atom` and charge `charge` (0 = neutral), with `nlevels` levels read from `file`. A record with `ilast > 0`
is the highest ionization stage of an element, a single level whose statistical weight is `ilast`.
`extra` is `nothing`, an [`UpperSum`](@ref) or an [`ODFSpec`](@ref).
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
end

"""
    Spec{T,O}

Complete specification of a TLUSTY run: the object (`Star` or `Disk`), the LTE and grey-start flags, the
keyword options, the chemical elements and the explicit ions. This is what the `.5` input file of the Fortran
code contains, plus its keyword file.
"""
struct Spec{T<:Real,O<:Object}
    object::O
    lte::Bool
    ltgrey::Bool
    keywordfile::String          # name of the keyword file as given in the deck ("" if none)
    options::Options
    nfread::Int
    iabset::Int
    pfmode::Int                  # 2 if the number of atoms was given as a negative number, else 0
    abundances::Vector{AbundanceSpec{T}}
    ions::Vector{IonSpec}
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
    levels(spec) -> Vector{IonLevels}

Number the energy levels of the explicit ions, following `INITIA`: the levels of the ions of one element are
consecutive, and the highest level of an ion is the first level of the next ion.
"""
function levels(s::Spec)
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
