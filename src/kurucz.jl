# Kurucz's model atmospheres (ATLAS), from which Synspec computes spectra (`INKUR`): the temperatures, gas pressures and
# electron densities of the file, with the level populations in LTE.

"""
    Kurucz

A model atmosphere in the format of Kurucz's grids (ATLAS), as `read(path, Kurucz)` reads it.

- `teff`, `logg`: effective temperature (K) and logarithm of the surface gravity of the header
- `dm`, `temp`, `pgas`, `elec`: column mass (g cm⁻²), temperature (K), gas pressure (dyn cm⁻²) and electron density
  (cm⁻³) at each depth
- `vturb`: microturbulent velocity of the file (cm/s), which the spectrum does not take by itself: give it to
  [`synthesize`](@ref) as `vturb`, in km/s

The other columns of the file are not read.
"""
struct Kurucz{T<:Real}
    teff::T
    logg::T
    dm::Vector{T}
    temp::Vector{T}
    pgas::Vector{T}
    elec::Vector{T}
    vturb::Vector{T}
end

Base.length(k::Kurucz) = length(k.dm)

Base.show(io::IO, k::Kurucz) =
    print(io, "Kurucz(Teff = ", k.teff, ", log g = ", k.logg, ", ", length(k), " depths)")

const DECK_HEADER = "READ DECK6"            # the line before the depths, followed by their number
const DECK_COLUMNS = (1, 2, 3, 4, 7)        # column mass, temperature, gas pressure, electron density, microturbulence

function Base.read(io::IO, ::Type{Kurucz})
    teff = logg = nothing
    for line in eachline(io)
        words = split(line)
        if startswith(line, "TEFF") && length(words) >= 4
            teff, logg = parse(Float64, words[2]), parse(Float64, words[4])
        elseif startswith(line, DECK_HEADER)
            nd = parse(Int, words[3])
            columns = ntuple(_ -> zeros(nd), length(DECK_COLUMNS))
            for id in 1:nd
                eof(io) && throw(ArgumentError("the model ends after $(id - 1) of its $nd depths"))
                values = split(readline(io))
                length(values) >= last(DECK_COLUMNS) ||
                    throw(ArgumentError("depth $id of the model has fewer than $(last(DECK_COLUMNS)) values"))
                for (column, k) in zip(columns, DECK_COLUMNS)
                    column[id] = parse(Float64, values[k])
                end
            end
            teff === nothing && throw(ArgumentError("the model has no line with TEFF and GRAVITY"))
            return Kurucz(teff, logg, columns...)
        end
    end
    throw(ArgumentError("not a Kurucz model: it has no line that starts with $DECK_HEADER"))
end

Base.read(path::AbstractString, ::Type{Kurucz}) = open(io -> read(io, Kurucz), path)

# the first depth that is taken: a slash too many in the format of INKUR skips the outermost one
surface(::Corrected) = 1
surface(::Tlusty208) = 2

"""
    Model(kurucz, spec, atoms; bergfc = 1, popzero = 1e-20, kw...) -> Model

The model of a spectrum from a [`Kurucz`](@ref) model: its temperatures and electron densities, the mass density that
the gas pressure gives with the composition of `spec`, and the populations of the levels of the `atoms` in LTE. With
`molecules = true`, at the depths below `Tmolecules` the densities are those of the molecular equilibrium, as Synspec
has them. The other keywords are those of [`compose`](@ref).

With [`Tlusty208`](@ref) the outermost depth of the file is left out, as Synspec does.
"""
function Model(k::Kurucz, spec::Spec{<:Real,<:Star}, atoms::Atoms; bergfc::Real = 1.0, popzero::Real = 1.0e-20, kw...)
    depths = surface(behaviour()):length(k)
    nd = length(depths)
    abund = compose(spec; kw..., nd)
    temp, elec = k.temp[depths], k.elec[depths]
    totn = k.pgas[depths] ./ (constants().BOLTZMANN .* temp)
    dens = zeros(nd)
    popul = zeros(length(atoms.levels), nd)
    for id in 1:nd
        T, N = temp[id], totn[id]
        if molecular(abund, T)
            mixture, _ = react(spec, abund, id, T, N, elec[id])
            update!(abund, id, mixture, N)
            elec[id], dens[id] = mixture.elec, mixture.dens
        else
            dens[id] = abund.wmm[id] * (N - elec[id])
        end
        popul[:, id] = populate(atoms, abund, id, elec[id], T, dens[id] / abund.wmm[id]; bergfc, popzer = popzero)
    end
    Model(k.dm[depths], temp, elec, dens; totn = abund.molecules ? totn : empty(totn), popul)
end
