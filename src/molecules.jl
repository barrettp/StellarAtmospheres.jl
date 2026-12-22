# The molecules of the equilibrium of association.jl, and their data file.

"A molecule or molecular ion: the coefficients of its equilibrium constant and the number of each of its elements."
struct Molecule
    name::String
    coef::NTuple{5,Float64}
    parts::Vector{Pair{Int,Int}}                    # element => number; element 99 is the electron
end

"""
    MoleculeTable

The molecules of the equilibrium, in the order of the data file `tsuji.molec_bc2` that comes with TLUSTY, which is the
order in which the partition functions of [`IrwinTable`](@ref) name them.
"""
struct MoleculeTable
    molecules::Vector{Molecule}
end

Base.length(t::MoleculeTable) = length(t.molecules)
Base.getindex(t::MoleculeTable, j::Integer) = t.molecules[j]
Base.show(io::IO, t::MoleculeTable) = print(io, "MoleculeTable(", length(t), " molecules)")

"""
    read(path, MoleculeTable) -> MoleculeTable

Read a molecule data file as `MOLEQ` does: the name, five coefficients, the number of elements and up to four pairs of
element and number, up to the first row without elements. Molecules with five or more carbon atoms are left out.
"""
function Base.read(path::AbstractString, ::Type{MoleculeTable})
    molecules = Molecule[]
    for line in eachline(path)
        s = rpad(line, 100)
        integer(i) = (f = strip(SubString(s, i, i + 2)); isempty(f) ? 0 : parse(Int, f))
        parts = [integer(77 + 6m) => integer(80 + 6m) for m in 0:3]
        any(p -> p.first == 6 && p.second >= 5, parts) && continue
        n = integer(74)
        n > 0 || break
        coef = ntuple(k -> parse(Float64, replace(strip(SubString(s, 13k - 4, 13k + 8)), 'D' => 'E')), 5)
        push!(molecules, Molecule(strip(SubString(s, 1, 8)), coef, parts[1:n]))
    end
    MoleculeTable(molecules)
end

const MOLECULE_CACHE = Dict{String,MoleculeTable}()

"""
    select(MoleculeTable, dir) -> Union{MoleculeTable,Nothing}

The molecules of the data file `data/tsuji.molec_bc2` in the directory `dir`, or `nothing` if the file does not exist.
Tables are cached by path.
"""
function select(::Type{MoleculeTable}, dir::AbstractString)
    path = abspath(joinpath(dir, "data", "tsuji.molec_bc2"))
    isfile(path) || return nothing
    get!(() -> read(path, MoleculeTable), MOLECULE_CACHE, path)
end

# ---------------------------------------------------------------------------------------------------
# collision-induced absorption

const CIA_HEADER = 3                            # lines above the table in a data file

"""
    Induced

A table of collision-induced absorption: the logarithm of the absorption per pair of particles, `logα[i, j]` (cm⁻¹
per amagat²), at the wavenumbers `wavenumber[i]` (cm⁻¹) and temperatures `T[j]`. Read one with
`read(path, Induced; T)`, and the four of TLUSTY with `select(Induced, dir)`.
"""
struct Induced
    wavenumber::Vector{Float64}
    T::Vector{Float64}
    logα::Matrix{Float64}
end

Base.show(io::IO, t::Induced) =
    print(io, "Induced(", length(t.wavenumber), " wavenumbers, ", length(t.T), " temperatures)")

function Base.read(path::AbstractString, ::Type{Induced}; T::AbstractVector{<:Real})
    rows = [parse.(Float64, split(l)) for l in Iterators.drop(eachline(path), CIA_HEADER) if !isempty(strip(l))]
    all(r -> length(r) == length(T) + 1, rows) || throw(ArgumentError("$path does not hold $(length(T)) temperatures"))
    Induced(first.(rows), collect(Float64, T), [log(r[j+1]) for r in rows, j in eachindex(T)])
end

# the data files of TLUSTY and their temperatures
const INDUCED_FILES = (h2h2 = ("CIA_H2H2.dat", 1000.0:1000.0:7000.0),
                       h2he = ("CIA_H2He.dat", 1000.0:1000.0:7000.0),
                       h2h = ("CIA_H2H.dat", 1000.0:500.0:2500.0),
                       hhe = ("CIA_HHe.dat", [1000.0, 1500.0, 2250.0, 3000.0:1000.0:10000.0...]))

const Collisions = NamedTuple{(:h2h2, :h2he, :h2h, :hhe),NTuple{4,Induced}}
const INDUCED_CACHE = Dict{String,Collisions}()

"""
    select(Induced, dir) -> (; h2h2, h2he, h2h, hhe)

The tables of collision-induced absorption of the pairs H₂-H₂, H₂-He, H₂-H and H-He, read once from the files
`CIA_*.dat` of `dir/data`, or `nothing` if one of them is missing.
"""
function select(::Type{Induced}, dir::AbstractString)
    paths = map(f -> joinpath(dir, "data", first(f)), INDUCED_FILES)
    all(isfile, paths) || return nothing
    get!(INDUCED_CACHE, abspath(dir)) do
        map((path, f) -> read(path, Induced; T = last(f)), paths, INDUCED_FILES)
    end
end
