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
