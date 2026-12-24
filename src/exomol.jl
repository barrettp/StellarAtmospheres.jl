# The partition functions of ExoMol that Synspec takes for the molecules of its lines (`EXOPF`), in the files of the
# directory data/EXOMOL.

# the files and the Tsuji indices of their molecules
const EXOMOL_SPECIES = ("AlO" => 134, "C2" => 8, "CH" => 5, "CN" => 7, "CO" => 6, "CS" => 20, "CaH" => 34,
    "CaO" => 179, "CrH" => 198, "FeH" => 214, "H2" => 2, "HCl" => 36, "HF" => 33, "MgH" => 32, "MgO" => 126, "N2" => 9,
    "NH" => 12, "NO" => 11, "NS" => 23, "NaH" => 122, "OH" => 4, "PH" => 148, "SH" => 16, "SiH" => 17, "SiO" => 25,
    "SiS" => 28, "TiH" => 315, "TiO" => 29, "VO" => 30, "H2O" => 3, "H2S" => 57, "CO2" => 44)

"""
    ExomolTable

The partition functions of ExoMol of up to 32 molecules, each a table in the temperature. `read(dir, ExomolTable)` reads
those of the files `<molecule>.pf` of the directory `dir`, which has the temperature and the partition function on each
line.
"""
struct ExomolTable
    T::Dict{Int,Vector{Float64}}          # by Tsuji index
    U::Dict{Int,Vector{Float64}}
end

ExomolTable() = ExomolTable(Dict{Int,Vector{Float64}}(), Dict{Int,Vector{Float64}}())

Base.length(t::ExomolTable) = length(t.T)
Base.isempty(t::ExomolTable) = isempty(t.T)
Base.show(io::IO, t::ExomolTable) = print(io, "ExomolTable(", length(t), " molecules)")

function Base.read(dir::AbstractString, ::Type{ExomolTable})
    table = ExomolTable()
    for (name, tsuji) in EXOMOL_SPECIES
        path = joinpath(dir, name * ".pf")
        isfile(path) || continue
        T, U = Float64[], Float64[]
        for record in eachline(path)
            fields = split(record)
            length(fields) >= 2 || continue
            push!(T, parse(Float64, fields[1]))
            push!(U, parse(Float64, fields[2]))
        end
        isempty(T) && continue
        issorted(T) || throw(ArgumentError("the temperatures of $path must ascend"))
        table.T[tsuji], table.U[tsuji] = T, U
    end
    table
end

# Synspec takes the line of the file for the whole kelvins of the temperature
function lookup(::Tlusty208, T::Vector{Float64}, U::Vector{Float64}, t::Real)
    k = searchsortedlast(T, floor(t))
    k == 0 ? 0.0 : U[k]
end
function lookup(::Corrected, T::Vector{Float64}, U::Vector{Float64}, t::Real)
    k = searchsortedlast(T, t)
    k == 0 && return 0.0
    k == length(T) && return U[k]
    w = (t - T[k]) / (T[k+1] - T[k])
    (1 - w) * U[k] + w * U[k+1]
end

"""
    partition(table::ExomolTable, irwin, tsuji, T) -> u

The partition function of ExoMol of the molecule with the Tsuji index `tsuji`, or 0 where there is none. Above the
temperatures of its table it follows that of Irwin from the last value.
"""
function partition(t::ExomolTable, irwin::IrwinTable, tsuji::Integer, T::Real)
    haskey(t.T, tsuji) || return 0.0
    Ts, U = t.T[tsuji], t.U[tsuji]
    T <= Ts[end] && return lookup(behaviour(), Ts, U, T)
    last = partition(irwin, tsuji, Ts[end])[1]
    last > 0 ? U[end] / last * partition(irwin, tsuji, T)[1] : 0.0
end

const EXOMOL_CACHE = Dict{String,ExomolTable}()

# the tables of the directory dir/data/EXOMOL, read once
function exomol(dir::AbstractString)
    path = abspath(joinpath(dir, "data", "EXOMOL"))
    get!(() -> read(path, ExomolTable), EXOMOL_CACHE, path)
end
