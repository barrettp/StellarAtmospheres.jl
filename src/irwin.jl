"""
    IrwinTable

Polynomial partition functions of Irwin (1981, ApJS 45, 621): `ln U = a₁ + a₂ ln T + … + a₆ (ln T)⁵` for the
neutral, once and twice ionized species of the first 92 elements, in the data file `irwin_orig.dat` or
`irwin_bc.dat` (`irwtab`) that comes with TLUSTY. The table `coef[k, stage, atom]` has the six coefficients.
"""
struct IrwinTable
    coef::Array{Float64,3}
    molecule::Dict{Int,Vector{Float64}}
end

"Tsuji index of the molecule of each row of the molecular part of the Irwin data file (`INDTSU` of `MPARTF`); zero rows are not used."
const IRWIN_TSUJI = [2, 5, 12, 4, 8, 7, 6, 9, 11, 10, 29, 50, 59, 46, 133, 52, 19, 13, 42, 38, 39, 37, 44, 36, 14, 118, 33, 3, 16,
    57, 32, 49, 60, 54, 41, 107, 304, 148, 152, 153, 155, 303, 17, 24, 25, 28, 51, 112, 119, 102, 0, 21, 15, 43, 22, 478, 64, 47,
    65, 414, 61, 191, 62, 109, 40, 66, 214, (0 for _ in 68:187)..., 30, (0 for _ in 189:324)...]

"""
    read(path, IrwinTable) -> IrwinTable

Read an Irwin data file (as `MPARTF` does): the atomic part, and the molecular part in which each row is identified by
the Tsuji index of [`IRWIN_TSUJI`](@ref).
"""
function Base.read(path::AbstractString, ::Type{IrwinTable})
    coef = zeros(6, 3, 92)
    lines = readlines(path)
    k = 3                                    # two header lines
    for j in 1:92, i in 1:3
        j == 1 && i == 3 && continue
        f = split(lines[k])
        k += 1
        coef[:, i, j] = parse.(Float64, replace.(f[2:7], r"[dD]" => "e"))
    end
    k += 3                                   # three rows that are skipped
    molecule = Dict{Int,Vector{Float64}}()
    for (row, i) in enumerate(k:min(length(lines), k + length(IRWIN_TSUJI) - 1))
        isempty(strip(lines[i])) && break
        tsuji = IRWIN_TSUJI[row]
        tsuji > 0 && (molecule[tsuji] = parse.(Float64, replace.(split(lines[i])[2:7], r"[dD]" => "e")))
    end
    IrwinTable(coef, molecule)
end

"""
    partition(table, tsuji, T) -> (u, dulog)

Partition function and `d ln u / d ln T` of the molecule with the Tsuji index `tsuji` (2 is H₂) from the molecular
part of the Irwin table (`MPARTF` with `indmol > 0`); 1 and 0 above 16000 K.
"""
function partition(t::IrwinTable, tsuji::Integer, T::Real)
    T < 1000 && throw(ArgumentError("Irwin partition functions need T ≥ 1000 K"))
    (T > 16000 || !haskey(t.molecule, tsuji)) && return (T > 16000 ? 1.0 : 0.0, 0.0)
    a = t.molecule[tsuji]
    tl = log(T)
    ulog = a[1] + tl * (a[2] + tl * (a[3] + tl * (a[4] + tl * (a[5] + tl * a[6]))))
    dulog = a[2] + tl * (a[3] * 2 + tl * (a[4] * 3 + tl * (a[5] * 4 + tl * (a[6] * 5))))
    (exp(ulog), dulog)
end

const IRWIN_GROUND = (2, 1, 2, 1, 6, 9, 4, 9, 6, 1, 2, 1, 6, 9, 4, 9, 6, 1, 10, 21, 28, 25, 6, 25, 28, 21, 10, 21)

"""
    partition(table, atom, stage, T) -> (u, dulog)

Partition function `u` and `d ln u / d ln T` of the species `atom`, `stage` (1 neutral, 2 once ionized, 3 twice) at
temperature `T` (`MPARTF`). Above 16000 K, where the tables end, `u` is the statistical weight of the ground state
(for the lighter elements) and `dulog` is zero.
"""
function partition(t::IrwinTable, atom::Integer, stage::Integer, T::Real)
    T < 1000 && throw(ArgumentError("Irwin partition functions need T ≥ 1000 K"))
    if T > 16000
        u = atom <= 28 && stage <= atom ? Float64(IRWIN_GROUND[atom-stage+1]) : 1.0
        return (u, 0.0)
    end
    (1 <= atom <= 92 && 1 <= stage <= 3) || throw(ArgumentError("no Irwin partition function for atom $atom, stage $stage"))
    a = @view t.coef[:, stage, atom]
    tl = log(T)
    ulog = a[1] + tl * (a[2] + tl * (a[3] + tl * (a[4] + tl * (a[5] + tl * a[6]))))
    atom == 5 && stage == 3 && (ulog = 1.0)
    dulog = a[2] + tl * (a[3] * 2 + tl * (a[4] * 3 + tl * (a[5] * 4 + tl * (a[6] * 5))))
    (exp(ulog), dulog)
end

const IRWIN_CACHE = Dict{String,IrwinTable}()

"""
    select(dir, irwtab) -> Union{IrwinTable,Nothing}

The Irwin table of the data file `data/irwin_orig.dat` (`irwtab == 0`) or `data/irwin_bc.dat` in the directory
`dir`, or `nothing` if the file does not exist. Tables are cached by path.
"""
function select(dir::AbstractString, irwtab::Integer)
    path = abspath(joinpath(dir, "data", irwtab == 0 ? "irwin_orig.dat" : "irwin_bc.dat"))
    isfile(path) || return nothing
    get!(() -> read(path, IrwinTable), IRWIN_CACHE, path)
end
