"""
    IrwinTable

Polynomial partition functions of Irwin (1981, ApJS 45, 621): `ln U = a₁ + a₂ ln T + … + a₆ (ln T)⁵` for the
neutral, once and twice ionized species of the first 92 elements, in the data file `irwin_orig.dat` or
`irwin_bc.dat` (`irwtab`) that comes with TLUSTY. The table `coef[k, stage, atom]` has the six coefficients.
"""
struct IrwinTable
    coef::Array{Float64,3}
    molecule::Dict{Int,Vector{Float64}}
    rows::Vector{Vector{Float64}}         # of the molecular part, in the order of the file
end

"Tsuji index of the molecule of each row of the molecular part of the Irwin data file (`INDTSU` of `MPARTF`); zero rows are not used."
const IRWIN_TSUJI = [2, 5, 12, 4, 8, 7, 6, 9, 11, 10, 29, 50, 59, 46, 133, 52, 19, 13, 42, 38, 39, 37, 44, 36, 14, 118, 33, 3, 16,
    57, 32, 49, 60, 54, 41, 107, 304, 148, 152, 153, 155, 303, 17, 24, 25, 28, 51, 112, 119, 102, 0, 21, 15, 43, 22, 478, 64, 47,
    65, 414, 61, 191, 62, 109, 40, 66, 214, (0 for _ in 68:187)..., 30, (0 for _ in 189:324)...]

"""
Row of the molecular part of the Irwin data file of the molecule with each Tsuji index, as Synspec maps them (`IRWIND`
of `irwpf`); zero where there is none. It reaches many more rows than [`IRWIN_TSUJI`](@ref) of TLUSTY.
"""
const IRWIN_ROWS = [0, 1, 28, 4, 2, 7, 6, 5, 8, 10, 9, 3, 18, 25, 53, 29, 43, 0, 17, 153, 52, 55, 167, 44, 45, 182,
    74, 46, 11, 187, 201, 31, 27, 99, 209, 24, 22, 20, 21, 65, 35, 19, 54, 23, 0, 14, 58, 0, 32, 12, 47, 16, 0, 34, 0,
    0, 30, 0, 13, 33, 61, 63, 292, 57, 59, 66, 272, 0, 94, 175, 226, 286, 0, 0, 0, 176, 227, 287, 0, 0, 0, 96, 0, 177,
    0, 267, 228, 288, 0, 0, 0, 0, 93, 147, 162, (0 for _ in 1:5)..., 0, 50, 0, 0, 0, 0, 36, 0, 64, 0, 0, 48, 0, 0,
    148, 0, 0, 26, 49, 70, 178, 97, 170, 229, 0, 180, 268, 230, 0, 289, 0, 0, 15, 181, 0, 269, (0 for _ in 1:4)..., 0,
    0, 0, 231, 0, 290, 0, 38, 0, 0, 152, 39, 40, 0, 41, 232, 0, 291, 0, 0, 0, 0, 0, 75, 154, 0, 0, 0, 183, 0, 0, 0, 0,
    0, 0, 98, 184, 234, 185, 270, 0, 0, 0, 186, 0, 0, 271, 235, 0, 0, 62, 0, 0, 0, 0, 0, 0, 101, 0, 188, 0, 0, 0, 0,
    0, 102, 189, (0 for _ in 1:3)..., 236, 0, 294, 67, 0, 190, 0, 0, 0, 295, 0, 0, 104, 191, 237, 0, 105, 192, 274,
    238, 296, 112, 245, 303, 113, 199, 0, 278, 246, 0, 304, 0, 0, 0, 0, 200, 0, 0, 279, 247, 0, 305, 0, 0, 172,
    (0 for _ in 1:5)..., 0, 120, 122, 208, 0, 282, 255, 0, 312, 0, (0 for _ in 1:7)..., 283, 256, 0,
    (0 for _ in 1:10)..., 275, 194, 108, 241, 299, 202, 0, 68, 69, 71, 72, 73, 42, 37, 76, 77, 78, 79, 80, 81, 82, 83,
    92, 95, 100, 103, 106, 107, 109, 110, 111, 114, 115, 116, 117, 118, 119, 121, 123, 124, 125, 126, 127, 128, 129,
    149, 150, 151, 155, 156, 157, 158, 159, 163, 164, 165, 166, 168, 169, 170, 171, 193, 195, 196, 197, 198, 203, 204,
    205, 206, 207, 210, 211, 212, 213, 214, 215, 216, 217, 218, 225, 233, 239, 240, 242, 243, 244, 248, 249, 250, 251,
    252, 253, 254, 257, 258, 259, 260, 262, 262, 263, 264, 265, 266, 273, 276, 277, 280, 282, 284, 285, 293, 297, 298,
    300, 301, 302, 306, 307, 308, 309, 310, 311, 60, 313, 314, 315, 316, 317, 318, 319, 320, 321, 322, 323, 324, 84,
    85, 86, 87, 88, 89, 90, 91, 130, 131, 132, 133, 134, 135, 136, 137, 138, 139, 140, 141, 142, 143, 144, 145, 146,
    160, 161, 173, 174, 210, 220, 221, 222, 223, 224, (0 for _ in 1:16)..., 56]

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
    rows = Vector{Float64}[]
    for (row, i) in enumerate(k:min(length(lines), k + length(IRWIN_TSUJI) - 1))
        isempty(strip(lines[i])) && break
        push!(rows, parse.(Float64, replace.(split(lines[i])[2:7], r"[dD]" => "e")))
        tsuji = IRWIN_TSUJI[row]
        tsuji > 0 && (molecule[tsuji] = last(rows))
    end
    IrwinTable(coef, molecule, rows)
end

const VO_MOLECULE = 30                     # its Tsuji index

# the coefficients of a molecule, or nothing; TLUSTY takes for VO the row of CrO, the one below
coefficients(::Tlusty, t::IrwinTable, tsuji::Integer) = get(t.molecule, tsuji, nothing)
function coefficients(::Corrected, t::IrwinTable, tsuji::Integer)
    tsuji == VO_MOLECULE && haskey(t.molecule, tsuji) && IRWIN_ROWS[tsuji] <= length(t.rows) && return t.rows[IRWIN_ROWS[tsuji]]
    get(t.molecule, tsuji, nothing)
end

"""
    partition(table, tsuji, T) -> (u, dulog)

Partition function and `d ln u / d ln T` of the molecule with the Tsuji index `tsuji` (2 is H₂) from the molecular
part of the Irwin table (`MPARTF` with `indmol > 0`); 1 and 0 above 16000 K, and 0 for a molecule that the table has
not. With [`Tlusty208`](@ref), VO has the function of CrO, as TLUSTY gives it.
"""
function partition(t::IrwinTable, tsuji::Integer, T::Real)
    T < 1000 && throw(ArgumentError("Irwin partition functions need T ≥ 1000 K"))
    T > IRWIN_LIMIT && return (1.0, 0.0)
    a = coefficients(behaviour(), t, tsuji)
    a === nothing && return (0.0, 0.0)
    tl = log(T)
    ulog = a[1] + tl * (a[2] + tl * (a[3] + tl * (a[4] + tl * (a[5] + tl * a[6]))))
    dulog = a[2] + tl * (a[3] * 2 + tl * (a[4] * 3 + tl * (a[5] * 4 + tl * (a[6] * 5))))
    (exp(ulog), dulog)
end

"""
    remap(table, rows) -> IrwinTable

The table with the molecules in the `rows` of the data file by their Tsuji indices, such as [`IRWIN_ROWS`](@ref).
"""
remap(t::IrwinTable, rows::AbstractVector{<:Integer}) =
    IrwinTable(t.coef, Dict(tsuji => t.rows[row] for (tsuji, row) in enumerate(rows) if 0 < row <= length(t.rows)), t.rows)

const IRWIN_LIMIT = 16000                   # K, where the tables of atoms and molecules end

const IRWIN_GROUND = (2, 1, 2, 1, 6, 9, 4, 9, 6, 1, 2, 1, 6, 9, 4, 9, 6, 1, 10, 21, 28, 25, 6, 25, 28, 21, 10, 21)

"""
    partition(table, atom, stage, T; extrapolate = false) -> (u, dulog)

Partition function `u` and `d ln u / d ln T` of the species `atom`, `stage` (1 neutral, 2 once ionized, 3 twice) at
temperature `T` (`MPARTF`). Above 16000 K, where the tables end, `u` is the statistical weight of the ground state
(for the lighter elements) and `dulog` is zero; with `extrapolate = true` they are those of the fits of the tables.
"""
function partition(t::IrwinTable, atom::Integer, stage::Integer, T::Real; extrapolate::Bool = false)
    T < 1000 && throw(ArgumentError("Irwin partition functions need T ≥ 1000 K"))
    if T > IRWIN_LIMIT && !extrapolate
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
const IRWIN_FILES = (original = "irwin_orig.dat", improved = "irwin_bc.dat")

"""
    select(dir, irwtab) -> Union{IrwinTable,Nothing}

The Irwin table of the data file `data/irwin_orig.dat` (`irwtab = :original`) or `data/irwin_bc.dat` (`:improved`) in
the directory
`dir`, or `nothing` if the file does not exist. Tables are cached by path.
"""
function select(dir::AbstractString, irwtab::Symbol)
    path = abspath(joinpath(dir, "data", IRWIN_FILES[admit(:irwintable, irwtab)]))
    isfile(path) || return nothing
    get!(() -> read(path, IrwinTable), IRWIN_CACHE, path)
end
