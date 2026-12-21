# The data files of the iron-peak ions that TLUSTY samples (`ISPODF ≥ 1`): the energy levels of the ion with their line
# broadening constants (the `.gam` file of Kurucz) and its line list (the `.lin` file). The superlevels of these levels and
# the cross-sections of the lines are made from them in superlevels.jl.

const IRON_LEVEL_FIELDS = (j = 9:12, E = 17:29, A = 48:56, S = 57:65, W = 66:74)       # FORMAT 171 of LEVCD
const IRON_HEADER_FIELDS = (even = 21:26, odd = 39:44)                                  # FORMAT 170
const IRON_LINE_FIELDS = (λ = 1:11, loggf = 12:18, even = 19:22, odd = 23:26, flag = 27:27)   # FORMAT 180 of INKUL

"""
    ParityLevels{R}

The levels of one parity of an iron-peak ion, in the order of its `.gam` file: the statistical weights `g` (2J + 1), the
energies `E` in cm⁻¹ (always positive; `observed` is false where the file gives a negative value, a calculated one) and
the radiative, Stark and van der Waals broadening constants `A`, `S` and `W`.
"""
struct ParityLevels{R<:Real}
    g::Vector{R}
    E::Vector{R}
    observed::Vector{Bool}
    A::Vector{R}
    S::Vector{R}
    W::Vector{R}
end

"""
    IronLevels{R}

The `even` and `odd` levels of an iron-peak ion, from its `.gam` file.
"""
struct IronLevels{R<:Real}
    even::ParityLevels{R}
    odd::ParityLevels{R}
end

"""
    IronLines{R}

The line list of an iron-peak ion: the wavelengths `λ` in nm, `log gf`, the numbers of the even and the odd level of each
line in the `.gam` file, and the flag of the line (`1`: a line between calculated levels, as the Kurucz list marks it).
"""
struct IronLines{R<:Real}
    λ::Vector{R}
    loggf::Vector{R}
    even::Vector{Int32}
    odd::Vector{Int32}
    flag::Vector{Int8}
end

Base.length(l::IronLines) = length(l.λ)

"""
    IronData{R}

The data of an iron-peak ion for opacity sampling: its `levels`, its `lines` and the energy `bands` (cm⁻¹, upper limits)
of the superlevels of each parity, which the atomic data file gives.
"""
struct IronData{R<:Real}
    levels::IronLevels{R}
    lines::IronLines{R}
    bands::Tuple{Vector{R},Vector{R}}
end

Base.show(io::IO, d::IronData) = print(io, "IronData(", length(d.levels.even.E), " even and ", length(d.levels.odd.E),
    " odd levels, ", length(d.lines), " lines, ", length(d.bands[1]), " + ", length(d.bands[2]), " superlevels)")

# the number written in a field of a line of bytes, as an integer and the number of digits after its point
function scan(bytes::AbstractVector{UInt8}, first::Integer, last::Integer)
    value, sign, point, seen = 0, 1, 0, false
    for i in first:min(last, length(bytes))
        c = bytes[i]
        if c == UInt8('-')
            sign = -1
        elseif c == UInt8('.')
            point = 1
        elseif UInt8('0') <= c <= UInt8('9')
            value = 10value + (c - UInt8('0'))
            point > 0 && (point += 1)
            seen = true
        end
    end
    seen ? (sign * value, max(point - 1, 0)) : (0, 0)
end

# the real number of the field: an integer over a power of ten, which is the correctly rounded value
function decimal(::Type{R}, bytes::AbstractVector{UInt8}, range::AbstractUnitRange) where {R<:Real}
    v, d = scan(bytes, first(range), last(range))
    R(v) / R(10)^d
end

integer(bytes::AbstractVector{UInt8}, range::AbstractUnitRange) = first(scan(bytes, first(range), last(range)))

# a number with an exponent, as Fortran writes it with E9.2
function number(::Type{R}, line::AbstractString, range::AbstractUnitRange) where {R<:Real}
    s = strip(SubString(line, first(range), min(last(range), lastindex(line))))
    isempty(s) ? zero(R) : R(parse(Float64, s))
end

"""
    read(path, IronLevels, R = Float64)

The levels of an iron-peak ion from its `.gam` file (`FIODF1`, read by `LEVCD`): a header with the numbers of even and odd
levels, and a record for each level with its angular momentum, energy and broadening constants.
"""
function Base.read(path::AbstractString, ::Type{IronLevels}, ::Type{R} = Float64) where {R<:Real}
    lines = readlines(path)
    isempty(lines) && throw(ArgumentError("$path is empty"))
    nev = parse(Int, strip(lines[1][IRON_HEADER_FIELDS.even]))
    nod = parse(Int, strip(lines[1][IRON_HEADER_FIELDS.odd]))
    length(lines) >= 1 + nev + nod || throw(ArgumentError("$path has fewer than the $(nev + nod) levels of its header"))
    function parity(range)
        n = length(range)
        g, E, observed, A, S, W = zeros(R, n), zeros(R, n), falses(n), zeros(R, n), zeros(R, n), zeros(R, n)
        for (i, k) in enumerate(range)
            line = lines[k]
            g[i] = 2 * number(R, line, IRON_LEVEL_FIELDS.j) + 1
            e = number(R, line, IRON_LEVEL_FIELDS.E)
            E[i], observed[i] = abs(e), e >= 0
            A[i] = number(R, line, IRON_LEVEL_FIELDS.A)
            S[i] = number(R, line, IRON_LEVEL_FIELDS.S)
            W[i] = number(R, line, IRON_LEVEL_FIELDS.W)
        end
        ParityLevels{R}(g, E, observed, A, S, W)
    end
    IronLevels{R}(parity(2:1+nev), parity(2+nev:1+nev+nod))
end

"""
    read(path, IronLines, R = Float64)

The line list of an iron-peak ion from its `.lin` file (`FIODF2`, read by `INKUL`), which ends at the first record that
cannot be read.
"""
function Base.read(path::AbstractString, ::Type{IronLines}, ::Type{R} = Float64) where {R<:Real}
    bytes = read(path)
    n = count(==(UInt8('\n')), bytes) + (isempty(bytes) || last(bytes) == UInt8('\n') ? 0 : 1)
    λ, loggf = Vector{R}(undef, n), Vector{R}(undef, n)
    even, odd, flag = Vector{Int32}(undef, n), Vector{Int32}(undef, n), Vector{Int8}(undef, n)
    k, start = 0, 1
    while start <= length(bytes)
        stop = something(findnext(==(UInt8('\n')), bytes, start), length(bytes) + 1)
        stop - start >= last(IRON_LINE_FIELDS.flag) || break           # a record too short to read ends the list (END=20)
        record = @view bytes[start:stop-1]
        k += 1
        λ[k] = decimal(R, record, IRON_LINE_FIELDS.λ)
        loggf[k] = decimal(R, record, IRON_LINE_FIELDS.loggf)
        even[k] = integer(record, IRON_LINE_FIELDS.even)
        odd[k] = integer(record, IRON_LINE_FIELDS.odd)
        flag[k] = integer(record, IRON_LINE_FIELDS.flag)
        start = stop + 1
    end
    resize!.((λ, loggf, even, odd, flag), k)
    IronLines{R}(λ, loggf, even, odd, flag)
end

"""
    read(gam, lin, IronData; bands)

The levels (`gam`, the file of `FIODF1`) and lines (`lin`, `FIODF2`) of an iron-peak ion, with the energy `bands` of its
superlevels, the upper limits in cm⁻¹ of the even and of the odd ones as `AtomicData` has them.
"""
function Base.read(gam::AbstractString, lin::AbstractString, ::Type{IronData};
                   bands::Tuple{AbstractVector{R},AbstractVector{R}}) where {R<:Real}
    levels, lines = read(gam, IronLevels, R), read(lin, IronLines, R)
    all(l -> 1 <= l <= length(levels.even.E), lines.even) && all(l -> 1 <= l <= length(levels.odd.E), lines.odd) ||
        throw(ArgumentError("$lin has a line to a level that $gam does not have"))
    IronData{R}(levels, lines, (collect(R, bands[1]), collect(R, bands[2])))
end

"""
    IronSections{R}

The cross-sections of the iron lines of a model, the result of [`blanket`](@ref). `depths` are the depths at which they are
computed (`JIDR`) and `index` and `weight` those that interpolate them to every depth (`JIDI` and `XJID`): the logarithm of
the cross-section at depth d is `weight[d] log σ[index[d]] + (1 - weight[d]) log σ[index[d]+1]`. `transitions` are the
transitions between superlevels that have lines, `range` the points of the grid that each line reaches, and `σ` the logarithms
of its cross-section at the depths, for each of these points. `oscillator` has the oscillator strength that the collisions
of each transition between superlevels use (`OSC0`), `wop` the occupation probabilities of the levels of each ion at every
depth, and `omega` the collision strength of each transition between them (`OMECOL`), at the effective temperature `teff`.
"""
struct IronSections{R<:Real}
    depths::Vector{Int}
    index::Vector{Int}
    weight::Vector{Float64}
    transitions::Vector{Int}
    range::Vector{UnitRange{Int}}
    σ::Vector{Matrix{R}}
    oscillator::Dict{Int,Float64}
    wop::Dict{Int,Matrix{Float64}}
    lines::Dict{Int,Int}
    omega::Dict{Int,Float64}
    teff::Float64
end

Base.show(io::IO, f::IronSections) = print(io, "IronSections(", length(f.transitions), " transitions, ", sum(length, f.range; init = 0),
    " cross-sections at ", length(f.depths), " depths)")
