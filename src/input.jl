# Reading of the Fortran-style input files: the standard input (".5") file and the keyword file.
# This is a compatibility layer; the core of the package works on `Spec` values.

"""
    Records

The records (lines) of an input file. By default comment records (those starting with `*` or `!`) are removed, as
the Fortran `READBF` does for the `.5` file; atomic data files are read with `comments = false`. Values are read with [`take!`](@ref), which behaves like a list-directed `READ`.
"""
mutable struct Records
    lines::Vector{String}
    pos::Int
end

function Records(io::IO; comments::Bool = true)
    recs = String[]
    for line in eachline(io)
        comments && !isempty(line) && line[1] in ('!', '*') && continue
        push!(recs, line)
    end
    Records(recs, 1)
end

"Split one record into list-directed values: blanks and commas separate, quotes delimit strings, `!` starts a comment."
function tokenize(record::AbstractString)
    vals = String[]
    i, n = firstindex(record), lastindex(record)
    while i <= n
        c = record[i]
        if c == '!' || c == '/'
            break
        elseif c == ' ' || c == '\t' || c == ','
            i = nextind(record, i)
        elseif c == '\'' || c == '"'
            j = findnext(c, record, nextind(record, i))
            j === nothing && throw(ArgumentError("unterminated string in record: $record"))
            push!(vals, record[nextind(record, i):prevind(record, j)])
            i = nextind(record, j)
        else
            j = findnext(x -> x in (' ', '\t', ',', '/', '!'), record, i)
            j === nothing && (j = n + 1)
            push!(vals, record[i:prevind(record, j)])
            i = j
        end
    end
    vals
end

"""
    take!(records, n) -> Vector{String}

Read `n` values like a list-directed Fortran `READ`: records are consumed until `n` values have been found,
blank records are skipped and the rest of the last record is discarded. Throws `EOFError` at the end of the input.
"""
function Base.take!(recs::Records, n::Integer)
    out = String[]
    while length(out) < n
        recs.pos > length(recs.lines) && throw(EOFError())
        append!(out, tokenize(recs.lines[recs.pos]))
        recs.pos += 1
    end
    out[1:n]
end

Base.eof(recs::Records) = recs.pos > length(recs.lines)

"All values of the next record that has any (like a `READ` of a whole line)."
function Base.take!(recs::Records)
    while recs.pos <= length(recs.lines)
        v = tokenize(recs.lines[recs.pos])
        recs.pos += 1
        isempty(v) || return v
    end
    throw(EOFError())
end

"""
    attempt(T, s)

Parse a Fortran real: `D` exponents and exponents without a letter (`9.825-20`) are accepted. Returns `nothing` on failure.
"""
function attempt(::Type{T}, s::AbstractString) where {T<:Real}
    t = replace(s, r"[dD]" => "e")
    m = match(r"^([+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+))([+-][0-9]+)$", t)     # the exponent follows a digit
    m !== nothing && (t = m.captures[1] * "e" * m.captures[2])
    tryparse(T, t)
end

"""
    scan(T, s)

Read a value of type `T` from a Fortran-written string: an `Int`, a `Bool` (`T`, `F`, `.TRUE.`, `.FALSE.`) or a real,
including `D` exponents and the form without `E` for three-digit exponents (`1.5-100`).
"""
scan(::Type{Int}, s::AbstractString) = parse(Int, s)
function scan(::Type{T}, s::AbstractString) where {T<:Real}
    x = attempt(T, s)
    x === nothing && throw(ArgumentError("cannot parse `$s` as a real number"))
    x
end
function scan(::Type{Bool}, s::AbstractString)
    u = uppercase(strip(s, '.'))
    u in ("T", "TRUE") && return true
    u in ("F", "FALSE") && return false
    throw(ArgumentError("not a logical value: $s"))
end

# ---------------------------------------------------------------------------------------------------
# the standard input file

"""
    read(path_or_io, Spec; dir = ..., nfreq = nothing) -> (spec, keywords)

Read a TLUSTY standard input (`.5`) file. The result is the [`Spec`](@ref) of the file and a NamedTuple with the
keywords that its keyword file sets, by their Julia names (see `parse(Keywords, text)`), so that
`spec, kw = read("model.5", Spec)` is followed by calls like `solve(spec, atoms, abund, freq; kw...)`. The keyword
file named in the input file is looked up relative to `dir` (by default the directory of the input file) and then relative to
the current directory. A file with four numbers on its first line describes an accretion disk, one with two numbers
a stellar atmosphere.

The optional records that follow the ion table are read when the keywords ask for them: the level mapping
for an old model (`ICHANG < 0`), the albedo tables (`IWINBL`) and the depth grid of the LTE-grey model
(`IDGREY`). The albedo table of `IWINBL = 1` or `2` has one value per frequency point, a number that the file
does not state; pass it as `nfreq`. The hydrogen-line limits of subroutine `OPAHST` are never read, because
`IOPHL1` and `IOPHL2` are not keywords.
"""
function Base.read(io::IO, ::Type{Spec}; dir::AbstractString = pwd(), nfreq::Union{Nothing,Integer} = nothing)
    recs = Records(io)
    header = tokenize(recs.lines[findfirst(!isempty, recs.lines)])
    object = length(header) >= 4 ? begin
        v = take!(recs, 4)
        Disk(scan(Float64, v[1]), scan(Float64, v[2]), scan(Float64, v[3]), scan(Float64, v[4]))
    end : begin
        v = take!(recs, 2)
        Star(scan(Float64, v[1]), scan(Float64, v[2]))
    end
    v = take!(recs, 2)
    lte, ltgrey = scan(Bool, v[1]), scan(Bool, v[2])
    kwfile = take!(recs, 1)[1]
    kw = (;)
    if !isempty(strip(kwfile))
        candidates = (joinpath(dir, kwfile), kwfile)
        k = findfirst(isfile, candidates)
        k === nothing && throw(ArgumentError("keyword file `$kwfile` not found (looked in $dir and the current directory)"))
        kw = parse(Keywords, read(candidates[k], String))
    end
    nfread = scan(Int, take!(recs, 1)[1])

    # chemical elements
    nums = take!(recs)
    natoms = scan(Int, nums[1])
    iabset = length(nums) >= 2 ? scan(Int, nums[2]) : 0
    pfmode = natoms < 0 ? 2 : 0
    natoms = abs(natoms)
    abundances = AbundanceSpec{Float64}[]
    for _ in 1:natoms
        v = take!(recs, 3)
        mode, abn, modpf = scan(Int, v[1]), scan(Float64, v[2]), scan(Int, v[3])
        profile = Float64[]
        if abn > DEPTH_DEPENDENT
            profile = scan.(Float64, take!(recs, resolve(kw, :nd)))
        end
        push!(abundances, AbundanceSpec(mode, abn, modpf, profile))
    end

    # explicit ions
    ions = IonSpec[]
    while !eof(recs)
        v = try
            take!(recs, 8)
        catch e
            e isa EOFError ? break : rethrow()
        end
        atom, charge, nlev, ilast, ilvlin, nonstd = (scan(Int, v[k]) for k in 1:6)
        label, file = v[7], v[8]
        ilast < 0 && break
        ltion = ilast == 0 && nlev < 0
        ltion && (nlev = -nlev)
        extra = nothing
        if ilast == 0
            if nonstd > 0
                w = take!(recs, 4)
                extra = UpperSum(scan.(Int, w)...)
            elseif nonstd < 0
                w = take!(recs, 5)
                extra = ODFSpec(scan(Int, w[1]), scan(Int, w[2]), w[3], w[4], w[5])
            end
        end
        push!(ions, IonSpec(atom, charge, nlev, ilast, ilvlin, nonstd, label, file, extra, ltion))
    end

    spec = Spec(object, lte, ltgrey, String(strip(kwfile)), nfread, iabset, pfmode, abundances, ions)
    (spec = complete!(recs, spec, kw; nfreq), keywords = kw)
end

# The optional records that follow the ion table, in the order in which INITIA reads them:
#   CHANGE   - nlevel records, if ICHANG < 0 and the model is not LTE-grey;
#   OPAHST   - never read: its switches IOPHL1/IOPHL2 are not keywords in this version of the code and stay 0;
#   albedos  - if IWINBL = 1, 2 or 3;
#   LTEGR(D) - depth grid, if LTGREY and IDGREY asks for one.
function complete!(recs::Records, spec::Spec, kw::NamedTuple; nfreq::Union{Nothing,Integer} = nothing)
    nd = resolve(kw, :nd)
    changes = LevelChange{Float64}[]
    if !spec.ltgrey && resolve(kw, :change) === :detailed
        for _ in 1:count(spec, Levels())
            v = take!(recs, 7)
            push!(changes, LevelChange(scan.(Int, v[1:6])..., scan(Float64, v[7])))
        end
    end

    blanketing = nothing
    mode = resolve(kw, :Trad) != 0 ? nothing : resolve(kw,
        :windblanketing)     # irradiation turns the wind blanketing off
    if mode === :albedo || mode === :irradiation
        nfreq === nothing && throw(ArgumentError(
            "the input file has windblanketing = :$mode: its albedo table has one value for every frequency point,
                so the number " *
            "of frequencies must be passed as read(…, Spec; nfreq = …)"))
        albedo = scan.(Float64, take!(recs, nfreq))
        blanketing = WindBlanketing(mode, albedo, (0.0, 0.0, 0.0), Tuple{Int,Int,Float64}[])
    elseif mode === :constants
        c = scan.(Float64, take!(recs, 3))
        nummod = scan(Int, take!(recs, 1)[1])
        ranges = Tuple{Int,Int,Float64}[]
        for _ in 1:nummod
            v = take!(recs, 3)
            push!(ranges, (scan(Int, v[1]), scan(Int, v[2]), scan(Float64, v[3])))
        end
        blanketing = WindBlanketing(mode, Float64[], (c[1], c[2], c[3]), ranges)
    end

    grid = nothing
    if spec.ltgrey
        idepth = resolve(kw, :depthmode)
        n = if spec.object isa Disk
            idepth in (:depths, :columnmass, :bottom, :divided) ? 1 : idepth === :range ? 2 : 0
        else
            idepth === :limits ? 3 : idepth === :depths ? nd : 0
        end
        n > 0 && (grid = DepthGrid(idepth, scan.(Float64, take!(recs, n))))
    end

    Spec(spec.object, spec.lte, spec.ltgrey, spec.keywordfile, spec.nfread, spec.iabset, spec.pfmode,
         spec.abundances, spec.ions, changes, blanketing, grid)
end

"The value of the keyword `name` (a Julia name) in `kw`, or its default."
resolve(kw::NamedTuple, name::Symbol) = get(kw, name, KEYWORD_DEFAULTS[name])

function Base.read(path::AbstractString, ::Type{Spec}; dir::AbstractString = dirname(abspath(path)), kw...)
    open(io -> read(io, Spec; dir, kw...), path)
end
