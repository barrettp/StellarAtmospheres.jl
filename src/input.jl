# Reading of the Fortran-style input files: the standard input (".5") deck and the keyword file.
# This is a compatibility layer; the core of the package works on `Spec` values.

"""
    Deck

The records of an input deck. By default comment records (those starting with `*` or `!`) are removed, as
the Fortran `READBF` does for the `.5` file; atomic data files are read with `comments = false`. Values are read with [`take!`](@ref), which behaves like a list-directed `READ`.
"""
mutable struct Deck
    records::Vector{String}
    pos::Int
end

function Deck(io::IO; comments::Bool = true)
    recs = String[]
    for line in eachline(io)
        comments && !isempty(line) && line[1] in ('!', '*') && continue
        push!(recs, line)
    end
    Deck(recs, 1)
end

"Split one record into list-directed values: blanks and commas separate, quotes delimit strings, `!` starts a comment."
function listvalues(record::AbstractString)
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
    take!(deck, n) -> Vector{String}

Read `n` values like a list-directed Fortran `READ`: records are consumed until `n` values have been found,
blank records are skipped and the rest of the last record is discarded. Throws `EOFError` at the end of the deck.
"""
function Base.take!(d::Deck, n::Integer)
    out = String[]
    while length(out) < n
        d.pos > length(d.records) && throw(EOFError())
        append!(out, listvalues(d.records[d.pos]))
        d.pos += 1
    end
    out[1:n]
end

Base.eof(d::Deck) = d.pos > length(d.records)

"All values of the next record that has any (like a `READ` of a whole line)."
function takerecord!(d::Deck)
    while d.pos <= length(d.records)
        v = listvalues(d.records[d.pos])
        d.pos += 1
        isempty(v) || return v
    end
    throw(EOFError())
end

parseint(s::AbstractString) = parse(Int, s)
"""
    tryparsereal(T, s)

Parse a Fortran real: `D` exponents and exponents without a letter (`9.825-20`) are accepted. Returns `nothing` on failure.
"""
function tryparsereal(::Type{T}, s::AbstractString) where {T<:Real}
    t = replace(s, r"[dD]" => "e")
    m = match(r"^([+-]?[0-9]*\.?[0-9]*)([+-][0-9]+)$", t)
    m !== nothing && (t = m.captures[1] * "e" * m.captures[2])
    tryparse(T, t)
end

function parsereal(::Type{T}, s::AbstractString) where {T<:Real}
    x = tryparsereal(T, s)
    x === nothing && throw(ArgumentError("cannot parse \`$s\` as a real number"))
    x
end
function parselogical(s::AbstractString)
    u = uppercase(strip(s, '.'))
    u in ("T", "TRUE") && return true
    u in ("F", "FALSE") && return false
    throw(ArgumentError("not a logical value: $s"))
end

# ---------------------------------------------------------------------------------------------------
# keyword file (subroutine NSTPAR)

const KEYWORD_SEPARATORS = (' ', '(', ')', '=', '*', '/', ',', '\t')

"Words of a keyword-file record, separated as in the Fortran routine `GETWRD`."
keywordwords(line::AbstractString) = filter(!isempty, split(line, KEYWORD_SEPARATORS))

"The option names of the keyword table matching `word`, which is compared with the leading characters of each name."
function matchoption(word::AbstractString)
    w = uppercase(word)
    length(w) > 6 && return nothing
    i = findfirst(n -> startswith(uppercase(string(n)), w), OPTION_NAMES)
    i === nothing ? nothing : OPTION_NAMES[i]
end

function optionvalue(name::Symbol, text::AbstractString)
    T = fieldtype(Options, name)
    try
        T === Int ? parse(Int, text) : parsereal(Float64, text)
    catch
        throw(ArgumentError("invalid value `$text` for option $(uppercase(string(name)))"))
    end
end

"""
    parse(Options, text) -> Options

Parse the contents of a TLUSTY keyword file, e.g. `"IFRYB=1, IACC=40"`. Words alternate between keyword
and value; separators are blanks, commas, `=`, `*`, `/` and parentheses. A word that is not a keyword is
skipped together with the value that follows it, as in the Fortran code.
"""
function Base.parse(::Type{Options}, text::AbstractString)
    words = String[]
    for line in eachline(IOBuffer(text))
        append!(words, keywordwords(line))
    end
    changes = Dict{Symbol,Any}()
    i = 1
    while i <= length(words)
        name = matchoption(words[i])
        if name === nothing
            i += 2                  # unknown keyword: skip it and its value
        else
            i + 1 <= length(words) || break
            changes[name] = optionvalue(name, words[i+1])
            i += 2
        end
    end
    with(Options(); changes...)
end

Base.read(path::AbstractString, ::Type{Options}) = parse(Options, read(path, String))

# ---------------------------------------------------------------------------------------------------
# the standard input deck

"""
    read(path_or_io, Spec; dir = ...) -> Spec

Read a TLUSTY standard input (`.5`) deck. The keyword file named in the deck is looked up relative to `dir`
(by default the directory of the deck) and then relative to the current directory. A deck with four numbers
on its first line describes an accretion disk, one with two numbers a stellar atmosphere.

Inputs that need further records of the deck (depth-dependent abundances are supported; wind-blanketing,
albedo, changed-level and opacity-limit tables are not yet) raise an error if they are present in the options.
"""
function Base.read(io::IO, ::Type{Spec}; dir::AbstractString = pwd())
    deck = Deck(io)
    header = listvalues(deck.records[findfirst(!isempty, deck.records)])
    object = length(header) >= 4 ? begin
        v = take!(deck, 4)
        Disk(parsereal(Float64, v[1]), parsereal(Float64, v[2]), parsereal(Float64, v[3]), parsereal(Float64, v[4]))
    end : begin
        v = take!(deck, 2)
        Star(parsereal(Float64, v[1]), parsereal(Float64, v[2]))
    end
    v = take!(deck, 2)
    lte, ltgrey = parselogical(v[1]), parselogical(v[2])
    kwfile = take!(deck, 1)[1]
    options = Options()
    if !isempty(strip(kwfile))
        candidates = (joinpath(dir, kwfile), kwfile)
        k = findfirst(isfile, candidates)
        k === nothing && throw(ArgumentError("keyword file `$kwfile` not found (looked in $dir and the current directory)"))
        options = read(candidates[k], Options)
    end
    nfread = parseint(take!(deck, 1)[1])

    # chemical elements
    nums = takerecord!(deck)
    natoms = parseint(nums[1])
    iabset = length(nums) >= 2 ? parseint(nums[2]) : 0
    pfmode = natoms < 0 ? 2 : 0
    natoms = abs(natoms)
    abundances = AbundanceSpec{Float64}[]
    for _ in 1:natoms
        v = take!(deck, 3)
        mode, abn, modpf = parseint(v[1]), parsereal(Float64, v[2]), parseint(v[3])
        profile = Float64[]
        if abn > 1e6
            profile = parsereal.(Float64, take!(deck, options.nd))
        end
        push!(abundances, AbundanceSpec(mode, abn, modpf, profile))
    end

    # explicit ions
    ions = IonSpec[]
    while !eof(deck)
        v = try
            take!(deck, 8)
        catch e
            e isa EOFError ? break : rethrow()
        end
        atom, charge, nlev, ilast, ilvlin, nonstd = (parseint(v[k]) for k in 1:6)
        label, file = v[7], v[8]
        ilast < 0 && break
        extra = nothing
        if ilast == 0
            if nonstd > 0
                w = take!(deck, 4)
                extra = UpperSum(parseint.(w)...)
            elseif nonstd < 0
                w = take!(deck, 5)
                extra = ODFSpec(parseint(w[1]), parseint(w[2]), w[3], w[4], w[5])
            end
        end
        push!(ions, IonSpec(atom, charge, nlev, ilast, ilvlin, nonstd, label, file, extra))
    end

    Spec{Float64,typeof(object)}(object, lte, ltgrey, String(strip(kwfile)), options, nfread, iabset, pfmode, abundances, ions)
end

function Base.read(path::AbstractString, ::Type{Spec}; dir::AbstractString = dirname(abspath(path)))
    open(io -> read(io, Spec; dir), path)
end
