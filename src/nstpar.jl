include("keywords.jl")

"The position in [`KEYWORDS`](@ref) of every keyword, by its Julia name and by its lowercase Fortran name."
const KEYWORD_INDEX = Dict{Symbol,Int}(
    s => i for (i, k) in enumerate(KEYWORDS) for s in (k[1], k[2]))

"For the keywords whose numbers in a keyword file stand for a name or for `nothing`: these, from the number 0 up."
const KEYWORD_NAMES = (; hydrogenprofile = (nothing, :lemke, :tremblay), molecules = (false, true))

# the value of a keyword that the number v of a keyword file stands for
denote(keyword::Symbol, v::Real) = haskey(KEYWORD_NAMES, keyword) ? KEYWORD_NAMES[keyword][v+1] : v

"The default value of every keyword, by Julia name (the defaults of `NSTPAR`)."
const KEYWORD_DEFAULTS = Dict{Symbol,Union{Real,Symbol,Nothing}}(k[2] => denote(k[2], k[4]) for k in KEYWORDS)

const KEYWORD_SEPARATORS = (' ', '(', ')', '=', '*', '/', ',', '\t')

"Words of a keyword-file record, separated as in the Fortran routine `GETWRD`."
separate(line::AbstractString) = filter(!isempty, split(line, KEYWORD_SEPARATORS))

"The entry of [`KEYWORDS`](@ref) that `word` matches, which is compared with the leading characters of each Fortran keyword."
function identify(word::AbstractString)
    w = uppercase(word)
    length(w) > 6 && return nothing
    i = findfirst(k -> startswith(uppercase(string(k[1])), w), KEYWORDS)
    i === nothing ? nothing : KEYWORDS[i]
end

function extract(k::Tuple, text::AbstractString)
    try
        denote(k[2], k[3] === Int ? parse(Int, text) : scan(Float64, text))
    catch
        throw(ArgumentError("invalid value `$text` for keyword $(uppercase(string(k[1])))"))
    end
end

"""
    Keywords

The tag of the keywords of a TLUSTY keyword file: `parse(Keywords, text)` reads them.
"""
struct Keywords end

"""
    parse(Keywords, text) -> NamedTuple

Parse the contents of a TLUSTY keyword file, e.g. `"IFRYB=1, IACC=40"`, into the keywords that it sets, by
their Julia names: `(rybicki = 1, kantorovich = 40)`. Words alternate between keyword and value; separators are
blanks, commas, `=`, `*`, `/` and parentheses. A word that is not a keyword is skipped together with the value that
follows it, as in the Fortran code, and a keyword that occurs twice has its last value. `IHYDPR` = 0, 1 and 2 give
`hydrogenprofile` = `nothing`, `:lemke` and `:tremblay`, and `IFMOL` = 0 and 1 give `molecules` = `false` and `true`. The
result can be passed
to the functions that take keyword arguments, `solve(spec, atoms, abund, freq; parse(Keywords, text)...)`; they ignore
the keywords that they do not use. The table of keywords, with the defaults, is [`KEYWORDS`](@ref).
"""
function Base.parse(::Type{Keywords}, text::AbstractString)
    words = String[]
    for line in eachline(IOBuffer(text))
        append!(words, separate(line))
    end
    found = Pair{Symbol,Union{Real,Symbol,Nothing}}[]
    i = 1
    while i <= length(words)
        k = identify(words[i])
        if k === nothing
            i += 2                  # unknown keyword: skip it and its value
        else
            i + 1 <= length(words) || break
            v = extract(k, words[i+1])
            j = findfirst(p -> first(p) == k[2], found)
            j === nothing ? push!(found, k[2] => v) : (found[j] = k[2] => v)
            i += 2
        end
    end
    (; found...)
end

# ---------------------------------------------------------------------------------------------------
# rules of NSTPAR that more than one function applies

# a frequency below this value is a multiple of the unit of its keyword
const FREQUENCY_LIMIT = 1e6
const FREQUENCY_UNIT_CONTINUUM = 1e15
const FREQUENCY_UNIT_LINE = 1e13
const FREQUENCY_LYMAN = 3.288e15       # the lowest value of the maximum line frequency, in Hz
const FREQUENCY_UNIT_TEFF = 1e11       # the maximum line frequency is `νlinemax` times this value times Teff

"The frequency `x` of a keyword in units of `unit`, as `NSTPAR` scales it: a value below 1e6 is in units of `unit`."
scale(x::Real, unit::Real) = x < FREQUENCY_LIMIT ? x * unit : x

"""
    mix(mltype) -> (a, b, c)

The coefficients of the mixing-length theory that `NSTPAR` sets for the variant `mltype` (2 is ML2).
"""
mix(mltype::Integer) = mltype == 2 ? (1.0, 2.0, 16.0) : (1 / 8, 1 / 2, 16.0)

"Whether the ion table of `spec` has the explicit ion H⁻, which `INITIA` takes to switch the additional H⁻ opacity off."
hasanion(spec) = any(i -> i.ilast == 0 && i.atom == 1 && i.charge == -1, spec.ions)
