include("keywords.jl")

"The position in [`KEYWORDS`](@ref) of every keyword, by its Julia name and by its lowercase Fortran name."
const KEYWORD_INDEX = Dict{Symbol,Int}(
    s => i for (i, k) in enumerate(KEYWORDS) for s in (k[1], k[2]))

# The keywords that functions take as true or false. In a keyword file a number switches them on: any positive one, or
# for some any but zero, or for one any that is not negative, as TLUSTY tests them.
const KEYWORD_POSITIVE = (:irwin, :molecules, :entropy, :scattering, :bfinterp, :hydrocorr, :hminus, :h2plus, :heminus,
    :ch, :oh, :ciah2h2, :ciah2he, :ciah2h, :ciahhe, :keepopacity, :turbpressure, :radiationpressure,
    :updatemass,
    :fixmodel, :ndre, :ifalih)
const KEYWORD_NONZERO = (:h2minus, :rayleighH, :rayleighH2, :rayleighHe, :ifmoff, :logderivatives)
const KEYWORD_UNSIGNED = (:h2pluscons, :overlayer)

# the keywords that functions take as a name, or `nothing` for none: the names in the order of the numbers from 0 up
const KEYWORD_NAMES = (; hydrogenprofile = (nothing, :lemke, :tremblay),
    lymanprofile = (nothing, :koester),
    satellites = (nothing, :lyα, :lyβ, :lyγ),
    lowerbc = (:approximate, :firstorder, :secondorder, :exact),
    λcorrection = (:total, :thermal, nothing, :scattering),
    hcollisions = (nothing, :przybilla, :giovanardi),
    refmode = (:highest, :populated, :second),
    depthmode = (:rosseland, :limits, :depths, :columnmass, :bottom, :divided, :range))

# those whose numbers do not count from 0 up
const KEYWORD_NUMBERS = (;
    scheme = (0 => :feautrier, 1 => :spline, 2 => :hermite, 3 => :rybickihummer, 5 => :dfe),
    table = (-2 => :tabulated, -1 => :full, 0 => nothing, 1 => :hybrid),
    rayleigh = (-1 => :table, 0 => nothing, 1 => :analytic),
    rybicki = (0 => nothing, 1 => :simple, 2 => :extended),
    ali = (0 => nothing, 5 => :diagonal, 6 => :tridiagonal),
    precond = (0 => nothing, 1 => :diagonal, 2 => :tridiagonal),
    sampling = (0 => nothing, 1 => :opacity, 2 => :dense),
    mltype = (1 => :ml1, 2 => :ml2),
    dmfix = (0 => :surface, 1 => :effective),
    irwintable = (0 => :original, 1 => :improved),
    moltable = (0 => :original, 1 => :improved),
    change = (-1 => :detailed, 0 => nothing, 1 => :species),
    windblanketing = (0 => nothing, 1 => :albedo, 2 => :irradiation, 3 => :constants))

# the number of the table of `KEYWORD_NUMBERS` that TLUSTY takes the number v of a keyword file for
round_to(::Val, v) = v
round_to(::Val{:table}, v) = v > 0 ? 1 : v
round_to(::Val{:rayleigh}, v) = sign(v)
round_to(::Val{:rybicki}, v) = clamp(v, 0, 2)
round_to(::Val{:ali}, v) = v <= 0 ? 0 : v <= 5 ? 5 : 6
round_to(::Union{Val{:precond},Val{:sampling}}, v) = clamp(v, 0, 2)
round_to(::Val{:mltype}, v) = v == 2 ? 2 : 1
round_to(::Val{:dmfix}, v) = v == 1 ? 1 : 0
round_to(::Union{Val{:irwintable},Val{:moltable}}, v) = v == 0 ? 0 : 1
round_to(::Val{:change}, v) = sign(v)
round_to(::Val{:windblanketing}, v) = v in (1, 2, 3) ? v : 0

# the value of a keyword that the number v of a keyword file stands for
denote(keyword::Symbol, v::Real) = denote(Val(keyword), v)
denote(::Val, v::Real) = v
for (names, test) in ((KEYWORD_POSITIVE, :(v > 0)), (KEYWORD_NONZERO, :(v != 0)), (KEYWORD_UNSIGNED, :(v >= 0))),
    name in names

    @eval denote(::Val{$(QuoteNode(name))}, v::Real) = $test
end
for (name, names) in pairs(KEYWORD_NAMES)
    @eval denote(::Val{$(QuoteNode(name))}, v::Real) = $names[v+1]
end
for (name, numbers) in pairs(KEYWORD_NUMBERS)
    @eval function denote(k::Val{$(QuoteNode(name))}, v::Real)
        w = round_to(k, v)
        for (number, value) in $numbers
            number == w && return value
        end
        throw(DomainError(v))
    end
end

# the names that a keyword can have
choices(keyword::Symbol) = haskey(KEYWORD_NAMES, keyword) ? KEYWORD_NAMES[keyword] : map(last, KEYWORD_NUMBERS[keyword])

"Check that `value` is one of the names of the keyword `keyword`, so that a misspelled one is not taken for another."
function admit(keyword::Symbol, value::Union{Nothing,Symbol})
    value in choices(keyword) ||
        throw(ArgumentError("$keyword = $(repr(value)) is none of $(join(repr.(choices(keyword)), ", "))"))
    value
end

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
their Julia names: `(rybicki = :simple, kantorovich = 40)`. Words alternate between keyword and value; separators are
blanks, commas, `=`, `*`, `/` and parentheses. A word that is not a keyword is skipped together with the value that
follows it, as in the Fortran code, and a keyword that occurs twice has its last value. `IHYDPR` = 0, 1 and 2 give
`hydrogenprofile` = `nothing`, `:lemke` and `:tremblay`. A keyword that switches something on or off is given as `true`
or `false` (`IFMOL` = 1 gives `molecules = true`), and one that picks among several as a name (`MLTYPE` = 2 gives
`mltype = :ml2`). Keywords that no function takes yet keep their numbers. The result can be passed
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

# the coefficients of the variants of the mixing-length theory
const MIXING_LENGTHS = (ml1 = (1 / 8, 1 / 2, 16.0), ml2 = (1.0, 2.0, 16.0))

"""
    mix(mltype) -> (a, b, c)

The coefficients of the mixing-length theory that `NSTPAR` sets for the variant `mltype`, `:ml1` or `:ml2`.
"""
mix(mltype::Symbol) = MIXING_LENGTHS[admit(:mltype, mltype)]

"Whether the ion table of `spec` has the explicit ion H⁻, which `INITIA` takes to switch the additional H⁻ opacity off."
hasanion(spec) = any(i -> i.ilast == 0 && i.atom == 1 && i.charge == -1, spec.ions)
