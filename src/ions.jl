# A specification built in code: the ions with explicit levels, and the elements, abundances and flags as keywords.

include("../data/ions.jl")

"The environment variable that TLUSTY's scripts take for the folder of its distribution."
const ROOT_VARIABLE = "TLUSTY"

"""
    root() -> String

The folder that holds the `data` folder with the atomic data: the value of the environment variable `TLUSTY`, or the
current directory if it is not set. It is the default of the keyword `dir`.
"""
root() = get(ENV, ROOT_VARIABLE, pwd())

"The default of `NFREAD`, which sets the spacing of the frequencies."
const FREQUENCIES = 50

"The solar abundance sets, in the order of TLUSTY's `iabset` = 0, 1 and 2."
const SOLAR_SETS = (:asplund2005, :asplund2009, :grevesse1998)

"The most elements that are supported: up to zinc."
const MAX_ELEMENTS = 30

"""
    Element(symbol) -> Element

The element with the chemical symbol `symbol`, such as `:He`.
"""
function Element(symbol::Symbol)
    k = findfirst(e -> e.symbol == String(symbol), ELEMENTS)
    k === nothing && throw(ArgumentError("there is no element with the symbol $symbol"))
    ELEMENTS[k]
end

"""
    Ion(element, charge; file, levels, balanced = 0, lte = false, iron, crosssections, upper)
    Ion(ion; kw...)

An ion with explicit levels, for [`Spec`](@ref): the chemical symbol of its `element` and its `charge` (0 is neutral).
The second form is `ion` with some of the keywords changed. The standard model atoms have names: `HI`, `HeI`, `HeII`,
`CIII`, `FeII` and so on, and `H⁻` (or `Hm`).

- `file`: the data file of the model atom, relative to `dir` of [`Spec`](@ref). By default that of the test cases of
  TLUSTY for this ion; other ions need one.
- `levels`: the number of levels taken from the file. By default that of the test cases, which for most ions is all of
  them; He II takes 14, O V 6, and neutral Mg, Al, Si, S and Ca and Ca II also fewer than their files have. A `file`
  that is given takes all its levels.
- `balanced`: the lines from this many of the lowest levels stay in detailed radiative balance, or those of all levels
  with `:all` (TLUSTY's `ilvlin`).
- `lte`: keep all the levels in LTE.
- `iron`, `crosssections`: the two files of the iron lines and the file of the cross-sections, which opacity sampling
  takes (the keyword `sampling`). `Fe II` to `Fe V` have them by default, unless `file` is given.
- `upper`: the [`UpperSum`](@ref) of an ion with a non-standard sum over the upper levels.
"""
struct Ion
    atom::Int
    charge::Int
    file::Union{Nothing,String}
    levels::Union{Nothing,Int}
    balanced::Union{Int,Symbol}
    lte::Bool
    iron::Union{Nothing,NTuple{2,String}}
    crosssections::Union{Nothing,String}
    upper::Union{Nothing,UpperSum}
end

function Ion(element::Symbol, charge::Integer; file = nothing, levels = nothing, balanced = 0, lte = false,
             iron = nothing, crosssections = nothing, upper = nothing)
    atom = Element(element).Z
    charge in (atom == 1 ? -1 : 0):atom-1 ||
        throw(ArgumentError("$element cannot have explicit levels with charge $charge"))
    balanced === :all || (balanced isa Integer && balanced >= 0) ||
        throw(ArgumentError("balanced is a number of levels or :all, not $(repr(balanced))"))
    levels === nothing || levels > 0 || throw(ArgumentError("an ion needs levels: levels = $levels"))
    Ion(atom, charge, file, levels, balanced, lte, iron, crosssections, upper)
end

Ion(ion::Ion; file = ion.file, levels = ion.levels, balanced = ion.balanced, lte = ion.lte, iron = ion.iron,
    crosssections = ion.crosssections, upper = ion.upper) =
    Ion(Symbol(ELEMENTS[ion.atom].symbol), ion.charge; file, levels, balanced, lte, iron, crosssections, upper)

"The name of an ion as TLUSTY's input files write it: `\" H 1\"`, `\"He 2\"`, `\" H- \"`."
label(atom::Integer, charge::Integer) =
    lpad(ELEMENTS[atom].symbol, 2) * (charge < 0 ? "- " : " " * string(charge + 1))

Base.show(io::IO, ion::Ion) = print(io, "Ion(:", ELEMENTS[ion.atom].symbol, ", ", ion.charge, ")")

"""
    IonSpec(ion::Ion, dir) -> IonSpec

The record of the ion table for `ion`, with its defaults filled in. `dir` is where a `file` whose levels are not given
is looked up to count them.
"""
function IonSpec(ion::Ion, dir::AbstractString)
    standard = ion.file === nothing
    default = get(IONS, (ion.atom, ion.charge), nothing)
    standard && default === nothing &&
        throw(ArgumentError("there is no standard model atom of $(label(ion.atom, ion.charge)): give its `file`"))
    file = standard ? default.file : ion.file
    levels = ion.levels !== nothing ? ion.levels :
             standard ? default.levels : length(read(joinpath(dir, file), AtomicData).levels)
    lines = ion.iron === nothing && standard ? default.iron : ion.iron
    sections = ion.crosssections === nothing && standard ? default.crosssections : ion.crosssections
    (lines === nothing) == (sections === nothing) ||
        throw(ArgumentError("iron and crosssections go together"))
    lines !== nothing && ion.upper !== nothing && throw(ArgumentError("upper does not go with iron"))
    # NONSTD: negative for the iron files (-1: the observed levels too), positive for an upper sum
    nonstd, extra = lines !== nothing ? (-1, ODFSpec(0, 0, lines..., sections)) :
                    ion.upper !== nothing ? (1, ion.upper) : (0, nothing)
    ilvlin = ion.balanced === :all ? levels + 1 : ion.balanced == 0 ? 0 : ion.balanced + 1
    IonSpec(ion.atom, ion.charge, levels, 0, ilvlin, nonstd, label(ion.atom, ion.charge), file, extra, ion.lte)
end

"The highest stage of an element, a single level: its statistical weight comes from TLUSTY's table."
ceiling(atom::Integer, charge::Integer) = IonSpec(atom, charge, 1, 1, 0, 0, label(atom, charge), " ", nothing)

"""
    Solar(factor)

An abundance of `factor` times the solar one, for the keyword `abundance` of [`Spec`](@ref).
"""
struct Solar{T<:Real}
    factor::T
    function Solar(factor::T) where {T<:Real}
        factor > 0 || throw(ArgumentError("an abundance is positive: Solar($factor)"))
        new{T}(factor)
    end
end

# `abn` of the input file and the depth-dependent profile, for each way of giving an abundance
amount(::Nothing) = (0.0, Float64[])                                # solar
amount(s::Solar) = (-float(s.factor), Float64[])
amount(x::AbstractVector{<:Real}) = (2DEPTH_DEPENDENT, collect(Float64, x))
function amount(x::Real)
    0 < x <= DEPTH_DEPENDENT || throw(ArgumentError("an abundance relative to hydrogen is positive, not $x"))
    (float(x), Float64[])
end

# the atomic numbers of the elements of `background`
expand(symbols) = Int[Element(s).Z for s in symbols]
function expand(s::Symbol)
    s === :all || throw(ArgumentError("background is :all or a collection of symbols such as (:C, :N), not :$s"))
    collect(1:MAX_ELEMENTS)
end

"""
    Spec(object, ions; abundance = (;), background = (), solar = :asplund2005, lte = false, grey = lte,
         frequencies = 50, dir = root(), changes, blanketing, grid)

The specification of a model atmosphere of `object`, a [`Star`](@ref) or [`Disk`](@ref), with the explicit ions
`ions`, a tuple or vector of [`Ion`](@ref)s:

```julia
spec = Spec(Star(35000, 4), (HI, HeI, HeII); background = (:C, :N, :O))
result = converge(Feautrier(), spec)
```

The highest stage of each element, a single level, is added, and the ions are put in the order of their elements and
charges. Hydrogen is always part of the model.

- `abundance`: by element, such as `(He = 0.15, C = Solar(2))`: a number is relative to hydrogen, [`Solar`](@ref)
  relative to the solar abundance, and a vector has one value for each depth. Elements without an entry have the solar
  abundance.
- `background`: the elements without explicit levels, which count in the particle and electron densities: symbols, or
  `:all` for all up to zinc. An element with an entry in `abundance` is one of them.
- `solar`: the solar abundances, `:asplund2005` (TLUSTY's default), `:asplund2009` or `:grevesse1998`.
- `lte`: compute an LTE model. Otherwise [`converge`](@ref) takes the stages LTE, non-LTE with the lines in detailed
  balance, and non-LTE with the lines.
- `grey`: start a non-LTE model from the LTE-grey one instead of the LTE model (TLUSTY's `LTGRAY`).
- `frequencies`: sets the spacing of the frequency grid (`NFREAD`).
- `dir`: where the data files of ions with a `file` and without `levels` are, to count them.
- `changes`, `blanketing`, `grid`: the optional records of the input file.

The keywords of a keyword file are arguments of the functions that use them, as for a `Spec` read from a file.
"""
function Spec(object::Object, ions::Union{Tuple{Vararg{Ion}},AbstractVector{Ion}}; abundance = (;), background = (),
              solar::Symbol = :asplund2005, lte::Bool = false, grey::Bool = lte, frequencies::Integer = FREQUENCIES,
              dir::AbstractString = root(), changes::Vector{LevelChange{Float64}} = LevelChange{Float64}[],
              blanketing::Union{Nothing,WindBlanketing{Float64}} = nothing,
              grid::Union{Nothing,DepthGrid{Float64}} = nothing)
    set = findfirst(==(solar), SOLAR_SETS)
    set === nothing && throw(ArgumentError("solar is one of $(join(repr.(SOLAR_SETS), ", ")), not :$solar"))

    records = IonSpec[]
    sorted = sort!(collect(Ion, ions); by = i -> (i.atom, i.charge))
    explicit = unique(i.atom for i in sorted)
    for atom in explicit
        stages = filter(i -> i.atom == atom, sorted)
        all(==(1), diff([i.charge for i in stages])) ||
            throw(ArgumentError("the ions of $(ELEMENTS[atom].name) need consecutive charges, each once"))
        append!(records, IonSpec(i, dir) for i in stages)
        push!(records, ceiling(atom, last(stages).charge + 1))
    end

    given = Dict(Element(Symbol(k)).Z => v for (k, v) in pairs(abundance))
    present = union(1, explicit, keys(given), expand(background))
    highest = maximum(present)
    highest <= MAX_ELEMENTS || throw(ArgumentError("elements above zinc are not supported yet"))
    elements = map(1:highest) do atom
        mode = atom in explicit ? 2 : atom in present ? 1 : 0
        abn, profile = amount(get(given, atom, nothing))
        AbundanceSpec(mode, abn, 0, profile)
    end

    Spec(object, lte, grey, "", Int(frequencies), set - 1, 0, elements, records, changes, blanketing, grid)
end

# the standard model atoms by name: HI, HeI, HeII, … and H⁻
const ROMAN = ("I", "II", "III", "IV", "V")

for (atom, charge) in sort!(collect(keys(IONS)))
    charge < 0 && continue
    symbol = Symbol(ELEMENTS[atom].symbol)
    name = Symbol(symbol, ROMAN[charge+1])
    @eval begin
        const $name = Ion($(QuoteNode(symbol)), $charge)
        export $name
    end
end

"The negative hydrogen ion, H⁻, as an explicit [`Ion`](@ref); `Hm` in ASCII."
const H⁻ = Ion(:H, -1)
const Hm = H⁻
