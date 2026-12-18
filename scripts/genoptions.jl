# Generates src/options_generated.jl from the keyword table in subroutine NSTPAR of tlusty208.f (names, order,
# defaults, integer or real) and from scripts/options.tsv (group, Julia name and meaning of each keyword).
#
#   julia --project=. scripts/genoptions.jl [path/to/tlusty208.f]
#
# The Fortran source is only read, never copied into the repository. The generated file is
# committed so that the package builds without the Fortran source.

const SRC = length(ARGS) >= 1 ? ARGS[1] : joinpath(homedir(), "Development", "tlusty208", "tlusty", "tlusty208.f")

# Fixed-form source: drop comment lines, cut at column 72, join continuation lines.
function statements(path)
    stmts = String[]
    for raw in eachline(path)
        isempty(raw) && continue
        raw[1] in ('C', 'c', '*', '!') && continue
        line = rpad(raw, 72)[1:72]
        if length(line) >= 6 && line[6] != ' ' && line[6] != '0' && !isempty(stmts)
            stmts[end] *= line[7:end]
        else
            push!(stmts, line[7:end])
        end
    end
    stmts
end

function datablock(stmts, name)
    i = findfirst(s -> occursin(Regex("^\\s*DATA\\s+$name\\s*/"; ), s), stmts)
    i === nothing && error("DATA $name not found")
    body = stmts[i]
    # the block ends at the last '/' of the statement
    body = body[findfirst('/', body)+1:findlast('/', body)-1]
    [m.captures[1] for m in eachmatch(r"'([^']*)'", body)]
end

function readlist(stmts, from)
    i = findfirst(s -> occursin(r"^\s*READ\(84,\*\)", s), stmts)
    j = i
    body = replace(stmts[i], r"^\s*READ\(84,\*\)" => "")
    # the READ list may spill over following statements until the next statement starting a new keyword;
    # in the source it is a single continued statement, so `stmts[i]` is complete.
    uppercase.(strip.(split(replace(body, " " => ""), ',')))
end

stmts = statements(SRC)
# restrict to NSTPAR
i0 = findfirst(s -> occursin(r"^\s*SUBROUTINE\s+NSTPAR", s), stmts)
i1 = findfirst(s -> occursin(r"^\s*SUBROUTINE\s+NSTOUT", s), stmts)
sub = stmts[i0:i1-1]

names = uppercase.(strip.(datablock(sub, "VARNAM")))
values = strip.(datablock(sub, "PVALUE"))
order = readlist(sub, 1)

length(names) == length(values) || error("name count $(length(names)) != value count $(length(values))")
names == order || error("READ(84,*) order differs from VARNAM order")

isreal_name(n) = !(n[1] in 'I':'N')   # Fortran implicit typing: IMPLICIT REAL*8 (A-H,O-Z)
isreal_val(v) = occursin(r"[.]|[dDeE]", v)


# ---------------------------------------------------------------------------------------------------
# the naming table

const GROUPS = [
    :solver => "Iteration scheme, acceleration, linearization layout and convergence control.",
    :transfer => "Formal solution of the transfer equation and Λ* preconditioning.",
    :frequency => "Frequency grid and the limits of continua and lines.",
    :grid => "Depth grid of the model.",
    :start => "Starting model: interpolation and changes of the input model.",
    :grey => "LTE-grey starting model.",
    :opacity => "Additional opacity sources, scattering and opacity tables.",
    :state => "Equation of state, molecules and partition functions.",
    :lines => "Line broadening, line sampling and pseudocontinua.",
    :convection => "Convection and the temperature correction.",
    :compton => "Compton scattering.",
    :star => "Basic stellar parameters not given in the standard input.",
    :disk => "Accretion-disk parameters.",
    :irradiation => "External irradiation and wind blanketing.",
    :print => "Optional output.",
    :legacy => "Obsolete switches that are kept for completeness.",
]

struct Row
    keyword::String
    group::Symbol
    name::String
    conf::String
    meaning::String
end

rows = Row[]
for (k, line) in enumerate(eachline(joinpath(@__DIR__, "options.tsv")))
    k == 1 && continue
    f = split(line, '\t')
    length(f) == 5 || error("options.tsv line $k has $(length(f)) columns")
    push!(rows, Row(uppercase(f[1]), Symbol(f[2]), f[3], f[4], f[5]))
end
byname = Dict(r.keyword => r for r in rows)
length(rows) == length(byname) || error("duplicate keyword in options.tsv")
Set(keys(byname)) == Set(names) || error("options.tsv and NSTPAR disagree: ", symdiff(Set(keys(byname)), Set(names)))
all(r -> Base.isidentifier(r.name), rows) || error("not an identifier: ", [r.name for r in rows if !Base.isidentifier(r.name)])
length(unique(r.name for r in rows)) == length(rows) || error("duplicate Julia name in options.tsv")
all(r -> r.group in first.(GROUPS), rows) || error("unknown group in options.tsv")
isempty(intersect(Set(Symbol(r.name) for r in rows), Set(lowercase.(names) .|> Symbol))) ||
    nothing   # a Julia name may coincide with its own keyword; collisions between different options are checked below
let alias = Dict{Symbol,String}()
    for r in rows, s in (Symbol(r.name), Symbol(lowercase(r.keyword)))
        haskey(alias, s) && alias[s] != r.keyword && error("name $s is used by $(alias[s]) and $(r.keyword)")
        alias[s] = r.keyword
    end
    any(g -> haskey(alias, g), first.(GROUPS)) && error("an option name equals a group name")
end

default(n, v) = begin
    real = isreal_name(n)
    (real == isreal_val(v) || (real && occursin(r"^-?[0-9]+$", v))) ||
        @warn "type of $n ($(real ? "real" : "integer")) disagrees with default '$v'"
    d = replace(v, r"[dD]" => "e")
    d = real ? (occursin(r"[.eE]", d) ? d : d * ".0") : d
    d = replace(d, r"^\.(?=\d)" => "0.")
    d = replace(d, r"^(-?\d+)\.$" => s"\1.0")
    d = replace(d, r"^(-?\d+)\.(e)" => s"\1.0\2")
    (real ? "Float64" : "Int", d)
end

typename(g::Symbol) = uppercasefirst(string(g)) * "Options"
doc(r::Row) = escape_string(string(r.meaning, r.conf == "?" ? " [unverified]" : "",
                                   " (Fortran `", r.keyword, "`)"))

open(joinpath(@__DIR__, "..", "src", "options_generated.jl"), "w") do io
    println(io, "# Generated by scripts/genoptions.jl from NSTPAR (tlusty208.f) and scripts/options.tsv. Do not edit.\n")
    println(io, "\"Supertype of the groups of keyword parameters.\"")
    println(io, "abstract type OptionGroup end\n")
    for (g, text) in GROUPS
        rs = [byname[n] for n in names if byname[n].group == g]
        T = typename(g)
        println(io, "\"\"\"\n    $T\n\n$text\nCreate with keywords, e.g. `$T($(rs[1].name) = $(default(uppercase(rs[1].keyword), values[findfirst(==(rs[1].keyword), names)])[2]))`.\n\"\"\"")
        println(io, "struct $T <: OptionGroup")
        for r in rs
            ty, _ = default(r.keyword, values[findfirst(==(r.keyword), names)])
            println(io, "    \"", doc(r), "\"")
            println(io, "    ", r.name, "::", ty)
        end
        println(io, "end\n")
        args = join((r.name for r in rs), ", ")
        kws = join((begin
                        _, d = default(r.keyword, values[findfirst(==(r.keyword), names)])
                        "$(r.name) = $d"
                    end for r in rs), ", ")
        println(io, "$T(; $kws) =\n    $T($args)\n")
    end
    println(io, "\"\"\"\n    Options\n")
    println(io, "All keyword parameters of TLUSTY 208, with their default values, in $(length(GROUPS)) groups:\n")
    for (g, text) in GROUPS
        println(io, "- `$g` ([`$(typename(g))`](@ref)): $text")
    end
    println(io, "\nA parameter can be read with its Julia name or its Fortran keyword, through its group or directly:")
    println(io, "`o.solver.rybicki`, `o.rybicki` and `o.ifryb` are the same value. `Options(rybicki = 1, ifmol = 1)`")
    println(io, "sets parameters by either kind of name, and `Options(solver = SolverOptions(ngstart = 40))` replaces a group.")
    println(io, "\"\"\"")
    println(io, "struct Options")
    for (g, _) in GROUPS
        println(io, "    ", g, "::", typename(g))
    end
    println(io, "end\n")
    println(io, "\"The groups of an [`Options`](@ref), in order.\"")
    println(io, "const OPTION_GROUPS = (", join((":" * string(g) for (g, _) in GROUPS), ", "), ",)\n")
    println(io, "\"Keyword names in the order of the NSTPAR table.\"")
    println(io, "const OPTION_NAMES = (", join((":" * lowercase(n) for n in names), ", "), ",)\n")
    println(io, "\"The group and field of every option, by Julia name and by lowercase Fortran keyword.\"")
    println(io, "const OPTION_INDEX = Dict{Symbol,Tuple{Symbol,Symbol}}(")
    for n in names
        r = byname[n]
        println(io, "    :", lowercase(n), " => (:", r.group, ", :", r.name, "),")
        lowercase(n) == r.name || println(io, "    :", r.name, " => (:", r.group, ", :", r.name, "),")
    end
    println(io, ")")
end
println("wrote src/options_generated.jl: $(length(names)) options in $(length(GROUPS)) groups")
