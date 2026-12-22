# Helpers shared by the generator scripts: reading the DATA statements of the fixed-form Fortran source.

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

"""
The value that Fortran stores for a literal in a DATA statement: a literal with a `D` exponent is double
precision, any other real literal is single precision and is widened to the double-precision variable.
"""
function number(tok)
    occursin(r"[dD]", tok) && return parse(Float64, replace(tok, r"[dD]" => "e"))
    Float64(parse(Float32, tok))
end

function values(stmt::AbstractString)
    body = stmt[findfirst('/', stmt)+1:findlast('/', stmt)-1]
    out = Float64[]
    for tok in split(replace(body, r"\s+" => ""), ',')
        isempty(tok) && continue
        if occursin('*', tok)
            n, v = split(tok, '*')
            append!(out, fill(number(v), parse(Int, n)))
        else
            push!(out, number(tok))
        end
    end
    out
end

"The statements of subroutine or function `name` (up to the next SUBROUTINE or FUNCTION statement)."
function routine(stmts, name)
    i = findfirst(s -> occursin(Regex("^\\s*(SUBROUTINE|FUNCTION)\\s+$name\\b", "i"), s), stmts)
    i === nothing && error("subroutine or function $name not found")
    j = findnext(s -> occursin(r"^\s*(SUBROUTINE|FUNCTION)\s"i, s), stmts, i + 1)
    stmts[i:(j === nothing ? end : j - 1)]
end

"The values of `DATA name /.../` in the statements `sub`."
function data(sub, name)
    i = findfirst(s -> occursin(Regex("^\\s*DATA\\s*$name\\s*/", "i"), s), sub)
    i === nothing && error("DATA $name not found")
    values(sub[i])
end


# Writing Julia constants.
function vec(io, name, v::AbstractVector{<:Integer}, doc)
    println(io, "\"", doc, "\"")
    println(io, "const ", name, " = Int[", join(v, ", "), "]\n")
end

function vec(io, name, v::AbstractVector{<:Real}, doc)
    println(io, "\"", doc, "\"")
    println(io, "const ", name, " = [", join(repr.(Float64.(v)), ", "), "]\n")
end

function mat(io, name, m::AbstractMatrix, doc)
    println(io, "\"", doc, "\"")
    println(io, "const ", name, " = [")
    for i in axes(m, 1)
        println(io, "    ", join((m[i, j] isa Integer ? string(m[i, j]) : repr(Float64(m[i, j])) for j in axes(m, 2)), " "), ";")
    end
    println(io, "]\n")
end

