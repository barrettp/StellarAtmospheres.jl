"""
    Model{T}

A model atmosphere on a depth grid: the column mass `dm`, temperature `temp`, electron density `elec` and
mass density `dens` at each depth; optionally the total particle density `totn` (when molecules are
included) and the vertical height `zd` (accretion disks); and optionally the level populations `popul`, an
array of size `(nlevel, ndepth)` with `nlevel == 0` for a model without populations.

This is the content of the TLUSTY model file (`fort.7`, "`.7`"), which is both an output of one run and the
starting model of the next. Inside this package models are passed between stages as `Model` values.
"""
struct Model{T<:Real}
    dm::Vector{T}
    temp::Vector{T}
    elec::Vector{T}
    dens::Vector{T}
    totn::Vector{T}
    zd::Vector{T}
    popul::Matrix{T}
    function Model{T}(dm, temp, elec, dens, totn, zd, popul) where {T<:Real}
        nd = length(dm)
        all(length(v) == nd for v in (temp, elec, dens)) ||
            throw(DimensionMismatch("temp, elec and dens must have the length of dm ($nd)"))
        isempty(totn) || length(totn) == nd || throw(DimensionMismatch("totn must be empty or of length $nd"))
        isempty(zd) || length(zd) == nd || throw(DimensionMismatch("zd must be empty or of length $nd"))
        size(popul, 2) == nd || throw(DimensionMismatch("popul must have $nd columns"))
        new{T}(dm, temp, elec, dens, totn, zd, popul)
    end
end

function Model(dm::AbstractVector{T}, temp, elec, dens; totn = T[], zd = T[], popul = zeros(T, 0, length(dm))) where {T<:Real}
    Model{T}(dm, temp, elec, dens, totn, zd, popul)
end

"Number of depth points."
ndepth(m::Model) = length(m.dm)
"Number of levels with populations in the model (0 for a model without populations)."
nlevel(m::Model) = size(m.popul, 1)
hasmolecules(m::Model) = !isempty(m.totn)
isdisk(m::Model) = !isempty(m.zd)

Base.:(==)(a::Model, b::Model) = all(getfield(a, f) == getfield(b, f) for f in fieldnames(Model))
Base.isapprox(a::Model, b::Model; kw...) =
    all(isapprox(getfield(a, f), getfield(b, f); kw...) for f in fieldnames(Model))

function Base.show(io::IO, m::Model)
    print(io, "Model(", ndepth(m), " depths")
    nlevel(m) > 0 && print(io, ", ", nlevel(m), " levels")
    hasmolecules(m) && print(io, ", molecules")
    isdisk(m) && print(io, ", disk")
    print(io, ")")
end

# ---------------------------------------------------------------------------------------------------
# text format of fort.7

"""
Format `x` like the Fortran edit descriptor `1PE<width>.<digits>`: `E` notation with one digit before
the point, and the `E` dropped when the exponent has three digits.
"""
function fortranE(x::Real, width::Integer, digits::Integer)
    s = Printf.format(Printf.Format("%.$(digits)E"), x)
    e = findlast('E', s)
    if e !== nothing && length(s) - e >= 4          # exponent with three digits
        s = s[1:e-1] * s[e+1:end]
    end
    lpad(s, width)
end

"""
    write(io, model)

Write `model` in the TLUSTY `fort.7` format: the header `ND NUMPAR`, the depth scale (6 values per line,
`1P6E13.6`), and for each depth `T, n_e, rho[, N][, z]` and the level populations (5 values per line,
`1P5E15.6`). `NUMPAR` is negative if the total particle density is present.
"""
function Base.write(io::IO, m::Model)
    nd = ndepth(m)
    numlt = 3 + isdisk(m) + hasmolecules(m)
    numpar = nlevel(m) + numlt
    hasmolecules(m) && (numpar = -numpar)
    buf = IOBuffer()
    print(buf, lpad(nd, 5), lpad(numpar, 5), '\n')
    columns(buf, m.dm, 13, 6)
    for id in 1:nd
        row = Float64[m.temp[id], m.elec[id], m.dens[id]]
        hasmolecules(m) && push!(row, m.totn[id])
        isdisk(m) && push!(row, m.zd[id])
        append!(row, @view m.popul[:, id])
        columns(buf, row, 15, 5)
    end
    s = String(take!(buf))
    print(io, s)
    sizeof(s)
end

function columns(io::IO, v::AbstractVector, width::Integer, perline::Integer)
    for (k, x) in enumerate(v)
        print(io, fortranE(x, width, 6))
        (k % perline == 0 || k == length(v)) && print(io, '\n')
    end
end

Base.write(path::AbstractString, m::Model) = open(io -> write(io, m), path, "w")

"""
    read(path_or_io, Model; disk = false)

Read a TLUSTY model file. Whether the file belongs to an accretion disk cannot be told from its content,
so `disk = true` is needed for disk models (they have an extra column, the height `z`).
"""
function Base.read(io::IO, ::Type{Model}; disk::Bool = false)
    toks = String[]
    for line in eachline(io)
        append!(toks, split(replace(line, 'D' => 'E')))
    end
    pos = Ref(1)
    next!() = (x = toks[pos[]]; pos[] += 1; x)
    nd = parse(Int, next!())
    numpar = parse(Int, next!())
    mol = numpar < 0
    nump = abs(numpar)
    numlt = 3 + disk + mol
    nump >= numlt || throw(ArgumentError("model file has $nump parameters per depth, expected at least $numlt"))
    nlev = nump - numlt
    dm = [fortranparse(next!()) for _ in 1:nd]
    temp, elec, dens = (zeros(nd) for _ in 1:3)
    totn = mol ? zeros(nd) : Float64[]
    zd = disk ? zeros(nd) : Float64[]
    popul = zeros(nlev, nd)
    for id in 1:nd
        temp[id] = fortranparse(next!())
        elec[id] = fortranparse(next!())
        dens[id] = fortranparse(next!())
        mol && (totn[id] = fortranparse(next!()))
        disk && (zd[id] = fortranparse(next!()))
        for il in 1:nlev
            popul[il, id] = fortranparse(next!())
        end
    end
    Model{Float64}(dm, temp, elec, dens, totn, zd, popul)
end

Base.read(path::AbstractString, ::Type{Model}; kw...) = open(io -> read(io, Model; kw...), path)

"Parse a Fortran-written real, including the form without `E` for three-digit exponents (`1.5-100`)."
function fortranparse(s::AbstractString)
    x = tryparse(Float64, s)
    x !== nothing && return x
    m = match(r"^([+-]?[0-9.]+)([+-][0-9]{3})$", s)
    m === nothing && throw(ArgumentError("cannot parse `$s` as a number"))
    parse(Float64, m.captures[1] * "e" * m.captures[2])
end
