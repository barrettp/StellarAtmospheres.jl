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

# the model with other populations
Model(m::Model, popul::AbstractMatrix) =
    Model(m.dm, m.temp, m.elec, m.dens; totn = m.totn, zd = m.zd, popul)

perturb(program::Type{<:Program}, atoms::Atoms, model::Model, id::Integer) =
    size(model.popul, 1) == length(atoms.levels) ? perturb(program, atoms, view(model.popul, :, id)) : 0.0

"Number of depth points."
Base.count(m::Model) = length(m.dm)
"Number of levels with populations in the model (0 for a model without populations)."
Base.count(m::Model, ::Levels) = size(m.popul, 1)
hasmolecules(m::Model) = !isempty(m.totn)
isdisk(m::Model) = !isempty(m.zd)

@compare Model
Base.isapprox(a::Model, b::Model; kw...) =
    all(isapprox(getfield(a, f), getfield(b, f); kw...) for f in fieldnames(Model))

function Base.show(io::IO, m::Model)
    print(io, "Model(", count(m), " depths")
    count(m, Levels()) > 0 && print(io, ", ", count(m, Levels()), " levels")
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
function format(x::Real, width::Integer, digits::Integer)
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
    nd = count(m)
    numlt = 3 + isdisk(m) + hasmolecules(m)
    numpar = count(m, Levels()) + numlt
    hasmolecules(m) && (numpar = -numpar)
    buf = IOBuffer()
    print(buf, lpad(nd, 5), lpad(numpar, 5), '\n')
    align(buf, m.dm, 13, 6)
    for id in 1:nd
        row = Float64[m.temp[id], m.elec[id], m.dens[id]]
        hasmolecules(m) && push!(row, m.totn[id])
        isdisk(m) && push!(row, m.zd[id])
        append!(row, @view m.popul[:, id])
        align(buf, row, 15, 5)
    end
    s = String(take!(buf))
    print(io, s)
    sizeof(s)
end

function align(io::IO, v::AbstractVector, width::Integer, perline::Integer)
    for (k, x) in enumerate(v)
        print(io, format(x, width, 6))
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
    dm = [scan(Float64, next!()) for _ in 1:nd]
    temp, elec, dens = (zeros(nd) for _ in 1:3)
    totn = mol ? zeros(nd) : Float64[]
    zd = disk ? zeros(nd) : Float64[]
    popul = zeros(nlev, nd)
    for id in 1:nd
        temp[id] = scan(Float64, next!())
        elec[id] = scan(Float64, next!())
        dens[id] = scan(Float64, next!())
        mol && (totn[id] = scan(Float64, next!()))
        disk && (zd[id] = scan(Float64, next!()))
        for il in 1:nlev
            popul[il, id] = scan(Float64, next!())
        end
    end
    Model{Float64}(dm, temp, elec, dens, totn, zd, popul)
end

Base.read(path::AbstractString, ::Type{Model}; kw...) = open(io -> read(io, Model; kw...), path)
