include("options_generated.jl")

"The group types of an [`Options`](@ref), in the order of `OPTION_GROUPS`."
const OPTION_GROUP_TYPES = Tuple(fieldtype(Options, g) for g in OPTION_GROUPS)

"The Julia type (`Int` or `Float64`) of an option, given by its Fortran keyword or its Julia name."
function optiontype(name::Symbol)
    g, f = get(OPTION_INDEX, name) do
        throw(ArgumentError("unknown TLUSTY option `$name`"))
    end
    fieldtype(fieldtype(Options, g), f)
end

function Base.getproperty(o::Options, s::Symbol)
    s in OPTION_GROUPS && return getfield(o, s)
    g, f = get(OPTION_INDEX, s) do
        throw(ArgumentError("`Options` has no group or option named `$s`"))
    end
    getfield(getfield(o, g), f)
end

Base.propertynames(::Options, private::Bool = false) = (OPTION_GROUPS..., keys(OPTION_INDEX)...)

"""
    with(group; name = value, ...) -> group

A copy of an option group with the given fields replaced.
"""
function with(g::T; kw...) where {T<:OptionGroup}
    T(; (f => getfield(g, f) for f in fieldnames(T))..., kw...)
end

"""
    with(options; name = value, ...) -> Options

A copy of `options` with the given options replaced. A name is a Julia name (`rybicki`) or a Fortran keyword
(`ifryb`); a group name (`solver`) replaces a whole group, before the single options are applied.
"""
function with(o::Options; kw...)
    groups = Dict{Symbol,OptionGroup}(g => getfield(o, g) for g in OPTION_GROUPS)
    single = Dict{Symbol,Dict{Symbol,Any}}()
    for (k, v) in kw
        if k in OPTION_GROUPS
            v isa fieldtype(Options, k) || throw(ArgumentError("`$k` must be a $(fieldtype(Options, k))"))
            groups[k] = v
        else
            g, f = get(OPTION_INDEX, k) do
                throw(ArgumentError("unknown TLUSTY option `$k`"))
            end
            get!(single, g, Dict{Symbol,Any}())[f] = v
        end
    end
    Options((haskey(single, g) ? with(groups[g]; pairs(single[g])...) : groups[g] for g in OPTION_GROUPS)...)
end

Options(; kw...) = with(Options(map(T -> T(), OPTION_GROUP_TYPES)...); kw...)

function Base.show(io::IO, g::OptionGroup)
    T = typeof(g)
    d = T()
    changed = [f => getfield(g, f) for f in fieldnames(T) if getfield(g, f) != getfield(d, f)]
    print(io, nameof(T), "(", join(("$f = $v" for (f, v) in changed), ", "), ")")
end

function Base.show(io::IO, o::Options)
    d = Options()
    changed = [g for g in OPTION_GROUPS if getfield(o, g) != getfield(d, g)]
    print(io, "Options(", join(("$g = $(getfield(o, g))" for g in changed), ", "), ")")
end

Base.:(==)(a::T, b::T) where {T<:OptionGroup} = all(getfield(a, f) == getfield(b, f) for f in fieldnames(T))
Base.:(==)(a::Options, b::Options) = all(getfield(a, g) == getfield(b, g) for g in OPTION_GROUPS)
Base.hash(g::OptionGroup, h::UInt) = foldl((h, f) -> hash(getfield(g, f), h), fieldnames(typeof(g)); init = hash(typeof(g), h))
Base.hash(o::Options, h::UInt) = foldl((h, g) -> hash(getfield(o, g), h), OPTION_GROUPS; init = h)

"""
    Resolved

Keyword parameters after the defaulting and consistency rules that TLUSTY applies at the end of `NSTPAR`,
together with the quantities derived from them.
"""
struct Resolved
    options::Options        # options with all adjustments applied
    nitlam::Vector{Int}     # number of "lambda" iterations for iteration 1, 2, ..., niter+1
    iopadd::Int             # number of additional opacity sources
    lchc::Bool              # ICHC == 1
    aconml::Float64         # mixing-length convection coefficients
    bconml::Float64
    cconml::Float64
end

"""
    resolve(options; lte, ltgrey, teff = 0.0, disk = false) -> Resolved

Apply the rules of the end of subroutine `NSTPAR`. `teff` is the effective temperature as known at that point
of the Fortran code, which is `0` for accretion disks (their `Teff` is computed later).
"""
function resolve(o::Options; lte::Bool, ltgrey::Bool, teff::Real = 0.0, disk::Bool = false)
    ispodf = ltgrey ? 0 : o.ispodf
    iflev = lte ? 1 : o.iflev
    idlst = o.ifryb >= 1 ? 0 : o.idlst
    iacc = o.iacc <= 4 ? 7 : o.iacc
    scale(x, f) = x < 1e6 ? x * f : x
    frtlim = scale(o.frtlim, 1e15)
    frcmax = scale(o.frcmax, 1e15)
    frlmax = scale(o.frlmax, 1e15)
    frcmin = scale(o.frcmin, 1e13)
    frlmin = scale(o.frlmin, 1e13)
    frlmax == 0 && (frlmax = max(1e11 * o.cnu1 * teff, 3.288e15))
    cfrmax = (!disk && o.cfrmax == 0) ? 2.0 : o.cfrmax
    iwinbl = o.trad != 0 ? -1 : o.iwinbl
    nitzer = min(o.nitzer, o.itek)
    nitzer = min(nitzer, iacc - o.iacd)

    ioph2p, iopch, iopoh, irsch2 = o.ioph2p, o.iopch, o.iopoh, o.irsch2
    ioph2m, ioh2h2, ioh2he, ioh2h, iohhe = o.ioph2m, o.ioh2h2, o.ioh2he, o.ioh2h, o.iohhe
    if teff > 15000
        ioph2p = iopch = iopoh = irsch2 = 0
        ioph2m = ioh2h2 = ioh2he = ioh2h = iohhe = 0
    end
    iopadd = o.iophmi + ioph2p + o.iophem + iopch + iopoh +
             ioph2m + ioh2h2 + ioh2he + ioh2h + iohhe + o.irsct + irsch2 + o.irsche

    ielcor = (o.ioptab < 0 || o.ifmol > 0) ? -1 : o.ielcor
    ifz0 = disk ? o.ifz0 : -1
    ilpsct = o.ilmcor >= 3 ? 1 : o.ilpsct

    # the lambda-iteration schedule uses NITER and NLAMBD as they are before the NPRCRS adjustment below
    nl = o.nlambd
    nitlam = zeros(Int, o.niter + 1)
    if nl < 0
        nl = lte ? 1 : -nl
        for i in eachindex(nitlam)
            nitlam[i] = i <= 12 ? nl : 2
        end
    elseif nl > 0
        nl = lte ? 1 : nl
        fill!(nitlam, nl)
    end

    inhe, inre, inpc, inzd, inse = o.inhe, o.inre, o.inpc, o.inzd, o.inse
    if disk && inzd == 0 && o.izscal == 0 && o.ivisc <= 1 && o.ifryb == 0
        inzd, inse = 4, 5
    end
    if o.ifixmo > 0
        inhe = inre = inpc = inzd = 0
        inse = 1
    end
    if o.ifixde > 0
        inhe, inre, inpc, inzd, inse = 1, 0, 2, 0, 3
    end
    niter, nlambd = o.niter, nl
    if o.iprcrs > 0
        niter, nlambd = 0, 1
    end

    mlt = o.mltype == 2 ? (1.0, 2.0, 16.0) : (1 / 8, 1 / 2, 16.0)

    r = with(o; ispodf, iflev, idlst, iacc, frtlim, frcmax, frlmax, frcmin, frlmin, cfrmax, iwinbl, nitzer,
             ioph2p, iopch, iopoh, irsch2, ioph2m, ioh2h2, ioh2he, ioh2h, iohhe,
             ielcor, ifz0, ilpsct, inhe, inre, inpc, inzd, inse, niter, nlambd)
    Resolved(r, nitlam, iopadd, o.ichc == 1, mlt...)
end
