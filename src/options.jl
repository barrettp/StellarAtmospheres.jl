include("options_generated.jl")

"""
    with(options; name = value, ...) -> Options

A copy of `options` with the given fields replaced.
"""
function with(o::Options; kw...)
    for k in keys(kw)
        k in OPTION_NAMES || throw(ArgumentError("unknown TLUSTY option `$k`"))
    end
    Options(; (n => getfield(o, n) for n in OPTION_NAMES)..., kw...)
end

function Base.show(io::IO, o::Options)
    d = Options()
    changed = [n => getfield(o, n) for n in OPTION_NAMES if getfield(o, n) != getfield(d, n)]
    print(io, "Options(", join(("$n = $v" for (n, v) in changed), ", "), ")")
end

Base.:(==)(a::Options, b::Options) = all(getfield(a, n) == getfield(b, n) for n in OPTION_NAMES)
Base.hash(o::Options, h::UInt) = foldl((h, n) -> hash(getfield(o, n), h), OPTION_NAMES; init = h)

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
