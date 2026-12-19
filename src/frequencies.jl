"""
    Frequencies{T}

The continuum frequency grid of an atmosphere model (`INIFRC`): the frequencies `ν` in decreasing order, the
Simpson quadrature weights `w` for integrals over frequency, `wch` the part of the weights that belongs to
the intervals (used by the linearization). `index` is 1 for the end points of Simpson intervals and the points
next to an ionization edge, and 2 for the interior points (`IJX` of TLUSTY). `level` has for each level the grid
point just above its ionization edge, 0 if the edge is outside the grid (`IJFL`). `range` has for each transition the
grid points at which its continuum acts, empty for lines (`IFR0` and `IFR1`).
"""
struct Frequencies{T<:Real}
    ν::Vector{T}
    w::Vector{T}
    wch::Vector{T}
    index::Vector{Int}
    level::Vector{Int}
    range::Vector{UnitRange{Int}}
end

Base.length(f::Frequencies) = length(f.ν)
Base.show(io::IO, f::Frequencies) = print(io, "Frequencies(", length(f), " points, ", f.ν[end], " ≤ ν ≤ ", f.ν[1], " Hz)")

"""
    arrange(a) -> Vector{Int}

The index permutation that sorts `a` in ascending order, by the same heap sort as TLUSTY's `INDEXX`, so that
levels of equal energy keep TLUSTY's order.
"""
function arrange(a::AbstractVector)
    n = length(a)
    ix = collect(1:n)
    n < 2 && return ix
    m = n ÷ 2 + 1
    ir = n
    while true
        if m > 1
            m -= 1
            it = ix[m]
        else
            it = ix[ir]
            ix[ir] = ix[1]
            ir -= 1
            if ir == 1
                ix[1] = it
                return ix
            end
        end
        q = a[it]
        i = m
        j = m + m
        while j <= ir
            j < ir && a[ix[j]] < a[ix[j+1]] && (j += 1)
            if q < a[ix[j]]
                ix[i] = ix[j]
                i = j
                j += j
            else
                j = ir + 1
            end
        end
        ix[i] = it
    end
end

"""
    sample(atoms, teff; nfread, νmax = 0, νmin = 1e12, cνmax = 2, ntail = 21, Δνtail = 0.25, icompt = 0)
    sample(spec, atoms; νcmax, νcmin, cνmax, ntail, Δνtail, scattering, table, sampling)

Set up the continuum frequencies as `INIFRC` does: a first block that runs from `νmax` (0 means `8e11 teff`,
and it is raised to `cνmax` times the highest edge if lower) down to the highest ionization edge, then a set of
points around each edge, with `nfread` setting the spacing between the edges, and finally a tail down to `νmin`.
`ntail > 0` is the number of points of the first block (`NFTAIL`) and `Δνtail` the fraction of the interval at which
it is divided; `ntail ≤ 0` gives a logarithmic grid without edge points. With `icompt > 0` the blocks are
logarithmically spaced. The `spec` method takes `teff` and `nfread` from the model specification and the limits and the tail from the keywords
(the names of [`KEYWORDS`](@ref)), after the adjustments of `NSTPAR`: `νcmax` and `νcmin` below 1e6 are in units of 1e15 and
1e13 Hz, and `cνmax = 0` means 2. Opacity tables (`table ≠ 0`) and opacity sampling (`sampling ≥ 1`, unless the model is LTE-grey)
are not implemented. Other keywords are ignored, so that the result of `parse(Keywords, text)` can be passed on.
"""
function sample(atoms::Atoms{T}, teff::Real; nfread::Integer, νmax::Real = 0.0, νmin::Real = 1e12,
                     cνmax::Real = 2.0, ntail::Integer = 21, Δνtail::Real = 0.25, icompt::Integer = 0) where {T}
    nfread > 0 || throw(ArgumentError("frequencies are read from the model (nfread ≤ 0)"))
    levels = atoms.levels
    nlevel = length(levels)
    dfedg = Float64(Float32(0.01))
    third = 1 / 3
    fth = Float64(Float32(4) / Float32(3))
    nend = ntail
    nfreqc = nfread
    njc = nfreqc ÷ 5
    dnx = 1 - 1 / njc

    ens = arrange([l.E for l in levels])
    frlev = [levels[ens[nlevel-il+1]].E / constants().PLANCK for il in 1:nlevel]
    level = zeros(Int, nlevel)

    nmax = max(nfread, abs(nend) + 1) + 2nlevel + abs(nend) + 8
    ν = zeros(T, nmax)
    wco = zeros(T, nmax)
    wch = zeros(T, nmax)
    index = zeros(Int, nmax)

    ν[1] = νmax <= 0 ? 8e11 * teff : νmax
    il0 = 1
    if ν[1] < cνmax * frlev[il0] && cνmax > 1
        ν[1] = cνmax * frlev[il0]
    else
        while ν[1] < frlev[il0] && il0 < nlevel
            il0 += 1
        end
    end

    # Simpson weights of an interval of width Δ: TLUSTY's value of the middle point 4Δ/3 carries the single-precision
    # constant 4./3., as in the tail below, while the end points use the double-precision 1/3
    simpson!(i0, i1, Δ) = for ij in i0:2:i1
        wco[ij] = fth * Δ
        wco[ij-1] += third * Δ
        wco[ij+1] += third * Δ
        wch[ij] = 0
    end

    if ntail <= 0
        if ntail == -1 || Δνtail == 0
            n1 = nfreqc
            ν[n1] = νmin
            index[1] = index[n1] = 1
            d121 = (ν[1] / ν[n1])^(1 / (n1 - 1))
            for ij in 2:n1-1
                ν[ij] = ν[ij-1] / d121
                index[ij] = 2
            end
            simpson!(2, n1 - 1, ν[1] - ν[2])
        else
            n1 = -ntail
            ν[n1] = Δνtail * ν[1]
            index[1] = index[n1] = 1
            d121 = (ν[1] / ν[n1])^(1 / (n1 - 1))
            for ij in 2:n1-1
                ν[ij] = ν[ij-1] / d121
                index[ij] = 2
            end
            simpson!(2, n1 - 1, ν[1] - ν[2])
            n2 = nfreqc
            index[n1] = index[n1+1] = 1
            d121 = (ν[n1] / νmin)^(1 / (n2 - n1))
            for ij in n1+1:n2
                ν[ij] = ν[ij-1] / d121
                index[ij] = 2
            end
            simpson!(n1 + 1, n2 - 1, ν[n1] - ν[n1+1])
        end
    else
        nfreqc = nend + 1
        ν[nend] = (1 + dfedg) * frlev[il0]
        ν[nend+1] = (1 - dfedg) * frlev[il0]
        nend1 = nend ÷ 2 + 1
        xend = 1 / (nend1 - 1)
        ν[nend1] = ν[1] - (1 - Δνtail) * (ν[1] - ν[nend])
        index[nend+1] = 1

        # high-frequency tail: a two-part Simpson integration, first from the highest frequency to the division
        index[1] = index[nend1] = 1
        d121 = icompt > 0 ? (ν[1] / ν[nend1])^xend : xend * (ν[1] - ν[nend1])
        for ij in 2:nend1-1
            ν[ij] = icompt > 0 ? ν[ij-1] / d121 : ν[ij-1] - d121
            index[ij] = 2
        end
        simpson!(2, nend1 - 1, ν[1] - ν[2])

        # then from the division to the first edge
        if nend1 < nend
            index[nend] = index[nend+1] = 1
            d121 = icompt > 0 ? (ν[nend1] / ν[nend])^xend : xend * (ν[nend1] - ν[nend])
            for ij in nend1+1:nend-1
                ν[ij] = icompt > 0 ? ν[ij-1] / d121 : ν[ij-1] - d121
                index[ij] = 2
            end
            simpson!(nend1 + 1, nend - 1, ν[nend1] - ν[nend1+1])
        end

        # the highest edge
        haend = (ν[nend] - ν[nend+1]) / 2
        xend = 1 / (nend - 1)
        wco[nend] += haend
        wco[nend+1] += haend
        wch[1] = 0
        wch[nend] = haend
        level[ens[nlevel]] = nend
        il0 = nlevel
        νmin <= 0 && (νmin = 1e12)
        frclst = frlev[il0]
        while frclst < νmin
            il0 -= 1
            frclst = frlev[il0]
        end
        il0 = 2

        while true
            frc0 = dnx * ν[nfreqc]
            if frc0 < frclst
                nfreqc += 2
                ν[nfreqc-1] = (1 + dfedg) * frclst
                ν[nfreqc] = (1 - dfedg) * frclst
                index[nfreqc-1] = index[nfreqc] = 1
                wco[nfreqc] += (ν[nfreqc-1] - ν[nfreqc]) / 2
                wco[nfreqc-1] += (ν[nfreqc-2] - ν[nfreqc]) / 2
                wco[nfreqc-2] += (ν[nfreqc-2] - ν[nfreqc-1]) / 2
                wch[nfreqc-1] = (ν[nfreqc-1] - ν[nfreqc]) / 2
                wch[nfreqc-2] = (ν[nfreqc-2] - ν[nfreqc-1]) / 2
                level[ens[nlevel-il0+1]] = nfreqc - 1
                for il in il0+1:nlevel
                    ils = ens[nlevel-il+1]
                    level[ils] = frlev[il] < νmin ? 0 : nfreqc - 1
                end
                d121 = xend * (ν[nfreqc] - νmin)
                for ij in nfreqc+1:nfreqc+nend-1
                    ν[ij] = ν[ij-1] - d121
                    index[ij] = 2
                    wch[ij] = 0
                end
                index[nfreqc+nend-1] = 1
                for ij in nfreqc+1:2:nfreqc+nend-2
                    wco[ij] = fth * d121
                    wco[ij-1] += third * d121
                    wco[ij+1] += third * d121
                end
                wch[nfreqc] = third * d121
                nfreqc += nend - 1
                break
            end
            df0 = frlev[il0] + Float64(Float32(0.1)) * (ν[nfreqc] - frc0)
            frtl = (1 + dfedg) * frlev[il0]
            if frc0 > df0
                nfreqc += 1
                ν[nfreqc] = frc0
                index[nfreqc] = 2
                wco[nfreqc] += (ν[nfreqc-1] - ν[nfreqc]) / 2
                wco[nfreqc-1] += (ν[nfreqc-1] - ν[nfreqc]) / 2
                wch[nfreqc-1] = (ν[nfreqc-1] - ν[nfreqc]) / 2
            elseif frtl < ν[nfreqc]
                nfreqc += 2
                ν[nfreqc-1] = frtl
                ν[nfreqc] = (1 - dfedg) * frlev[il0]
                index[nfreqc-1] = index[nfreqc] = 1
                wco[nfreqc] += (ν[nfreqc-1] - ν[nfreqc]) / 2
                wco[nfreqc-1] += (ν[nfreqc-2] - ν[nfreqc]) / 2
                wco[nfreqc-2] += (ν[nfreqc-2] - ν[nfreqc-1]) / 2
                wch[nfreqc-1] = (ν[nfreqc-1] - ν[nfreqc]) / 2
                wch[nfreqc-2] = (ν[nfreqc-2] - ν[nfreqc-1]) / 2
                level[ens[nlevel-il0+1]] = nfreqc - 1
                il0 += 1
            else
                level[ens[nlevel-il0+1]] = nfreqc - 1
                il0 += 1
            end
        end
    end

    # first and last grid point of each continuum
    nt = length(atoms.transitions)
    ranges = fill(1:0, nt)
    for (k, t) in enumerate(atoms.transitions)
        isline(t) && continue
        stop = 0
        fr01 = abs(t.mode) in (5, 15) ? t.νcut : t.ν
        for ij in 1:nfreqc
            ν[ij] >= fr01 && (stop = ij)
        end
        ranges[k] = 1:stop
    end
    Frequencies{T}(ν[1:nfreqc], wco[1:nfreqc], wch[1:nfreqc], index[1:nfreqc], level, ranges)
end

function sample(spec::Spec, atoms::Atoms; table::Integer = 0, sampling::Integer = 0, νcmax::Real = 0.0, νcmin::Real = 1e12,
                     cνmax::Real = 0.0, ntail::Integer = 21, Δνtail::Real = 0.25, scattering::Integer = 0, kw...)
    spec.object isa Star || throw(ArgumentError("the frequency grid of accretion disks is not implemented"))
    teff = spec.object.teff
    table == 0 || throw(ArgumentError("frequency grids for opacity tables (ioptab ≠ 0) are not implemented"))
    (spec.ltgrey ? 0 : sampling) == 0 || throw(ArgumentError("opacity-sampling frequency grids (ispodf ≥ 1) are not implemented"))
    sample(atoms, teff; nfread = spec.nfread, νmax = scale(νcmax, FREQUENCY_UNIT_CONTINUUM),
                νmin = scale(νcmin, FREQUENCY_UNIT_LINE), cνmax = cνmax == 0 ? 2.0 : cνmax, ntail, Δνtail, icompt = scattering)
end
