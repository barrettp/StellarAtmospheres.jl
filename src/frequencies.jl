const ANGSTROM_PER_CM = 1e8
const CM_PER_KM = 1e5
const VELOCITY_LIMIT = 1e3         # a microturbulent velocity below this is in km/s, above it in cm/s (NSTPAR)
const BELOW_LIMIT = 0.99999999     # puts the two ends of a superline just below its limits (ODFHYS)
const WIDENING = 0.75              # by which the steps of the third interval of a superline shrink until it fits

"""
How a frequency grid treats the lines (`ISPODF`): [`Explicit`](@ref) or [`Sampled`](@ref).
"""
abstract type Treatment end

"""
    Explicit([background, edges])

Each line has its own frequency points, added to those of the continuum. With an opacity table as the `background` of the
explicit levels, [`TableSections`](@ref) at the points of the grid, the continuum points are the `edges` points about the
edges of the levels and then those of the table.
"""
struct Explicit{B<:Union{Nothing,TableSections}} <: Treatment
    background::B
    edges::Int
end

Explicit() = Explicit(nothing, 0)

"""
    Sampled(nodes, centre, νstart, νcoarse, Δ)

One grid, fine around the lines, samples their opacity (`sampling`). `nodes` are the points at which the continuum
cross-sections are evaluated (`IFREQB`), and `centre` has for each transition the point at the middle of its line, 0 if
there is none (`IJTC`). `νstart` is the frequency below which the lines are sampled (`FRS1`), `νcoarse` that below which the
steps are coarse (`FRS2`) and `Δ` the step in log ν that the grid has at the lines of iron (`DXNU`).
"""
struct Sampled <: Treatment
    nodes::Vector{Int}
    centre::Vector{Int}
    νstart::Float64
    νcoarse::Float64
    Δ::Float64
end

"""
    Frequencies{T,G<:Treatment}

The frequency grid of an atmosphere model. The points `ν` begin with the `continuum` points, in decreasing order
(`INIFRC`), and go on with the points of each explicit line, also in decreasing order: first the classical lines
(`LINSET`), then the merged superlines (`ODFHYS`). `w` are the quadrature weights for integrals over frequency
(`SRTFRQ`) and `wch` the part of the continuum weights that belongs to the intervals (used by the linearization).
`index` is 1 for the end points of Simpson intervals, the points next to an ionization edge and the points of lines,
and 2 for the interior points of the continuum intervals (`IJX` of `INIFRC`). `level` has for each level the grid
point just above its ionization edge, 0 if the edge is outside the grid (`IJFL`).

`range` has for each transition the grid points at which its continuum acts, or the points of its line (`IFR0` and
`IFR1`). `order` lists the grid points in order of decreasing frequency (`JIK`), and `span` has for each line the
positions in `order` that lie within the line, its own points and those of the continuum and of the lines that overlap
it (`KFR0` and `KFR1`), so that the line acts at the points `order[span[k]]`.

The `treatment` tells what the grid was made for. A [`Sampled`](@ref) grid is a single decreasing sequence, whose first
`continuum` points are those above the lines, and the `range` and `span` of a line are the same points.
"""
struct Frequencies{T<:Real,G<:Treatment}
    ν::Vector{T}
    w::Vector{T}
    wch::Vector{T}
    index::Vector{Int}
    level::Vector{Int}
    range::Vector{UnitRange{Int}}
    continuum::Int
    order::Vector{Int}
    span::Vector{UnitRange{Int}}
    treatment::G
end

# the points at which the continuum cross-sections are evaluated
nodes(f::Frequencies) = nodes(f.treatment, f)
nodes(::Explicit{Nothing}, f::Frequencies) = 1:f.continuum
# with an opacity table the points of its frequencies follow those of the edges, and only those are interpolated between
nodes(e::Explicit, ::Frequencies) = 1:e.edges

# whether the cross-sections at the point `ij` are those of its own frequency, and not interpolated
direct(::Treatment, f::Frequencies, ij::Integer) = false
direct(::Explicit, f::Frequencies, ij::Integer) = ij <= f.continuum

# the opacity table that is the background of the explicit levels on a grid
background(f::Frequencies) = background(f.treatment)
background(::Treatment) = nothing
background(e::Explicit) = e.background
nodes(s::Sampled, ::Frequencies) = s.nodes

Base.length(f::Frequencies) = length(f.ν)
Base.show(io::IO, f::Frequencies) = print(io, "Frequencies(", length(f), " points, ", f.ν[f.order[end]], " ≤ ν ≤ ",
    f.ν[f.order[1]], " Hz)")

# The points of the grid that the Rosseland mean of the grey model of a star is taken over. MEANOP stops at the continuum
# points, whose weights are those of the whole grid, so that its integral has gaps where the points of lines are
gauge(::Behaviour, freq) = eachindex(freq.ν)
gauge(::Tlusty208, freq) = 1:freq.continuum

# The positions in `order` from the first to the last point of a line (KFR0 and KFR1). Of two points with the same
# frequency the sort can put either first, and TLUSTY counts a line at all of its own points (IJLIN).
enclose(position::AbstractVector, own::AbstractUnitRange) =
    isempty(own) ? (1:0) : UnitRange(extrema(view(position, own))...)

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

# The microturbulent velocity in cm/s: `ξ` is in km/s if below VELOCITY_LIMIT (NSTPAR). That of the turbulent pressure
# is none for a negative ξ, which only broadens the lines, or with turbpressure = false.
stir(ξ::Real) = abs(ξ) < VELOCITY_LIMIT ? CM_PER_KM * abs(ξ) : float(abs(ξ))
stir(ξ::Real, turbpressure::Bool) = turbpressure && ξ > 0 ? stir(ξ) : zero(stir(ξ))

# the Doppler width of a line at ν of atoms of mass m at the temperature T with the microturbulent velocity ξ in cm/s
function broaden(ν::Real, T::Real, m::Real, ξ::Real)
    K = constants()
    ν * (1 / (K.LIGHT / ANGSTROM_PER_CM)) * sqrt(2 * K.BOLTZMANN / m * T + ξ^2)
end

"""
    space(sampling::Sampling) -> Vector

The distances of the points of a line from its centre, in Doppler widths and increasing, as `LINSET` places them:
equidistant (schemes 1 and 2), in intervals that double away from the centre (3), or as read from the data file (4).
"""
function space(p::Sampling{I,T}) where {I,T}
    n, xmax, scheme = p.nν, p.xmax, mod(abs(p.scheme), 10)
    n > 1 || return zeros(T, n)
    if scheme == 1 || scheme == 2
        x₀ = min(xmax, zero(T))
        h = abs(x₀ + xmax) / (n - 1)
        return [x₀ + (i - 1) * h for i in 1:n]
    elseif scheme == 3
        isodd(n) || throw(ArgumentError("a line of scheme 3 needs an odd number of points, not $n"))
        m = (n - 1) ÷ 2
        intervals = xmax < 0 ? m ÷ 2 : m            # on one side of the centre
        x = zeros(T, n)
        width = one(T)
        for i in 1:intervals
            width *= 2
            x[2i+1] = width - 1
            x[2i] = width - 1 - width / 4
        end
        x .*= abs(xmax) / (width - 1)
        xmax < 0 || return x
        mod(n, 4) == 1 || throw(ArgumentError("a symmetric line of scheme 3 needs 4j + 1 points, not $n"))
        half = x[2:m+1]
        return [-reverse(half); zero(T); half]
    elseif scheme == 4
        return p.grid[1]
    end
    throw(ArgumentError("unknown sampling scheme $(p.scheme) of a line"))
end

"""
    spread(sampling::Sampling, ν₀, Δν) -> Vector
    spread(superline::Superline, ν₀, Δν, νlim) -> Vector

The frequencies of the points of a line, in decreasing order: of a classical line centred at `ν₀` with the Doppler
width `Δν`, and of a merged superline that begins at `ν₀`, the frequency of the lowest line of the series, and ends
at the series limit `νlim` (`ODFHYS`).
"""
spread(p::Sampling, ν₀::Real, Δν::Real) = [ν₀ - Δν * x for x in space(p)]

function spread(s::Superline, ν₀::Real, Δν::Real, νlim::Real)
    below = spell(behaviour(), BELOW_LIMIT)     # a single-precision literal in TLUSTY, so that it is 1 there
    third = 1 / 3
    n₁, n₂, n₃ = s.n
    Δ₁, Δ₂, Δ₃ = s.Δx
    ν = [below * ν₀, float(ν₀)]
    extend!(n, Δx) = for _ in 2:n
        push!(ν, ν[end] + Δx * Δν)
    end
    extend!(n₁, Δ₁)
    extend!(n₂, Δ₂)
    extend!(n₃, Δ₃)
    top = below * νlim
    last_below = findlast(<(top), view(ν, 1:length(ν)-1))
    if last_below == length(ν) - 1              # the three intervals end below the limit
        while ν[end] >= top
            Δ₃ *= WIDENING
            resize!(ν, length(ν) - (n₃ - 1))
            extend!(n₃, Δ₃)
        end
        step = (top - ν[end]) / (s.n₄ - 1)
        append!(ν, (top - j * step for j in s.n₄-2:-1:1))
        push!(ν, top)
    else                                        # they reach the limit: three points up to it
        resize!(ν, last_below)
        step = (top - ν[end]) * third
        push!(ν, ν[end] + step, top - step, top)
    end
    reverse!(ν)
end

# the frequencies of the points of the explicit line k
function locate(atoms::Atoms, k::Integer, teff::Real, ξ::Real)
    t = atoms.transitions[k]
    ion = atoms.ions[t.ion]
    mode = abs(t.mode)
    mode in (3, 4) && throw(ArgumentError("lines with opacity distribution functions (|mode| = $mode) are not implemented"))
    if mode == 2
        K = constants()
        n, m = atoms.levels[t.lower].n, atoms.levels[t.upper].n
        term(n) = 1 / (n * n)
        edge = K.RYD * ion.iz^2
        ν₀ = edge * (term(n) - (term(m) + term(m - 1)) / 2)
        return spread(t.data.superline, ν₀, broaden(ν₀, teff, K.HMASS, ξ), edge * term(n))
    end
    p = t.sampling
    p.scheme != 0 || throw(ArgumentError("transition $k: a line without a sampling scheme is not implemented"))
    spread(p, t.ν, broaden(t.ν, p.T_std, ELEMENTS[ion.atom].weight * constants().HMASS, ξ))
end

# TLUSTY's correction from the top takes a step beyond the last point of a grid without edges or lines that has an even
# number of points, and its correction from the bottom then goes over the whole grid a second time
overrun(::Tlusty, n::Integer) = n
overrun(::Corrected, n::Integer) = n - 1
repeats(::Tlusty) = true
repeats(::Corrected) = false

# whether the grid point `p` (0 for none) of a line, one past the continuum points, ends Simpson's correction
halts(::Corrected, p::Integer, continuum::Integer, kept::AbstractVector{Bool}) = p > continuum
halts(::Tlusty, p::Integer, continuum::Integer, kept::AbstractVector{Bool}) = p > continuum && kept[p]

# The quadrature weights of the grid (`SRTFRQ`): half the distance between the two neighbours in frequency, with
# Simpson's correction from both ends as far as the first line or ionization edge
function reweigh!(w::AbstractVector, ν::AbstractVector, wch::AbstractVector, order::AbstractVector, continuum::Integer,
                  kept::AbstractVector{Bool} = trues(length(order)))
    b = behaviour()
    n = length(order)
    points = [p for p in 1:n if kept[order[p]]]           # the trapezoidal rule over the points that are kept
    fill!(w, 0)
    for (i, p) in enumerate(points)
        above = p == 1 ? 1 : points[i-1]
        below = p == n ? n : points[i+1]
        w[order[p]] = (ν[order[above]] - ν[order[below]]) / 2
    end
    fth = spell(b, 4 / 3)
    sixth = 1 / 6
    # correct the pairs of intervals with the middle points `middle`; false if a line or an edge stops it
    function correct!(middle, step, outer)
        for p in middle
            mid = order[p]
            far = p + step <= n ? order[p+step] : 0
            any(p -> halts(b, p, continuum, kept), (mid, far)) && return false
            wch[mid] == 0 || return false
            w[outer] -= sixth * w[mid]
            far == 0 || (w[far] -= sixth * w[mid])
            w[mid] *= fth
            outer = far
        end
        true
    end
    whole = correct!(2:2:overrun(b, n), 1, order[1])
    (whole && !repeats(b)) || correct!(n-1:-2:3, -1, order[n])
    w[.!kept] .= 0                          # a correction carried over dropped points leaves weights on them
    w
end

"""
    sample(atoms, teff; nfread, νmax = 0, νmin = 1e12, cνmax = 2, ntail = 21, Δνtail = 0.25, icompt = false, ξ = 0)
    sample(spec, atoms; νcmax, νcmin, cνmax, ntail, Δνtail, scattering, table, sampling, ξ)

Set up the frequency grid. The continuum points come as `INIFRC` places them: a first block that runs from `νmax` (0 means `8e11 teff`,
and it is raised to `cνmax` times the highest edge if lower) down to the highest ionization edge, then a set of
points around each edge, with `nfread` setting the spacing between the edges, and finally a tail down to `νmin`.
`ntail > 0` is the number of points of the first block (`NFTAIL`) and `Δνtail` the fraction of the interval at which
it is divided; `ntail ≤ 0` gives a logarithmic grid without edge points. With `icompt` the blocks are
logarithmically spaced.

Each explicit line then gets its own points, with the Doppler width at the standard temperature of the line and the
microturbulent velocity `ξ` (km/s if below 1000, else cm/s), and the weights of the whole grid are set from the points
in order of frequency (`SRTFRQ`). Lines with opacity distribution functions (|mode| = 3 or 4) are not implemented,
nor is the thinning of the grid that TLUSTY does with Compton scattering, so that lines need `icompt = false`.

The `spec` method takes `teff` and `nfread` from the model specification and the limits and the tail from the keywords
(the names of [`KEYWORDS`](@ref)), after the adjustments of `NSTPAR`: `νcmax` and `νcmin` below 1e6 are in units of 1e15 and
1e13 Hz, and `cνmax = 0` means 2. Opacity tables (`table`)
are not implemented. With `sampling` the grid is that of opacity sampling, [`sample(Sampled, …)`](@ref sample), unless
the model is LTE-grey. Other keywords are ignored, so that the result of `parse(Keywords, text)` can be passed on.
"""
function sample(atoms::Atoms{T}, teff::Real; nfread::Integer, νmax::Real = 0.0, νmin::Real = 1e12,
                     cνmax::Real = 2.0, ntail::Integer = 21, Δνtail::Real = 0.25, icompt::Bool = false,
                     ξ::Real = 0.0, background::Union{Nothing,OpacityTable} = nothing, nfreqtable::Integer = 0,
                     keepopacity::Bool = false) where {T}
    nfread > 0 || throw(ArgumentError("frequencies are read from the model (nfread ≤ 0)"))
    background === nothing || ntail > 1 ||
        throw(ArgumentError("a grid with the frequencies of an opacity table needs a tail: ntail = $ntail"))
    levels = atoms.levels
    nlevel = length(levels)
    dfedg = Float64(Float32(0.01))
    third = 1 / 3
    fth = spell(behaviour(), 4 / 3)
    nend = ntail
    nfreqc = nfread
    njc = nfreqc ÷ 5
    dnx = 1 - 1 / njc

    ens = arrange([l.E for l in levels])
    frlev = [levels[ens[nlevel-il+1]].E / constants().PLANCK for il in 1:nlevel]
    level = zeros(Int, nlevel)

    ν₁ = νmax <= 0 ? 8e11 * teff : νmax
    νfloor = νmin <= 0 ? 1e12 : νmin
    # the steps from the highest frequency down to the last edge, each by the factor dnx at least, and the edges and tails
    steps = ceil(Int, log(max(ν₁, cνmax * first(frlev)) / νfloor) / -log(dnx))
    nmax = max(nfread, abs(nend) + 1) + max(steps, 0) + 2nlevel + 2abs(nend) + 8
    ν = zeros(T, nmax)
    wco = zeros(T, nmax)
    wch = zeros(T, nmax)
    index = zeros(Int, nmax)

    ν[1] = ν₁
    il0 = 1
    if ν[1] < cνmax * frlev[il0] && cνmax > 1
        ν[1] = cνmax * frlev[il0]
    else
        while ν[1] < frlev[il0] && il0 < nlevel
            il0 += 1
        end
    end

    # Simpson weights of an interval of width Δ. TLUSTY has the single-precision constant 4./3. for the middle point,
    # here and in the tail below, and the double-precision 1/3 for the end points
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
        d121 = icompt ? (ν[1] / ν[nend1])^xend : xend * (ν[1] - ν[nend1])
        for ij in 2:nend1-1
            ν[ij] = icompt ? ν[ij-1] / d121 : ν[ij-1] - d121
            index[ij] = 2
        end
        simpson!(2, nend1 - 1, ν[1] - ν[2])

        # then from the division to the first edge
        if nend1 < nend
            index[nend] = index[nend+1] = 1
            d121 = icompt ? (ν[nend1] / ν[nend])^xend : xend * (ν[nend1] - ν[nend])
            for ij in nend1+1:nend-1
                ν[ij] = icompt ? ν[ij-1] / d121 : ν[ij-1] - d121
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

    edges = nfreqc
    νc, wch = widen(background, ν[1:nfreqc], wch[1:nfreqc]; nfreqtable, νmin, ntail, dfedg)
    nfreqc = length(νc)

    # first and last grid point of each continuum
    nt = length(atoms.transitions)
    ranges = fill(1:0, nt)
    for (k, t) in enumerate(atoms.transitions)
        isline(t) && continue
        stop = 0
        fr01 = abs(t.mode) in (5, 15) ? t.νcut : t.ν
        for ij in 1:nfreqc
            νc[ij] >= fr01 && (stop = ij)
        end
        ranges[k] = 1:stop
    end

    # the points of the explicit lines follow those of the continuum, the merged superlines last
    lines = [k for (k, t) in enumerate(atoms.transitions) if isline(t) && t.mode != 0]
    isempty(lines) || !icompt || throw(ArgumentError("lines with Compton scattering are not implemented"))
    merged(k) = abs(atoms.transitions[k].mode) == 2
    ξ₀ = stir(ξ)
    νs = copy(νc)
    for k in [filter(!merged, lines); filter(merged, lines)]
        own = locate(atoms, k, teff, ξ₀)
        ranges[k] = length(νs) .+ (1:length(own))
        append!(νs, own)
    end
    n = length(νs)
    w = [wco[1:edges]; zeros(T, n - edges)]                 # SRTFRQ sets them all again
    wchs = [wch; zeros(T, n - nfreqc)]
    order = reverse!(arrange(νs))
    order[1] <= nfreqc && order[n] <= nfreqc ||
        throw(ArgumentError("a line reaches beyond the continuum grid (change νmax or νmin)"))
    reweigh!(w, νs, wchs, order, nfreqc)
    position = invperm(order)
    span = fill(1:0, nt)
    for k in lines
        span[k] = enclose(position, ranges[k])
    end
    Frequencies(νs, w, wchs, [index[1:edges]; ones(Int, n - edges)], level, ranges, nfreqc, order, span,
                lay(background, νs, edges; keepopacity))
end

# The continuum points with those of an opacity table, after those about the edges (INIFRT): the frequencies of the table,
# and `ntail` points below them down to νmin. INIFRT leaves unset what stops Simpson's correction of the weights at the
# edges (WCH), so that it goes over the unevenly spaced points down to the first line.
widen(::Nothing, ν::AbstractVector, wch::AbstractVector; kw...) = ν, wch

function widen(table::OpacityTable, ν::AbstractVector{T}, wch::AbstractVector; nfreqtable::Integer, νmin::Real,
               ntail::Integer, dfedg::Real) where {T}
    own = sample(table; nfreqtable).ν
    low = table.ν[end]
    if low > νmin
        step = log((1 - dfedg) * low / νmin) / (ntail - 1)
        append!(own, exp(log(νmin) + step * (k - 1)) for k in ntail:-1:1)
    end
    νs = T[ν; own]
    νs, uneven(behaviour(), νs)
end

# the flags that stop Simpson's correction: at every point of the grid of a table it is the trapezoidal rule
uneven(::Tlusty, ν::AbstractVector) = zero(ν)
uneven(::Corrected, ν::AbstractVector) = one.(ν)

# the treatment of a grid with the frequencies of its opacity table, if it has one
lay(::Nothing, ν, edges; kw...) = Explicit()

function lay(table::OpacityTable, ν::AbstractVector, edges::Integer; keepopacity::Bool)
    own = !keepopacity ? table : OpacityTable(table.lnT, table.lnρ, table.ν, table.lnκ)
    Explicit(tabulate(own, ν), Int(edges))
end

# a grid with the opacity of a table as the background of the explicit levels (ioptab > 0)
function sample(spec::Spec, atoms::Atoms, background::OpacityTable; table::Union{Nothing,Symbol} = :hybrid, kw...)
    table === :hybrid || throw(ArgumentError("a table beside explicit levels takes table = :hybrid: a full table takes TableSections"))
    sample(spec, atoms; kw..., table, background)
end

function sample(spec::Spec, atoms::Atoms; table::Union{Nothing,Symbol} = nothing,
                     sampling::Union{Nothing,Symbol} = nothing, νcmax::Real = 0.0, νcmin::Real = 1e12,
                     cνmax::Real = 0.0, ntail::Integer = 21, Δνtail::Real = 0.25, scattering::Bool = false,
                     ξ::Real = 0.0,
                     tsnu::Real = 0.0, vtnu::Real = 0.0, νlinemax::Real = 4.5, νsamplemin::Real = 3.0,
                     Δνsample::Real = 0.75, ielnu::Integer = 0, background::Union{Nothing,OpacityTable} = nothing,
                     nfreqtable::Integer = 0, keepopacity::Bool = false, kw...)
    admit(:table, table); admit(:sampling, sampling)
    teff = emit(spec.object)
    table === nothing || background !== nothing ||
        throw(ArgumentError("a grid for an opacity table (ioptab ≠ 0) takes it: sample(spec, atoms, table)"))
    νmax, νmin = scale(νcmax, FREQUENCY_UNIT_CONTINUUM), scale(νcmin, FREQUENCY_UNIT_LINE)
    cνmax = cνmax == 0 ? margin(spec.object) : cνmax
    if (spec.ltgrey ? nothing : sampling) === nothing                       # NSTPAR: no opacity sampling for the LTE-grey model
        return sample(atoms, teff; nfread = spec.nfread, νmax, νmin, cνmax, ntail, Δνtail, icompt = scattering, ξ,
                      background, nfreqtable, keepopacity)
    end
    background === nothing || throw(ArgumentError("opacity sampling with an opacity table is not implemented"))
    !scattering || throw(ArgumentError("opacity sampling with Compton scattering is not implemented"))
    sample(Sampled, atoms, teff; νmax, νmin, cνmax, ntail, Δνtail, ξ, tsnu, vtnu, νlinemax, νsamplemin, Δνsample, ielnu,
           sampling)
end
