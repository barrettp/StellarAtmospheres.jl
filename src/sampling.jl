# Opacity sampling (`sampling`): one frequency grid, fine around the lines and coarse elsewhere, at whose points the
# opacities of all the lines that reach them are added (subroutine INIFRS of TLUSTY).

const SAMPLING_CORE = 0.375          # the spacing near a line, in Doppler widths of its element
const SAMPLING_WING = 20.0           # by which it widens farther from the line
const SAMPLING_REACH = 24.0          # how far the narrow spacing reaches on each side of a line, in such spacings
const SAMPLING_SPACING = 50.0        # the spacing between the lines, in Doppler widths of hydrogen
const SAMPLING_COARSE = 5.0          # by which that widens below the frequency set by cnu2
const SAMPLING_ABOVE = 1.000001      # the point just above an ionization edge, a single-precision literal in TLUSTY
const SAMPLING_BELOW = 0.999999      # the point just below one, likewise
const THERMAL_LIMIT = 1e4            # a velocity vtnu below this is in km/s

# a frequency of the model atoms at which the spacing of the grid may change, of transition `k`: `class` is that of the
# spacing that begins or ends there (ITJNU), 0 for an ionization edge
struct Mark{T<:Real}
    ν::T
    k::Int
    class::Int
end

# the continuum from level i to the ground level of the next ion, or else to the level above that one; 0 if none
function seek(atoms::Atoms, i::Integer)
    nnext = atoms.ions[atoms.levels[i].ion].nnext
    for upper in (nnext, nnext + 1)
        k = findfirst(t -> !isline(t) && t.lower == i && t.upper == upper, atoms.transitions)
        k === nothing || return k
    end
    0
end

# The frequencies at which the spacing changes: the edges of the continua and, of each line, its centre and its two ends,
# and for a wide line the two points out to which the narrow spacing goes. `step` are the spacings, those of the narrow
# class first. Also returns for each line its lower end.
function mark(atoms::Atoms, elements::AbstractVector{<:Integer}, step::AbstractVector, teff::Real, ξ::Real)
    b = behaviour()
    n = length(elements)
    ends = 2n + 1
    marks = Mark{Float64}[]
    bottom = zeros(length(atoms.transitions))
    for (k, t) in enumerate(atoms.transitions)
        mode = abs(t.mode)
        (mode == 0 || t.ν == 0) && continue
        isline(t) && mode in (3, 4) && continue                  # the lines of iron have no points of their own (`IRON`)
        if !isline(t)
            push!(marks, Mark(t.ν, k, 0))
            continue
        end
        atom = findfirst(==(atoms.ions[t.ion].atom), elements)
        continuum = seek(atoms, t.lower)
        edge = continuum == 0 ? 0.0 : atoms.transitions[continuum].ν
        if mode == 2
            # a superline reaches from the edge of its level down to the lower end of the line listed before it
            previous = k > 1 ? atoms.transitions[k-1] : nothing
            (continuum != 0 && previous !== nothing && isline(previous) && abs(previous.mode) == 1) ||
                throw(ArgumentError("transition $k: a superline needs a continuum and a line before it"))
            bottom[k] = last(locate(atoms, k - 1, teff, ξ))
            push!(marks, Mark(store(b, SAMPLING_BELOW) * edge, k, atom), Mark(bottom[k], k, ends))
            continue
        end
        own = locate(atoms, k, teff, ξ)
        top, bottom[k] = first(own), last(own)
        wide = log(top) - log(bottom[k]) > SAMPLING_REACH * step[atom]
        top > edge > t.ν && (top = store(b, SAMPLING_BELOW) * edge)
        push!(marks, Mark(t.ν, k, atom), Mark(top, k, wide ? n + atom : atom), Mark(bottom[k], k, ends))
        wide && push!(marks, Mark(exp(log(t.ν) + SAMPLING_REACH * step[atom]), k, atom),
                      Mark(exp(log(t.ν) - SAMPLING_REACH * step[atom]), k, n + atom))
    end
    marks, bottom
end

# Append to the grid the points between its end and the frequencies of the marks, taken from the highest one down, with
# the narrowest spacing that reaches each place. Returns for each transition the first and the last point between its
# marks, and the point at the centre of a line (IFR0, IFR1 and IJTC).
function march!(ν::AbstractVector, marks::AbstractVector{<:Mark}, atoms::Atoms, step::AbstractVector,
                floor::AbstractVector, bottom::AbstractVector, natom::Integer, νstart::Real, νcoarse::Real, νmin::Real)
    b = behaviour()
    above, below = store(b, SAMPLING_ABOVE), store(b, SAMPLING_BELOW)
    nt = length(atoms.transitions)
    top, stop, centre = zeros(Int, nt), zeros(Int, nt), zeros(Int, nt)
    order = arrange(step)                        # the spacings from the narrowest, as at the start
    reach = SAMPLING_REACH

    function extend!(x₀, x₁, spacing)
        count = trunc(Int, (x₀ - x₁) / spacing) + 1
        δ = (x₀ - x₁) / count
        for _ in 1:count
            push!(ν, exp(log(ν[end]) - δ))
        end
    end
    # the mark is passed: its spacing applies from here down to where the line, or its narrow part, ends
    function pass!(m, x, reach, level)
        t, k, n = atoms.transitions[m.k], m.k, length(ν)
        if top[k] == 0
            top[k] = n
            if m.class <= 2natom
                floor[m.class] = min(floor[m.class], log(t.ν))
                abs(t.mode) == 2 && (floor[m.class] = min(floor[m.class], log(atoms.transitions[k-1].ν)))
            end
            return
        end
        stop[k] = n
        if m.class <= natom
            floor[m.class] = min(floor[m.class], max(log(t.ν) - reach * step[m.class], log(bottom[k])))
        elseif m.class <= 2natom
            floor[m.class] = min(floor[m.class], log(bottom[k]))
        end
        level && log(t.ν) == x && (centre[k] = n)
    end

    x = log(νstart)
    for j in Iterators.reverse(arrange([m.ν for m in marks]))
        m = marks[j]
        m.ν > νstart && continue
        next = log(m.ν)
        if x > next
            i = findfirst(i -> floor[i] < x, order)
            spacing = step[order[i === nothing ? end : i]]
            m.class == 0 && (next = log(above * m.ν))
            extend!(x, next, spacing)
            log(atoms.transitions[m.k].ν) == next && (centre[m.k] = length(ν))
            if m.class == 0
                top[m.k], stop[m.k] = 1, length(ν)
                push!(ν, below * m.ν)
                next = log(ν[end])
            else
                pass!(m, next, reach, false)
            end
        elseif x == next
            if m.class == 0
                ν[end] = above * m.ν
                push!(ν, below * m.ν)
                top[m.k], stop[m.k] = 1, length(ν) - 1
                next = log(ν[end])
            else
                pass!(m, next, reach, true)
            end
        end
        x = next
        if reach == SAMPLING_REACH && ν[end] < νcoarse       # below this the spacings near lines double
            reach /= 2
            step[1:2natom] .*= 2
        end
    end
    x > log(νmin) && extend!(x, log(νmin), step[2natom+2])
    ν[end] = νmin
    top, stop, centre
end

# The points at which the continuum cross-sections are evaluated (IFREQB): those of the high-frequency tail, points
# around each edge and, between the edges, points no farther apart than the coarse spacing. Also sets `level`, the point
# just above the edge of each level. With `sampling = :dense` every point that is not `covered` by a line is one too.
function thin!(level::AbstractVector{<:Integer}, ν::AbstractVector, covered::AbstractVector{Bool}, edges::AbstractVector,
               ens::AbstractVector{<:Integer}, tail::Integer, step::AbstractVector, natom::Integer, νstart::Real,
               νcoarse::Real, νmin::Real)
    nlevel = length(level)
    n = length(ν)
    nodes = collect(1:tail)
    coarse = 2natom + 1
    start, x = tail, log(νstart)
    il = 1
    while il <= nlevel && edges[il] > νstart
        il += 1
    end
    while il <= nlevel + 1
        edge = il <= nlevel ? edges[il] : νmin
        if 1 < il <= nlevel && edge >= edges[il-1]           # an edge as the one before
            level[ens[nlevel-il+1]] = level[ens[nlevel-il+2]]
        elseif edge >= νmin
            i = start
            while ν[i] > edge && i < n
                i += 1
                if nodes[end] < i && (!covered[i] || x - log(ν[i]) > step[coarse])
                    push!(nodes, i)
                    x = log(ν[i])
                end
            end
            il <= nlevel && (level[ens[nlevel-il+1]] = i - 1)
            nodes[end] < i - 1 && push!(nodes, i - 1)
            nodes[end] < i && push!(nodes, i)
            x, start = log(ν[i]), i
        end
        il += 1
        (il <= nlevel ? edges[il] : νmin) < νcoarse && (coarse = 2natom + 2)
    end
    nodes[end] < n && push!(nodes, n)
    nodes
end

# The high-frequency end of the grid: above each edge that lies above νstart, and down to νstart, a two-part Simpson
# integration. Returns the points and their weights.
function head(edges::AbstractVector, νmax::Real, νstart::Real, ntail::Integer, Δνtail::Real)
    b = behaviour()
    ntail > 0 || return [float(νstart)], [0.0]
    n1 = ntail ÷ 2 + 1
    ν, w = [float(νmax)], [0.0]
    third = 1 / 3
    function segment!(low)
        kj = length(ν)
        mid, stop = kj + n1 - 1, kj + ntail - 1
        resize!(ν, stop)
        append!(w, zeros(ntail - 1))
        ν[stop] = low
        ν[mid] = ν[kj] - (1 - Δνtail) * (ν[kj] - ν[stop])
        for (i₀, i₁) in ((kj, mid), (mid, stop))
            Δ = (ν[i₀] - ν[i₁]) / (n1 - 1)
            for i in i₀+1:i₁-1
                ν[i] = ν[i-1] - Δ
            end
            d = third * (ν[i₀] - ν[i₀+1])
            for i in i₀+1:2:i₁-1
                w[i] = 4 * d
                w[i-1] += d
                w[i+1] += d
            end
        end
    end
    il = 1
    while il <= length(edges) && edges[il] > νstart
        segment!(store(b, SAMPLING_ABOVE) * edges[il])
        push!(ν, store(b, SAMPLING_BELOW) * edges[il])
        push!(w, 0.0)
        d = (ν[end-1] - ν[end]) / 2
        w[end-1] += d
        w[end] += d
        il += 1
    end
    segment!(νstart)
    ν, w
end

"""
    sample(Sampled, atoms, teff; νmax = 0, νmin = 1e12, cνmax = 2, ntail = 21, Δνtail = 0.25, ξ = 0, tsnu = 0, vtnu = 0,
           νlinemax = 4.5, νsamplemin = 3, Δνsample = 0.75, ielnu = 0, sampling = :opacity)

The frequency grid of opacity sampling (`INIFRS`): a single set of points, on which all lines are sampled. Above the
frequency `νlinemax * 1e11 * tsnu` (`tsnu = 0` means `teff`) it has Simpson's points around the edges. Below, the points
are equally spaced in `log ν` between the edges and the lines, at 0.375 Doppler widths of the element of a line out to
24 such spacings from its centre, 20 times as far apart beyond that, and 50 Doppler widths of hydrogen apart where there
is no line; below `3.28805e15 / νsamplemin²` the spacings near lines double and reach half as many spacings, and that
between lines is five times as wide. The Doppler widths are those at `tsnu` with the velocity `vtnu` (0 means `ξ`). With
`sampling = :opacity` and `Δνsample > 0`, lines of the last explicit element, or of element `ielnu`, set no spacing
wider than
`Δνsample` of their Doppler widths anywhere below `3.28805e15 / νsamplemin²`.

A line reaches as far as its own points would in an explicit treatment, and not below the edge of its lower level; a
merged superline from that edge down to the lower end of the line listed before it. Lines with |mode| = 3 or 4 (the
iron-peak elements) have no grid points of their own; their cross-sections are those of `blanket`, which sum the lines of
the files of Kurucz over the points of this grid.
"""
function sample(::Type{Sampled}, atoms::Atoms{T}, teff::Real; νmax::Real = 0.0, νmin::Real = 1e12, cνmax::Real = 2.0,
                ntail::Integer = 21, Δνtail::Real = 0.25, ξ::Real = 0.0, tsnu::Real = 0.0, vtnu::Real = 0.0,
                νlinemax::Real = 4.5, νsamplemin::Real = 3.0, Δνsample::Real = 0.75, ielnu::Integer = 0,
                sampling::Union{Nothing,Symbol} = :opacity) where {T}
    levels, transitions = atoms.levels, atoms.transitions
    K = constants()
    elements = unique(i.atom for i in atoms.ions)
    natom = length(elements)
    ξ₀ = stir(ξ)
    Tν = tsnu == 0 ? float(teff) : float(tsnu)
    vν = vtnu == 0 ? ξ₀ : vtnu < THERMAL_LIMIT ? CM_PER_KM * vtnu : float(vtnu)
    νstart = νlinemax * FREQUENCY_UNIT_TEFF * Tν
    νcoarse = SERIES_FREQUENCY / νsamplemin / νsamplemin
    mass(Z) = ELEMENTS[Z].weight * K.HMASS
    width(c, Z) = broaden(c, Tν, mass(Z), vν)            # c Doppler widths of element Z as a step in log ν

    narrow = [width(SAMPLING_CORE, Z) for Z in elements]
    step = [narrow; SAMPLING_WING .* narrow; width(SAMPLING_SPACING, 1)]
    push!(step, SAMPLING_COARSE * step[end])
    floor = [fill(log(νstart), 2natom); log(νcoarse); log(νmin)]
    if sampling === :opacity && Δνsample > 0
        push!(step, width(Δνsample, ielnu > 0 ? ielnu : elements[end]))
        push!(floor, log(νcoarse))
    else
        push!(step, step[end])
        push!(floor, log(νstart))
    end

    nlevel = length(levels)
    ens = arrange([l.E for l in levels])
    edges = [levels[ens[nlevel-il+1]].E / K.PLANCK for il in 1:nlevel]
    0 < νmax < 1.01 * edges[1] && throw(ArgumentError("an ionization edge lies above νmax (frcmax)"))
    νmax = νmax > 0 ? float(νmax) : edges[1] * cνmax
    if νstart > νmax
        νmax, ntail = νstart, 0
    end

    ν, w = head(edges, νmax, νstart, ntail, Δνtail)
    tail = length(ν)
    marks, bottom = mark(atoms, elements, step, teff, ξ₀)
    top, stop, centre = march!(ν, marks, atoms, step, floor, bottom, natom, νstart, νcoarse, νmin)
    level = zeros(Int, nlevel)
    n = length(ν)
    covered = trues(n)
    if sampling === :dense
        fill!(covered, false)
        for (k, t) in enumerate(transitions)
            isline(t) && t.mode != 0 && top[k] > 0 && (covered[top[k]:stop[k]] .= true)
        end
    end
    nodes = thin!(level, ν, covered, edges, ens, tail, step, natom, νstart, νcoarse, νmin)

    append!(w, zeros(n - tail))
    for i in tail+1:n
        d = (ν[i-1] - ν[i]) / 2
        w[i-1] += d
        w[i] += d
    end

    # the continuum of a level that has one to the next ion's ground level ends just above its edge
    for (k, t) in enumerate(transitions)
        !isline(t) && t.upper == atoms.ions[levels[t.lower].ion].nnext && level[t.lower] > 0 && (stop[k] = level[t.lower])
    end
    edge(t) = abs(t.mode) in (5, 15) ? t.νcut : t.ν
    ranges = [isline(t) ? (1:0) : 1:searchsortedlast(ν, edge(t), Base.Order.Reverse) for t in transitions]
    span = fill(1:0, length(transitions))
    for (k, t) in enumerate(transitions)
        isline(t) && t.mode != 0 && t.ν >= νmin && top[k] > 0 && stop[k] > 0 || continue
        i₀, i₁ = top[k], stop[k]
        continuum = seek(atoms, t.lower)
        if continuum != 0 && i₀ <= stop[continuum] < i₁
            i₀ = stop[continuum] + 1
        end
        ranges[k] = span[k] = i₀:i₁
        if abs(t.mode) == 2                      # a superline has its centre halfway between its ends
            mid = (ν[i₀] + ν[i₁]) / 2
            c = i₁
            while mid > ν[c] && c > 1
                c -= 1
            end
            centre[k] = c
        end
    end

    Frequencies(convert(Vector{T}, ν), convert(Vector{T}, w), zeros(T, n), ones(Int, n), level, ranges, tail, collect(1:n), span,
                Sampled(nodes, centre, νstart, νcoarse, step[2natom+2]))
end
