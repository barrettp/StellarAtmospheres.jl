# Line selection (subroutine LINSEL of TLUSTY): lines too weak to matter are dropped, and lines of intermediate strength
# lose the points of their far wings.

const TRIMMED_POINTS = 3          # points that a line of intermediate strength loses at each end

# The profile of line j, transition k, at its own points. Of two points with the same frequency one can lie outside the
# span of the line, where it has no entry: a merged superline has such a pair under Tlusty208(), and no opacity.
function gather(p::LineProfiles, freq::Frequencies, j::Integer, k::Integer)
    own = freq.range[k]
    φ = zeros(eltype(p.σ), length(own), size(p.σ, 2))
    acts = view(freq.order, freq.span[k])
    for (i, ij) in enumerate(own)
        ij in acts && (φ[i, :] .= view(p.σ, locate(p, ij, j), :))
    end
    φ
end

"""
    select(Feautrier(), spec, atoms, model, freq, profiles; strength1 = 0.001, strength2 = 0.02) -> (freq, profiles)

Select the lines and their points as TLUSTY does before its first iteration (`LINSEL`). A line is judged by the depth
`1 - 2F₀/(F₁ + F₂)` that it has in the surface flux of the `model`, from the flux `F₀` at its middle point and `F₁` and
`F₂` at its ends. Below `strength1` the line is dropped, and below `strength2` it loses three points at each end. Lines
of hydrogen, merged superlines and lines with linearized points are kept as they are. Returns the frequency grid with its
new ranges and quadrature weights, in which the dropped points have no weight, and the profiles of the remaining lines.
The other keywords are those of the formal solution ([`solve`](@ref)).
"""
function select(method::Feautrier, spec::Spec, atoms::Atoms, model::Model, freq::Frequencies, profiles::LineProfiles;
                strength1::Real = 0.001, strength2::Real = 0.02, bfinterp::Bool = true, kw...)
    table = tabulate(atoms, freq; bfinterp, ξ = get(kw, :ξ, 0.0))
    current = LineProfiles(profiles.transitions, profiles.start, profiles.line, copy(profiles.σ), profiles.iron)
    linear = linearize(atoms, freq)
    range = copy(freq.range)
    kept = trues(length(freq))
    φ = [gather(profiles, freq, j, k) for (j, k) in enumerate(profiles.transitions)]
    weak = falses(length(profiles.transitions))
    for (j, k) in enumerate(profiles.transitions)
        t = atoms.transitions[k]
        ion, own = atoms.ions[t.ion], freq.range[k]
        hydrogen = ion.atom == 1 && ion.iz == 1
        (hydrogen || t.data.superline !== nothing || !isdisjoint(own, linear)) && continue
        points = [first(own), last(own), (first(own) + last(own)) ÷ 2]
        r, _ = trace(method, spec, atoms, table[points], model; profiles = current[points], kw...)
        F = r.fH .* view(r.J, :, 1)
        depth = abs(1 - 2 * F[3] / (F[1] + F[2]))
        if depth < strength1
            weak[j] = true
            range[k] = 1:0
            kept[own] .= false
            current.σ[current.line .== j, :] .= 0
        elseif depth < strength2
            range[k] = first(own)+TRIMMED_POINTS:last(own)-TRIMMED_POINTS
            kept[first(own):first(range[k])-1] .= false
            kept[last(range[k])+1:last(own)] .= false
            φ[j][1:min(TRIMMED_POINTS + 1, end), :] .= 0
            φ[j][max(end - TRIMMED_POINTS, 1):end, :] .= 0
            for ij in view(freq.order, freq.span[k])
                interpolate!(view(current.σ, locate(current, ij, j), :), freq, own, φ[j], ij)
            end
        end
    end

    w = zero(freq.w)
    reweigh!(w, freq.ν, freq.wch, freq.order, freq.continuum, kept)
    position = invperm(freq.order)
    span = copy(freq.span)
    for k in profiles.transitions
        span[k] = isempty(range[k]) ? (1:0) : position[first(range[k])]:position[last(range[k])]
    end
    selected = Frequencies(freq.ν, w, freq.wch, freq.index, freq.level, range, freq.continuum, freq.order, span,
                           freq.treatment)
    lines = profiles.transitions[.!weak]
    trimmed = [φ[j][range[k] .- first(freq.range[k]) .+ 1, :]
               for (j, k) in enumerate(profiles.transitions) if !weak[j]]
    selected, overlap(selected, lines, trimmed, size(profiles.σ, 2), profiles.iron)
end

# TLUSTY selects no lines with opacity sampling (LINSEL)
select(method::Feautrier, spec::Spec, atoms::Atoms, model::Model, freq::Frequencies{<:Real,Sampled},
       profiles::LineProfiles; kw...) = freq, profiles
