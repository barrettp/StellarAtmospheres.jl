# The statistical equilibrium of the explicit levels: the rate equations of each element and the conservation of its
# atoms, after STEQEQ, REFLEV, RATMAT and LEVSOL of TLUSTY.

const RATE_FLOOR = degrade(1e-30)   # below this radiative ionization rate the Saha factor stands for the ratio of rates
const EMPTY_LEVEL = 1e5             # a level below this many times popzero at every depth is emptied (PZERT)

"""
    populate(atoms, abundances, model, radiative::Rates) -> Matrix

The populations of the explicit levels, a matrix (level, depth), in statistical equilibrium with the radiative rates
`radiative` of [`irradiate`](@ref) and the collisional rates of [`collide`](@ref), at the temperature, electron
density and mass density of the `model` (subroutine `STEQEQ`). The rate equation of one level of each element, the
reference level, is replaced by the conservation of its atoms; `model.popul` chooses that level. As `STEQEQ` does in the
first iteration, levels of ions that the ratios of the rates show to be negligible are left out, and populations below
`popzero` of the element's total are set to zero.

The keywords are `bergfc`, `hcollisions`, `popzero`, `popzero2` (the limit for leaving out an ion), `refmode` (only
1, the ground level of the most populated ion), `ltedepth` (levels forced to LTE from that depth on, not implemented),
`reference` (the populations that choose the reference levels), `zeroed` (levels to leave out, (level, depth), in
place of those that the rates show to be negligible) and `colliders` (the model whose temperatures and electron
densities the collisional rates are those of). Other keywords are ignored.
"""
function populate(atoms::Atoms, abund::Abundances, model::Model, radiative::Rates; bergfc::Real = 1.0,
                  hcollisions::Union{Nothing,Symbol} = nothing, popzero::Real = 1e-20, popzero2::Real = 1e-20,
                  refmode::Symbol = :populated,
                  ltedepth::Integer = 1000, reference::AbstractMatrix = model.popul,
                  zeroed::Union{Nothing,AbstractMatrix{Bool}} = nothing, colliders::Model = model,
                  profiles::Union{Nothing,LineProfiles} = nothing, kw...)
    nk, nd = length(atoms.transitions), length(model.dm)
    size(radiative.up) == size(radiative.down) == (nk, nd) ||
        throw(DimensionMismatch("the radiative rates must have $nk transitions at $nd depths"))
    size(model.popul) == (length(atoms.levels), nd) ||
        throw(DimensionMismatch("the model must have the populations of the $(length(atoms.levels)) levels"))
    length(abund.wmm) == nd || throw(DimensionMismatch("the abundances must have the $nd depths of the model"))
    refmode === :populated || throw(ArgumentError("only the reference levels of refmode = :populated are implemented"))
    nd < ltedepth || throw(ArgumentError("levels forced to LTE from a depth on are not implemented"))

    chains = group(atoms)
    iron = profiles === nothing ? nothing : profiles.iron
    pop = zeros(length(atoms.levels), nd)
    for id in 1:nd
        T, ne = model.temp[id], model.elec[id]
        wop, wnhint = weigh(atoms, ne, T; bergfc, iron, depth = id, perturbers = perturb(Structure, atoms, model, id))
        sbf, usum, _ = balance(atoms, ne, T, wnhint)
        colliding = colliders.elec[id], colliders.temp[id]
        collisional = collide(atoms, colliding...; bergfc, hcollisions, iron,
                              wnhint = last(weigh(atoms, colliding...; bergfc,
                                                  perturbers = perturb(Structure, atoms, colliders, id))))
        rates = Rates(view(radiative.up, :, id), view(radiative.down, :, id))
        for chain in chains
            span = first(chain).nfirst:last(chain).nnext
            total = model.dens[id] / abund.wmm[id] / abund.ytot[id] * abund.abundance[first(chain).atom, id]
            ref = refer(chain, view(reference, :, id))
            left = zeroed === nothing ? neglect(atoms, chain, ref, ne, sbf, rates; popzero2) : zeroed[span, id]
            A, b = assemble(atoms, chain, ref, left, ne, usum, sbf, wop, rates, collisional)
            b[ref-first(span)+1] += total
            x = A \ b
            for (i, level) in enumerate(span)
                (left[i] || x[i] / total < popzero) && (left[i] = true)
                pop[level, id] = left[i] ? 0.0 : x[i]
            end
            # a negligible ground level also empties the ion below it
            for level in ref:-1:first(span)
                left[level-first(span)+1] || continue
                below = findfirst(ion -> ion.nnext == level, chain)
                below === nothing && continue
                levels = chain[below].nfirst:chain[below].nlast
                pop[levels, id] .= 0.0
                left[levels.-first(span).+1] .= true
            end
        end
    end
    pop
end

# empty the levels whose largest fraction of the most populated level of their element is below EMPTY_LEVEL * popzero,
# at every depth, and say which they are (PZERT)
function prune!(popul::AbstractMatrix, atoms::Atoms; popzero::Real)
    removed = falses(length(atoms.levels))
    for chain in group(atoms)
        span = first(chain).nfirst:last(chain).nnext
        largest = maximum(view(popul, span, :); dims = 1)
        for n in span
            removed[n] = maximum(popul[n, id] / largest[id] for id in axes(popul, 2)) < EMPTY_LEVEL * popzero
            removed[n] && (popul[n, :] .= 0)
        end
    end
    removed
end

# which levels of an element are left out, because the ions they belong to are negligible next to that of the reference
# level `ref`: the products of the ratios of the ions, from the radiative rates where there are some (REFLEV)
function neglect(atoms::Atoms, chain, ref::Integer, ne::Real, sbf::AbstractVector, radiative::Rates; popzero2::Real)
    span = first(chain).nfirst:last(chain).nnext
    offset = first(span) - 1
    ratio = zeros(length(span))                     # of the next ion to each level
    for ion in chain, i in ion.nfirst:ion.nlast
        ratio[i-offset] = sbf[i] * ne
    end
    for (k, t) in enumerate(atoms.transitions)
        t.lower in span && !isline(t) && radiative.up[k] > RATE_FLOOR || continue
        t.upper == atoms.ions[atoms.levels[t.lower].ion].nnext || continue
        ratio[t.lower-offset] = radiative.down[k] / radiative.up[k]
    end

    zeroed = falses(length(span))
    product = 1.0
    for level in ref-1:-1:first(span)               # the ions below that of the reference level
        level == first(span) || any(ion -> ion.nnext == level, chain) || continue
        product *= ratio[level-offset]
        if product < popzero2
            ion = chain[findfirst(ion -> ion.nfirst <= level <= ion.nlast, chain)]
            zeroed[1:ion.nlast-offset] .= true
            break
        end
    end
    product = 1.0
    for level in ref+1:last(span)                   # the ions above it
        below = findfirst(ion -> ion.nnext == level, chain)
        below === nothing && continue
        product *= ratio[chain[below].nfirst-offset]
        if product > 1 / popzero2
            own = findfirst(ion -> ion.nfirst <= level <= ion.nlast, chain)
            from = own === nothing ? level : chain[own].nfirst
            zeroed[from-offset:end] .= true
            break
        end
    end
    zeroed
end

# the rate matrix of one element: the rate equation of every level but the reference level, whose row holds the
# conservation of the atoms, with the levels above the explicit ones (RATMAT). The row of a level that its data file keeps
# in LTE holds its Saha ratio to the ground level of the next ion.
function assemble(atoms::Atoms, chain, ref::Integer, zeroed::AbstractVector{Bool}, ne::Real, usum::AbstractVector,
                  sbf::AbstractVector, wop::AbstractVector, radiative::Rates, collisional::Rates)
    span = first(chain).nfirst:last(chain).nnext
    offset = first(span) - 1
    r = ref - offset
    n = length(span)
    A, b = zeros(n, n), zeros(n)
    held(i) = i < n && atoms.levels[i+offset].lte      # the ground level of the highest ion has no Saha ratio
    for (k, t) in enumerate(atoms.transitions)
        t.lower in span || continue
        i, j = t.lower - offset, t.upper - offset
        (zeroed[i] || zeroed[j]) && continue
        up = (collisional.up[k] + radiative.up[k]) * wop[t.upper]
        down = (collisional.down[k] + radiative.down[k]) * wop[t.lower]
        if i != r && !held(i)
            A[i, i] += up
            A[i, j] -= down
        end
        if j != r && !held(j)
            A[j, j] += down
            A[j, i] -= up
        end
    end
    for ion in chain, level in ion.nfirst:ion.nlast
        i = level - offset
        (held(i) && i != r) || continue
        A[i, i] = 1.0
        A[i, ion.nnext-offset] = -ne * sbf[level] * wop[level]
    end
    for i in 1:n
        zeroed[i] || continue
        A[i, :] .= 0.0
        A[i, i] = 1.0
    end
    A[r, :] .+= 1.0
    for ion in chain
        k = findfirst(==(ion), atoms.ions)
        A[r, ion.nnext-offset] += ne * usum[k]
    end
    A, b
end
