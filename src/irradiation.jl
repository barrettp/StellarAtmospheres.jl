# The rates of the transitions in the radiation field of a model, after RATSP1 and RATES1 of TLUSTY.

# the population n of the lower level of a continuum that ionizes to a level of occupation probability w. The rate
# matrix multiplies the upward rates by w, which TLUSTY leaves out of their derivatives.
crowd(::Corrected, n, w) = n * w
crowd(::Tlusty208, n, w) = n

# what the rates of the transitions at depth `id` need: the populations that absorb and emit in each continuum, the
# merged levels, the levels of negligible ions, judged by the `previous` rates if any (REFLEV in OPAINI), and the
# reference level of each element, which the populations `reference` choose
function survey(atoms::Atoms, table::CrossSections, model::Model, id::Integer; bergfc::Real, popzero2::Real,
                previous::Union{Nothing,Rates}, reference::AbstractMatrix = model.popul,
                zeroed::Union{Nothing,AbstractMatrix{Bool}} = nothing)
    T, ne = model.temp[id], model.elec[id]
    pop = view(model.popul, :, id)
    wop, wnhint = weigh(atoms, ne, T; bergfc)
    sbf, _, g = balance(atoms, ne, T, wnhint)
abtra, emtra = emitters(atoms, table, T, ne, pop, wop, g, sbf)
for (j, k) in enumerate(table.transitions)                     # for the derivatives of the rate equations
    abtra[j] = crowd(behaviour(), abtra[j], wop[atoms.transitions[k].upper])
end
dissolved = merge(atoms, T, wnhint, g)
    nk = length(atoms.transitions)
    rates = previous === nothing ? Rates(zeros(nk), zeros(nk)) :
            Rates(view(previous.up, :, id), view(previous.down, :, id))
    left, replaced = falses(length(atoms.levels)), falses(length(atoms.levels))
    for chain in group(atoms)
        ref = refer(chain, view(reference, :, id))
        span = first(chain).nfirst:last(chain).nnext
        left[span] .= zeroed === nothing ? neglect(atoms, chain, ref, ne, sbf, rates; popzero2) : view(zeroed, span, id)
        replaced[ref] = true            # its rate equation gives way to the conservation of the atoms
    end
    (; T, ne, sbf, g, abtra, emtra, dissolved, zeroed = left, replaced)
end

"""
    irradiate(Feautrier(), spec, atoms, model, freq) -> Rates

The radiative rates of all transitions at all depths of the `model`, matrices (transition, depth), in the radiation
field that its populations give (subroutine `RATSP1`). The rates are preconditioned with the diagonal approximate
lambda operator `Λ*` (Rybicki and Hummer 1991): the part of the radiation that a level's own populations emit on the
spot is taken out of both directions, which speeds up the iteration with [`populate`](@ref). `precond = 0` gives the
rates of the radiation field as it is (`RATES1`).

Only the continua of the explicit atoms have rates here: the lines must be in detailed balance, where the radiative
rates of the two directions cancel and both are zero.

An ion that is negligible at a depth, as [`populate`](@ref) judges it, has no rates there. `previous`, the rates of
the iteration before, give the ratios of the ions for that; without them the Saha-Boltzmann factors do.

The keywords are those of [`solve`](@ref)`(Feautrier(), spec, …)`, `previous`, `popzero2` and `precond` (`ifprec`).
The extinction of the preconditioning includes electron scattering, as TLUSTY requires with `ilmcor = 3`, whatever
its `ilpsct` says. Other keywords are ignored.
"""
function irradiate(method::Feautrier, spec::Spec, atoms::Atoms, model::Model, freq::Frequencies; precond::Integer = 1,
                   bergfc::Real = 1.0, previous::Union{Nothing,Rates} = nothing,
                   popzero2::Real = 1e-20, zeroed::Union{Nothing,AbstractMatrix{Bool}} = nothing, kw...)
    precond in (0, 1) || throw(ArgumentError("preconditioning ifprec = $precond is not implemented"))
    any(t -> isline(t) && t.mode != 0, atoms.transitions) &&
        throw(ArgumentError("the radiative rates of lines are not implemented yet"))

    table = tabulate(atoms, freq.ν)
    radiation, χ = trace(method, spec, atoms, table, model; bergfc, kw...)
    K = constants()
    hk, bn, pi4h = K.HK, K.BN, K.PI4H
    nk, nd = length(atoms.transitions), length(model.dm)
    up, down = zeros(nk, nd), zeros(nk, nd)
    for id in 1:nd
        d = survey(atoms, table, model, id; bergfc, popzero2, previous, zeroed)
        (; T, ne, sbf, g, abtra, emtra, dissolved) = d
        hkt1 = hk * (1 / T)
        for ij in eachindex(freq.ν)
            ν = freq.ν[ij]
            J = radiation.J[ij, id]
            w₀ = freq.w[ij] * pi4h / ν                  # weight of the integral of 4πJ/hν
            x = exp(-hkt1 * ν)
            B = bn * (ν * FREQUENCY_UNIT)^3             # 2hν³/c²
            Λ = precond == 0 ? 0.0 : radiation.Λ[ij, id] / χ[ij, id]
            for (j, k) in enumerate(table.transitions)
                σ = section(atoms, table, ij, j, dissolved, ne, T; bergfc)
                t = atoms.transitions[k]
                (σ <= 0 || d.zeroed[t.lower] || d.zeroed[t.upper]) && continue
                emission = emtra[j] * x
                received = J - σ * Λ * B * emission                  # J less the emission of the transition itself
                spontaneous = B * (1 - σ * Λ * (abtra[j] - emission))
                up[k, id] += σ * w₀ * received
                down[k, id] += σ * w₀ * (received + spontaneous) * x
            end
        end
        for (k, t) in enumerate(atoms.transitions)
            isline(t) || (down[k, id] *= invert(atoms, t, T, ne, sbf, g))
        end
    end
    Rates(up, down)
end
