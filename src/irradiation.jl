# The rates of the transitions in the radiation field of a model, after RATSP1 and RATES1 of TLUSTY.

# the population n of the lower level of a continuum that ionizes to a level of occupation probability w. The rate
# matrix multiplies the upward rates by w, which TLUSTY leaves out of their derivatives.
crowd(::Behaviour, n, w) = n * w
crowd(::Tlusty208, n, w) = n

# what the rates of the transitions at depth `id` need: the populations that absorb and emit in each continuum and in
# the lines of the `profiles`, the merged levels, the levels of negligible ions, judged by the `previous` rates if any
# (REFLEV in OPAINI), and the reference level of each element, which the populations `reference` choose
function survey(atoms::Atoms, table::CrossSections, model::Model, id::Integer; bergfc::Real, popzero2::Real,
                previous::Union{Nothing,Rates}, reference::AbstractMatrix = model.popul,
                zeroed::Union{Nothing,AbstractMatrix{Bool}} = nothing, profiles::Union{Nothing,LineProfiles} = nothing)
    T, ne = model.temp[id], model.elec[id]
    pop = view(model.popul, :, id)
    wop, wnhint = weigh(atoms, ne, T; bergfc, iron = profiles === nothing ? nothing : profiles.iron, depth = id,
                        perturbers = perturb(Structure, atoms, pop))
    sbf, _, g = balance(atoms, ne, T, wnhint)
abtra, emtra = emitters(atoms, table, T, ne, pop, wop, g, sbf)
for (j, k) in enumerate(table.transitions)                     # for the derivatives of the rate equations
    abtra[j] = crowd(behaviour(), abtra[j], wop[atoms.transitions[k].upper])
end
dissolved = merge(atoms, T, wnhint, g)
    lines = profiles === nothing ? nothing : emitters(atoms, view(profiles, id), T, pop, wop, g)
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
    (; T, ne, wop, sbf, g, abtra, emtra, lines, dissolved, zeroed = left, replaced)
end

# the contributions of one frequency, of quadrature weight w₀, to the rates up and down of a transition with the
# cross-section σ there, in a field of mean intensity J. Λ is the approximate lambda operator over the extinction, B is
# 2hν³/c², x = exp(-hν/kT), and abtra and emtra are the populations that absorb and emit in the transition.
function contribute(σ::Real, J::Real, Λ::Real, B::Real, x::Real, abtra::Real, emtra::Real, w₀::Real)
    emission = emtra * x
    received = J - σ * Λ * B * emission                  # J less the emission of the transition itself
    spontaneous = B * (1 - σ * Λ * (abtra - emission))
    σ * w₀ * received, σ * w₀ * (received + spontaneous) * x
end

# Call f(k, σ, abtra, emtra) for each transition at the point ij and the depth id, of the survey d: with its number, its
# cross-section there and the populations that absorb and emit in it. The continua come first, then the lines that act
# at the point.
function probe(f::F, atoms::Atoms, table::CrossSections, profiles::Union{Nothing,LineProfiles}, ij::Integer,
               id::Integer, d; bergfc::Real) where {F}
    for (j, k) in enumerate(table.transitions)
        f(k, section(table, ij, j, d.dissolved, d.ne, d.T; bergfc), d.abtra[j], d.emtra[j])
    end
    shine(f, profiles, ij, id, d.lines)
end

shine(f::F, ::Nothing, ij::Integer, id::Integer, ::Nothing) where {F} = nothing

function shine(f::F, profiles::LineProfiles, ij::Integer, id::Integer, (abtra, emtra)::Tuple) where {F}
    for e in profiles.start[ij]:profiles.start[ij+1]-1
        j = profiles.line[e]
        f(profiles.transitions[j], profiles.σ[e, id], abtra[j], emtra[j])
    end
end

# Add the rates at one depth, of the survey d, to `up` and `down`: the continua one after another, so that each column
# of the table is read in order, and then the lines. J, Λ, B, x and w₀ are as in `contribute`, at each frequency.
function gather!(up::AbstractVector, down::AbstractVector, atoms::Atoms, table::CrossSections,
                 profiles::Union{Nothing,LineProfiles}, id::Integer, d, J::AbstractVector, Λ::AbstractVector,
                 B::AbstractVector, x::AbstractVector, w₀::AbstractVector; bergfc::Real)
    function add!(k, ij, σ, absorbing, emitting)
        upward, downward = contribute(σ, J[ij], Λ[ij], B[ij], x[ij], absorbing, emitting, w₀[ij])
        up[k] += upward
        down[k] += downward
    end
    for (j, k) in enumerate(table.transitions)
        t = atoms.transitions[k]
        (d.zeroed[t.lower] || d.zeroed[t.upper]) && continue
        for ij in eachindex(J)
            σ = section(table, ij, j, d.dissolved, d.ne, d.T; bergfc)
            σ > 0 && add!(k, ij, σ, d.abtra[j], d.emtra[j])
        end
    end
    profiles === nothing && return
    for ij in eachindex(J)
        shine(profiles, ij, id, d.lines) do k, σ, absorbing, emitting
            t = atoms.transitions[k]
            (σ <= 0 || d.zeroed[t.lower] || d.zeroed[t.upper]) && return
            add!(k, ij, σ, absorbing, emitting)
        end
    end
end

"""
    irradiate(Feautrier(), spec, atoms, model, freq) -> Rates

The radiative rates of all transitions at all depths of the `model`, matrices (transition, depth), in the radiation
field that its populations give (subroutine `RATSP1`). The rates are preconditioned with the diagonal approximate
lambda operator `Λ*` (Rybicki and Hummer 1991): the part of the radiation that a level's own populations emit on the
spot is taken out of both directions, which speeds up the iteration with [`populate`](@ref). `precond = nothing` gives
the
rates of the radiation field as it is (`RATES1`).

The continua of the explicit atoms have rates, and the lines that have points on the grid. Lines without points are in
detailed balance, where the radiative rates of the two directions cancel and both are zero. The line profiles are
computed from the model unless `profiles`, a [`LineProfiles`](@ref), gives them: those of [`select`](@ref), with its
frequencies, for the rates that TLUSTY takes.

An ion that is negligible at a depth, as [`populate`](@ref) judges it, has no rates there. `previous`, the rates of
the iteration before, give the ratios of the ions for that; without them the Saha-Boltzmann factors do.

The keywords are those of [`solve`](@ref)`(Feautrier(), spec, …)`, `previous`, `popzero2` and `precond` (`ifprec`).
The extinction of the preconditioning includes electron scattering, as TLUSTY requires with `ilmcor = 3`, whatever
its `ilpsct` says. Other keywords are ignored.
"""
function irradiate(method::Feautrier, spec::Spec, atoms::Atoms, model::Model,
                   freq::Frequencies; precond::Union{Nothing,Symbol} = :diagonal,
                   bergfc::Real = 1.0, previous::Union{Nothing,Rates} = nothing, bfinterp::Bool = true,
                   profiles::Union{Nothing,LineProfiles} = nothing, popzero2::Real = 1e-20,
                   zeroed::Union{Nothing,AbstractMatrix{Bool}} = nothing, kw...)
    precond === nothing || precond === :diagonal ||
        throw(ArgumentError("preconditioning precond = :$precond is not implemented"))

    shapes = supply(profiles, spec, atoms, model, freq; bergfc, kw...)     # not reassigned: the tasks take it
    table = tabulate(atoms, freq; bfinterp, ξ = get(kw, :ξ, 0.0))
    radiation, χ = trace(method, spec, atoms, table, model; bergfc, profiles = shapes, kw...)
    K = constants()
    hk, bn, pi4h = K.HK, K.BN, K.PI4H
    nk, nd = length(atoms.transitions), length(model.dm)
    up, down = zeros(nk, nd), zeros(nk, nd)
    ν = freq.ν
    w₀ = [freq.w[ij] * pi4h / ν[ij] for ij in eachindex(ν)]     # weights of the integral of 4πJ/hν
    B = [bn * (ν[ij] * FREQUENCY_UNIT)^3 for ij in eachindex(ν)]    # 2hν³/c²
    buffers = [(zeros(length(ν)), zeros(length(ν))) for _ in 1:recruit(nd)]
    spread(nd, length(buffers)) do id, worker
        x, Λ = buffers[worker]
        d = survey(atoms, table, model, id; bergfc, popzero2, previous, zeroed, profiles = shapes)
        (; T, ne, sbf, g) = d
        hkt1 = hk * (1 / T)
        for ij in eachindex(ν)
            x[ij] = exp(-hkt1 * ν[ij])
            Λ[ij] = precond === nothing ? 0.0 : radiation.Λ[ij, id] / χ[ij, id]
        end
        gather!(view(up, :, id), view(down, :, id), atoms, table, shapes, id, d, view(radiation.J, :, id), Λ, B, x,
                w₀; bergfc)
        for (k, t) in enumerate(atoms.transitions)
            down[k, id] == 0 || (down[k, id] *= invert(atoms, t, T, ne, sbf, g))
        end
    end
    Rates(up, down)
end
