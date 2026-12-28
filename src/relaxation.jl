# How the populations of the iterations follow the variables. In LTE they are those of the temperature and electron
# density. Out of LTE each iteration first brings them into statistical equilibrium with the radiation of the model
# (the Λ iterations of RESOLV), and keeps what the later iterations need of it.
abstract type Populations end

mutable struct Thermal <: Populations                  # mutable: carried from one iteration to the next
    small::Union{Nothing,BitMatrix}                     # the groups (group, depth) left out of the convergence test
end

Thermal() = Thermal(nothing)

mutable struct Statistical{T<:Real} <: Populations      # mutable: carried from one iteration to the next
    rates::Union{Nothing,Rates{Matrix{T}}}              # the radiative rates of the latest Λ iteration
    entering::Union{Nothing,Model{T}}                   # the model that the latest Λ iteration started from
    reference::Union{Nothing,Matrix{T}}                 # the populations that choose the reference levels (REFLEV)
    zeroed::Union{Nothing,BitMatrix}                    # the negligible levels (level, depth), frozen (IPZERO)
    removed::Union{Nothing,BitVector}                   # the levels emptied at every depth (PZERT)
    small::Union{Nothing,BitMatrix}                     # the groups (group, depth) left out of the convergence test
end

Statistical{T}() where {T} = Statistical{T}(nothing, nothing, nothing, nothing, nothing, nothing)

track(spec::Spec, ::Type{T}) where {T} = spec.lte ? Thermal() : Statistical{T}()

# the model after `loops` Λ iterations (RESOLV): the rates of its radiation, then the populations in equilibrium with
# them; in the first iterations the levels that are empty everywhere are then emptied. `kept` says that populations
# below `popzero` are still set to zero, `zeroing` that the negligible levels are still being chosen. With
# `ngformal > 0` the populations of that Λ iteration are extrapolated from its own and the three before (ACCELP). With
# `nlucy > 0` each Λ iteration is followed by that many corrections of the temperature (see [`correct`](@ref)).
function relax!(s::Thermal, method, spec, atoms, abund, model, freq; nlucy::Integer = 0, kw...)
    nlucy == 0 ? model : correct!(s, spec, atoms, abund, model, freq; kw..., nlucy, entering = model)
end

function relax!(s::Statistical, method::Feautrier, spec::Spec, atoms::Atoms, abund::Abundances, model::Model,
                freq::Frequencies; loops::Integer, reused::Bool, kept::Bool, zeroing::Bool, popzero::Real,
                ngformal::Integer = 0, profiles::Union{Nothing,LineProfiles} = nothing, nlucy::Integer = 0,
                limittemp::Real = 1.25, kw...)
    zeroed = zeroing ? nothing : s.zeroed
    past = typeof(model.popul)[]        # the populations of the Λ iterations before the extrapolated one
    for loop in 1:loops
        # the profiles of the model, if they are not held: the rates and the populations take the same
        shapes = supply(profiles, spec, atoms, model, freq; abund, kw...)
        s.rates = irradiate(method, spec, atoms, model, freq; previous = s.rates, zeroed, abund, profiles = shapes, kw...)
        reference = reused ? s.reference : model.popul
        popul = populate(atoms, abund, model, s.rates; kw..., profiles = shapes, reference, zeroed,
                         popzero = kept ? popzero : 0.0)
        kept && !zeroing && (s.zeroed .|= popul .== 0)
        if 0 < ngformal - loop <= NG_EARLIEST - 1
            push!(past, copy(popul))
        elseif loop == ngformal && length(past) == NG_EARLIEST - 1
            popul = extrapolate(popul, past[3], past[2], past[1])
        end
        s.entering, model = model, Model(model, popul)
        nlucy > 0 && (model = correct!(s, spec, atoms, abund, model, freq; kw..., nlucy, limittemp,
                                       entering = s.entering, reused, kept, zeroing, popzero, profiles))
    end
    reused || (s.reference = s.entering.popul)
    zeroing || return model
    popul = copy(model.popul)
    s.removed = prune!(popul, atoms; popzero)
    Model(model, popul)
end

# the model that the latest Λ iteration started from
recall(::Thermal) = nothing
recall(s::Statistical) = s.entering

# the forms of the radiative equilibrium, from the populations that entered the latest Λ iteration (ROSSTD); in LTE the
# first linearization chooses them
divide(::Thermal, method, spec, atoms, abund, freq; kw...) = nothing

function divide(s::Statistical, method::Feautrier, spec::Spec, atoms::Atoms, abund::Abundances, freq::Frequencies;
                kw...)
    e = integrate(method, spec, atoms, abund, s.entering, freq; previous = s.rates, kw...)
    (e.reint, e.redif)
end

# the keywords of the linearization of an iteration
configure(::Thermal; kw...) = (;)

configure(s::Statistical; kept::Bool, zeroing::Bool, popzero::Real) =
    (; previous = s.rates, reference = s.reference, zeroed = zeroing ? nothing : s.zeroed, removed = s.removed,
       popzero = kept ? popzero : 0.0, entering = s.entering)

# what the later iterations keep of a linearization of the `model`
record!(s::Thermal, l, atoms, abund, model; kept::Bool, popzch::Real, kw...) =
    kept && judge!(s, l.equilibrium.levels, atoms, abund, model; popzch)

function record!(s::Statistical, l, atoms::Atoms, abund::Abundances, model::Model; kept::Bool, zeroing::Bool,
                 popzch::Real)
    zeroing && (s.zeroed = copy(l.equilibrium.kinetics.zeroed))
    kept && judge!(s, l.equilibrium.levels, atoms, abund, model; popzch)
end

# the level groups that are negligible in the `model`, below a fraction `popzch` of the atoms of their element (LEVGRP)
function judge!(s::Populations, groups, atoms::Atoms, abund::Abundances, model::Model; popzch::Real)
    total = gather(model.popul, groups)
    s.small = falses(size(total))
    for (k, members) in enumerate(groups), id in axes(total, 2)
        atom = atoms.ions[atoms.levels[first(members)].ion].atom
        element = model.dens[id] / abund.wmm[id] / abund.ytot[id] * abund.abundance[atom, id]
        s.small[k, id] = total[k, id] < popzch * element
    end
end

# leave the changes of negligible populations out of the convergence test (PRCHAN)
function discount!(change::AbstractMatrix, s::Populations, offset::Integer)
    for I in CartesianIndices(s.small)
        s.small[I] && (change[offset+I[1], I[2]] = 0)
    end
    change
end

# the populations of new variables ψ at the temperature, electron density and density that they give: in LTE, or out of
# LTE the totals of the level groups shared among their levels as in the model (INILAM)
function distribute(::Thermal, atoms::Atoms, abund::Abundances, model::Model, ψ, offset, groups, temp, elec, dens;
                    bergfc, popzero)
    reduce(hcat, [populate(atoms, abund, id, elec[id], temp[id], dens[id] / abund.wmm[id]; bergfc, popzer = popzero,
                           perturbers = perturb(Structure, atoms, model, id))
                  for id in eachindex(temp)])
end

function distribute(::Statistical, atoms::Atoms, abund::Abundances, model::Model, ψ, offset, groups, temp, elec, dens;
                    kw...)
    popul = zero(model.popul)
    total = gather(model.popul, groups)
    for (k, members) in enumerate(groups), id in eachindex(temp)
        total[k, id] > 0 || continue
        for n in members
            popul[n, id] = ψ[offset+k, id] * (model.popul[n, id] / total[k, id])
        end
    end
    popul
end

# the heights of the model of new variables ψ: those of a disk are a variable, the last one
elevate(::Star, model::Model, ψ::AbstractMatrix) = model.zd
elevate(::Disk, model::Model, ψ::AbstractMatrix) = ψ[end, :]

# the model of new variables ψ: its temperature, densities and populations
function rebuild(s::Populations, model::Model, atoms::Atoms, abund::Abundances, ψ::AbstractMatrix, number::Integer,
                 groups; zd, limitdensity, bergfc, popzero)
    wmm = abund.wmm[eachindex(model.dm)]
    N, temp = ψ[number, :], ψ[number+TEMPERATURE_ROW, :]
    elec = ψ[number+ELECTRON_ROW, :]
    dens = clamp.(wmm .* (N .- elec), model.dens ./ limitdensity, model.dens .* limitdensity)
    popul = distribute(s, atoms, abund, model, ψ, number + FIXED_ROWS, groups, temp, elec, dens; bergfc, popzero)
    totn = isempty(model.totn) ? model.totn : dens ./ wmm .+ elec
    Model(model.dm, temp, elec, dens; totn, zd, popul)
end

# the specification of the LTE model from which the iterations out of LTE start
thermalize(s::Spec{T,O}) where {T,O} =
    Spec{T,O}(s.object, true, true, s.keywordfile, s.nfread, s.iabset, s.pfmode, s.abundances, s.ions, s.changes,
              s.blanketing, s.grid)
