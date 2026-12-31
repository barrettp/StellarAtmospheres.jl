# The iterations of complete linearization to a converged model (the main program, RESOLV, SOLVE and ACCEL2 of TLUSTY):
# each one linearizes the model, solves for the corrections of the variables and rebuilds the model from them. Some
# iterations reuse the matrix of an earlier one (Kantorovich), some start from variables extrapolated from the last
# four (Ng). Out of LTE the populations are brought into statistical equilibrium before each linearization. The
# convective parts are not implemented.

const NG_LAST_COMPLETE = 18     # TLUSTY makes no iteration after this one complete for following an extrapolation
const NG_EARLIEST = 4           # an extrapolation needs four iterations
const DIVERGENCE = 1e16         # a larger relative change after the first iteration stops the run
const SURFACE_MARGIN = 10       # the factor on Δmax for the populations at the surface (3.02)

"""
    Iteration

One iteration of [`converge`](@ref): the largest relative change of any variable (`change`) and of the temperature
(`temperature`), whether the matrix of an earlier iteration was `reused` and whether the variables were `extrapolated`.
"""
struct Iteration{T<:Real}
    change::T
    temperature::T
    reused::Bool
    extrapolated::Bool
end

"""
    Convergence

The result of [`converge`](@ref): the `model`, its `radiation` field, the `history` of the iterations, whether the
largest relative change fell below the limit (`converged`) and, out of LTE, the result of the LTE iterations that made
the model to start from (`start`; `nothing` if none were made).
"""
struct Convergence{T<:Real,R<:Radiation}
    model::Model{T}
    radiation::R
    history::Vector{Iteration{T}}
    converged::Bool
    start::Union{Nothing,Convergence{T,R}}
end

Convergence(model::Model{T}, radiation::R, history, converged) where {T,R<:Radiation} =
    Convergence{T,R}(model, radiation, history, converged, nothing)

function Base.show(io::IO, c::Convergence)
    print(io, "Convergence(", c.converged ? "converged" : "not converged", " after ", length(c.history), " iterations")
    isempty(c.history) || print(io, ", largest relative change ", last(c.history).change)
    print(io, ")")
end

# TLUSTY 3.02 also ends the iterations once no population at the surface changes by more than a multiple of the limit,
# whatever the other changes are
suffices(::Behaviour, surface, Δmax) = false
suffices(::Tlusty302, surface, Δmax) = maximum(abs, surface; init = zero(Δmax)) <= SURFACE_MARGIN * Δmax

# The Λ iterations once the temperature has settled. 3.02 sets the smaller number (`NITLAM`) and never takes it.
taper(::Behaviour, nλ, nλtemp) = nλtemp
taper(::Tlusty302, nλ, nλtemp) = nλ

# Whether the cross-sections of the iron lines are made again after iteration i: in 3.02 the call of IROSET for this
# is commented out
remakes(::Behaviour, i::Integer) = i in IRON_RESET
remakes(::Tlusty302, i::Integer) = false

# the last iteration that is complete because it follows an extrapolation
horizon(::Corrected) = typemax(Int)
horizon(::Tlusty) = NG_LAST_COMPLETE

# whether iteration i starts from extrapolated variables
isaccelerated(i; ngstart, ngstep) =
    ngstart > 0 && i >= ngstart && (i == ngstart || (ngstep > 0 && mod(i - ngstart, ngstep) == 0))

# whether iteration i reuses the matrix of the last complete one. With kantorovich > 0 the iterations after it do so,
# except those on the schedule of the extrapolation; with kantorovich < 0 all those after -kantorovich do.
function isreused(b::Behaviour, i; kantorovich, ngstart, ngstep)
    (kantorovich != 0 && i > abs(kantorovich)) || return false
    kantorovich < 0 && return true
    scheduled = i == ngstart || (ngstep > 0 && i > ngstart && mod(i - ngstart, ngstep) == 0)
    !(scheduled && i <= horizon(b))
end

# Ng's extrapolation of the variables from their values in the last four iterations, the latest first
function extrapolate(x₀::AbstractArray, x₁::AbstractArray, x₂::AbstractArray, x₃::AbstractArray)
    a₁ = b₁ = b₂ = c₁ = c₂ = zero(float(eltype(x₀)))
    for i in eachindex(x₀, x₁, x₂, x₃)
        w = x₀[i] == 0 ? zero(x₀[i]) : 1 / abs(x₀[i])
        d₀ = x₀[i] - x₁[i]
        d₁ = d₀ - x₁[i] + x₂[i]
        d₂ = d₀ - x₂[i] + x₃[i]
        a₁ += w * d₁ * d₁
        b₁ += w * d₁ * d₂
        b₂ += w * d₂ * d₂
        c₁ += w * d₀ * d₁
        c₂ += w * d₀ * d₂
    end
    det = b₂ * a₁ - b₁ * b₁
    det == 0 && return copy(x₀)
    a = (b₂ * c₁ - b₁ * c₂) / det
    b = (a₁ * c₂ - b₁ * c₁) / det
    @. (1 - a - b) * x₀ + a * x₁ + b * x₂
end

# The variables that Ng's extrapolation takes: those of the linearization, with the mean intensities that TLUSTY's
# RESOLV stores, after RADPRE: in 208 those of RADPRE's formal solutions, in 3.02 those of the equations.
function memorize(l::Linearization)
    ψ = copy(l.ψ)
    ψ[axes(l.equilibrium.intensity, 1), :] .= l.equilibrium.intensity
    ψ
end

# whether no line is out of detailed balance
isbalanced(atoms::Atoms) = all(t -> !isline(t) || t.mode == 0, atoms.transitions)

# the specification with every line in detailed balance, as the stages before the one with lines have it
balance(s::Spec{T,O}) where {T,O} =
    Spec{T,O}(s.object, s.lte, s.ltgrey, s.keywordfile, s.nfread, s.iabset, s.pfmode, s.abundances,
              [IonSpec(i.atom, i.charge, i.nlevels, i.ilast, max(i.ilvlin, i.nlevels + 1), i.nonstd, i.label, i.file,
                       i.extra, i.lte) for i in s.ions], s.changes, s.blanketing, s.grid)

# TLUSTY computes the profiles of the merged superlines again where the temperature has changed by this fraction
const SUPERLINE_CHANGE = 1e-3

# The profiles that later models take over from the first: TLUSTY computes those of the classical lines once, from the
# model that the iterations start with (ICOMP in OPAINI), and those of the superlines where the temperature changes.
# By default each model has its own, except for the cross-sections of the iron lines, which hold from one renewal to the next
# (IROSET), as they do for TLUSTY: made for every model they change with the selection of the lines and the iterations
# do not converge.
freeze(::Corrected, profiles) = nothing
freeze(::Tlusty, profiles) = profiles

# the grid and the line profiles of the iterations that start from `model`: those that TLUSTY selects before its first
# iteration (LINSEL), unless `profiles` gives them for the grid as it is
arrange(profiles::LineProfiles, method, spec, atoms, abund, model, freq; kw...) = freq, profiles, profiles.iron

# an opacity table has its lines, and its frequencies are those of the iterations
arrange(::Nothing, method, spec, atoms, abund, model, sections::TableSections; kw...) = sections, nothing, nothing

function arrange(::Nothing, method, spec, atoms, abund, model, freq; kw...)
    iron = blanket(spec, atoms, model, freq; kw...)             # sets the points of the lines of iron in the grid
    any(!isempty, freq.span) || return freq, nothing, nothing
    grid, profiles = cull(background(freq), method, spec, atoms, model, freq,
                          tabulate(spec, atoms, abund, model, freq; iron, kw...); kw...)
    grid, freeze(behaviour(), profiles), iron
end

# TLUSTY selects no lines with an opacity table (LINSEL)
cull(::Nothing, args...; kw...) = select(args...; kw...)
cull(::TableSections, method, spec, atoms, model, freq, profiles; kw...) = freq, profiles

# what TLUSTY leaves in its variables for the next linearization: GRAV, which RADPRE reads before it is set again, holds
# for a disk the gravity between the two deepest points of the heights ψ of the last one
bequeath(::Star, ψ::AbstractMatrix) = (;)
bequeath(disk::Disk, ψ::AbstractMatrix) = (; gravity = weigh(disk) * (ψ[end, end] + ψ[end, end-1]) / 2)

# the model with the heights of a disk that follow from it, which `linear()` gives among its variables (PZEVLD in the
# last RESOLV); a stellar atmosphere has none
settle(::Star, model::Model, linear) = model
settle(disk::Disk, model::Model, linear) =
    Model(model.dm, model.temp, model.elec, model.dens; model.totn, zd = elevate(disk, model, linear().ψ), model.popul)

"""
    converge(Feautrier(), spec, atoms, abund, model, freq) -> Convergence
    converge(Feautrier(), spec, atoms, abund, freq) -> Convergence
    converge(Feautrier(), spec) -> Convergence

Iterate complete linearization from the `model`, until no variable changes by more than a fraction `Δmax` or `niter`
iterations are done; with [`Tlusty302`](@ref) also once no population at the surface changes by more than `10Δmax`.
Without a model the iterations start from the LTE-grey one; out of LTE (`spec.lte = false`) with
`spec.ltgrey = false` they start from the converged LTE model instead, which is made first and returned as `start`.

`converge(Feautrier(), spec; dir)` makes the atoms, the abundances and the frequencies itself, with the data files in
`dir`, and takes all the stages that the specification asks for. Lines out of detailed balance with `spec.ltgrey =
false` take three: LTE, then non-LTE with the lines in detailed balance, then non-LTE with the lines. The result is that
of the last one, and `start` leads back to the earlier ones. The keywords apply to every stage. With `atoms` and `freq`
given, such lines cannot have the stages before theirs, which need other frequencies.

`freq` is the grid as [`sample`](@ref) gives it: before the first iteration the weak lines are dropped or trimmed
([`select`](@ref), with its keywords `strength1` and `strength2`). Given `profiles` are those of `freq` as it is, and
all iterations keep them. Otherwise every model has its own profiles; with [`Tlusty208`](@ref) all have those of the
starting model.

A disk (`Disk`) takes the same stages. Each linearization computes its heights anew from the model, and after the last
iteration they are computed once more, for the `zd` of the result.

In LTE the `model` of the result has the variables of the last iteration. Out of LTE every iteration first brings the
populations into statistical equilibrium with the radiation, `nλ` times (`nλtemp` times once no temperature changes by
more than a fraction `Δmaxtemp`; [`Tlusty302`](@ref) keeps `nλ`), and the result is that of one more such step after
the last iteration.

The keywords are those of [`linearize`](@ref) and [`solve`](@ref)`(linearization)`, `niter`, `Δmax`, `popzch` (level
groups below this fraction of the atoms of their element do not count in the convergence), `kantorovich`
(the matrix is reused after this iteration, except where the variables are extrapolated; negative: in all iterations
after its absolute value; zero: never), `ngstart` and `ngstep` (the first iteration with Ng extrapolation, at least 4 or
0 for none, and the interval to the next ones), `popzero` and, for the grey model, those of `solve(spec, …)`. Out of LTE
also those of [`irradiate`](@ref) and [`populate`](@ref) and `zeroiter` (the iterations that choose the negligible
levels). `ksng`, `ncorrection` and `ngformal` must keep their default behaviour.

With `fixmodel = true` (`ifixmo`) the total particle density, the temperature and the electron density stay those of the
`model`, and only the radiation and the populations are iterated. Only then are molecules and an opacity table taken
(`freq` as [`sample`](@ref)`(spec, atoms, table)` gives it, with its `table` keyword): the gas is composed once, from
the `model`, and keeps that composition. With [`Tlusty208`](@ref) no iteration after the 18th is
complete because of the extrapolation schedule.

With `nlucy > 0` each Λ iteration is followed by that many corrections of the temperature by the procedure of Unsöld
and Lucy (`itlucy`), a help to a poor starting model; `Corrected()` stops them once the temperatures have nearly
settled. It is for stars, without molecules or a held structure.
"""
function converge(method::Feautrier, spec::Spec, atoms::Atoms, abund::Abundances, model::Model{T},
                  freq::Frequencies;
                  niter::Integer = 30, Δmax::Real = 1e-3, kantorovich::Integer = 4, ngstart::Integer = 7,
                  ngstep::Integer = 4, ksng::Integer = 0, ncorrection::Integer = -1, overrelax::Real = 1.0,
                  limitglobal::Real = 10.0, limittemp::Real = 1.25, limitdensity::Real = 10.0, popzero::Real = 1e-20,
                  popzch::Real = 1e-15, zeroiter::Integer = 1, nλ::Integer = 2, Δmaxtemp::Real = 0.01,
                  nλtemp::Integer = 1, ngformal::Integer = 7, bergfc::Real = 1.0,
                  profiles::Union{Nothing,LineProfiles} = nothing, fixmodel::Bool = false,
                  table::Union{Nothing,Symbol} = nothing, nlucy::Integer = 0,
                  kw...) where {T}
    vet(freq, atoms, table)
    nlucy >= 0 || throw(ArgumentError("the number of temperature corrections is negative: nlucy = $nlucy"))
    nlucy == 0 || !fixmodel ||
        throw(ArgumentError("a held structure (fixmodel) takes no temperature correction (nlucy)"))
    hold(spec, atoms, abund, model, freq; fixmodel)
    ngstart == 0 || ngstart >= NG_EARLIEST ||
        throw(ArgumentError("the extrapolation needs $NG_EARLIEST iterations: ngstart = $ngstart"))
    ksng == 0 || throw(ArgumentError("only the extrapolation of all variables (ksng = 0) is implemented"))
    ncorrection <= 1 || throw(ArgumentError("the correction of the electron density (ielcor) is not implemented"))
    spec.lte || zeroiter >= 1 ||
        throw(ArgumentError("the negligible levels are chosen in the first iterations: zeroiter = $zeroiter"))
    spec.lte || (nλ >= 1 && nλtemp >= 1) ||
        throw(ArgumentError("every iteration needs a Λ iteration: nλ = $nλ, nλtemp = $nλtemp"))
    spec.lte || ngformal <= 0 || max(nλ, nλtemp) < ngformal ||
        throw(ArgumentError("the acceleration of the Λ iterations (iacpp) is not implemented"))
    # With the structure held, TLUSTY composes the gas with molecules once, from the model that the iterations start
    # from, and keeps that composition (INPMOD; MOLEQ stores no later one).
    composition = !abund.molecules ? nothing :
                  acquire(behaviour(), track(spec, T), abund, atoms, model; conserve = conserves(behaviour(), 1))
    composition === nothing || (abund = composition.abund)
    # a model without populations starts from those of LTE, as TLUSTY reads it (INPMOD)
    size(model.popul, 1) == length(atoms.levels) ||
        (model = strand(behaviour(), track(spec, T), atoms, occupy(atoms, abund, model; bergfc, popzero)))
    grid, held, iron = arrange(profiles, method, spec, atoms, abund, model, freq; bergfc, kw...)
    iron = Ref{Any}(iron)               # the cross-sections of the iron lines, held between renewals
    b = behaviour()
    s = track(spec, T)
    history = Iteration{T}[]
    past = Matrix{T}[]                  # the variables of the latest iterations that were not extrapolated
    forms = nothing                     # the forms of the radiative equilibrium, chosen in the first iteration
    changed = false                     # whether the temperature has changed since the iron lines were made
    matrix = nothing
    converged = false
    loops = nλ                          # the Λ iterations of each iteration
    corrections = nlucy                 # the temperature corrections after each of them
    groups = spec.lte ? linearize(atoms) : lump(atoms)

    # what iteration i does: whether it reuses the matrix, still empties populations and still chooses the levels
    plan(i) = (reused = matrix !== nothing && isreused(b, i; kantorovich, ngstart, ngstep);
               (; reused, kept = !reused && (ngstart == 0 || i < ngstart), zeroing = i <= zeroiter))
    relax(model, p, loops) =
        relax!(s, method, spec, atoms, abund, model, grid; kw..., profiles = held, iron = iron[], loops, p..., popzero,
               bergfc, composition, nlucy = corrections, limittemp)
    # reused: TLUSTY then takes the opacities of the formal solutions, whose electron scattering is Thomson's, and not
    # those of the derivatives (ALISK2 in place of ALIST2)
    left = (;)                          # what the last linearization leaves for the next
    linear(model, p, reused, i) =
        linearize(method, spec, atoms, abund, model, grid; kw..., left..., profiles = held, iron = iron[], bergfc, forms, reused,
                  iteration = i, scattering = reused ? Corrected() : b, fixmodel, composition,
                  configure(s; p.kept, p.zeroing, popzero)...)
    remake(model, ψ, l) = rebuild(s, model, atoms, abund, ψ, length(l.equilibrium.points) + 1, groups;
                                  zd = elevate(spec.object, model, ψ), limitdensity, bergfc, popzero)

    for i in 1:niter
        p = plan(i)
        extrapolated = isaccelerated(i; ngstart, ngstep) && length(past) >= 3
        model = relax(model, p, loops)
        i == 1 && (forms = divide(s, method, spec, atoms, abund, grid; kw..., profiles = held, iron = iron[], bergfc,
                                  composition))
        if extrapolated
            # TLUSTY extrapolates from the variables of the formal solutions, before it forms the sums
            l = linear(model, p, true, i)
            # TLUSTY shares each extrapolated total among the levels in the ratios of its latest OPAINI (SBPSI)
            ψ = extrapolate(memorize(l), past[end], past[end-1], past[end-2])
            model = relax(remake(lag(b, model, refreshes(b) ? nothing : recall(s)), ψ, l), p, loops)
        end
        l = linear(model, p, p.reused, i)
        record!(s, l, atoms, abund, model; p.kept, p.zeroing, popzch)
        forms === nothing && (forms = (l.equilibrium.reint, l.equilibrium.redif))
        if !extrapolated
            push!(past, memorize(l))
            length(past) > 3 && popfirst!(past)
        end
        p.reused ? (l = Linearization(matrix, l.rhs, l.ψ, l.equilibrium)) : (matrix = l.matrix)
        c = solve(l; overrelax, limitglobal, limittemp, limitdensity)
        left = bequeath(spec.object, l.ψ)
        number = length(l.equilibrium.points) + 1
        temperature = maximum(abs, view(c.change, number + TEMPERATURE_ROW, :))
        if profiles === nothing && iron[] !== nothing
            # TLUSTY makes the cross-sections of the iron lines again after the iterations in IRON_RESET, if the temperature
            # has changed by more than Δmaxtemp in one since the last time (LIROST) and with the model of the iteration (IROSET)
            i == 1 && (changed = false)
            changed |= temperature > Δmaxtemp
            if remakes(b, i) && changed
                held === nothing ? (iron[] = blanket(spec, atoms, model, grid; bergfc, kw...)) :
                                   (held = refresh(held, spec, atoms, abund, model, grid; bergfc, kw...); iron[] = held.iron)
                changed = false
            end
        end
        change = maximum(abs, discount!(c.change, s, number + FIXED_ROWS))
        push!(history, Iteration{T}(change, temperature, p.reused, extrapolated))
        model = remake(model, c.ψ, l)
        temperature < Δmaxtemp && (loops = taper(b, nλ, nλtemp))
        corrections = retain(b, corrections, i, temperature; ngstart, Δmaxtemp)
        if profiles === nothing && held !== nothing      # the profiles of the superlines follow the temperature
            moved = findall(x -> abs(x) >= SUPERLINE_CHANGE, view(c.change, number + TEMPERATURE_ROW, :))
            renew!(held, spec, atoms, abund, model, grid, moved; bergfc, kw...)
        end

        converged = change <= Δmax || suffices(b, view(c.change, number+FIXED_ROWS+1:size(c.change, 1), 1), Δmax)
        (converged || !isfinite(change) || (i > 1 && change > DIVERGENCE)) && break
    end
    # out of LTE the populations of the final model are those of its own radiation, and the heights of a disk follow
    # from the final model. Without iterations (niter = 0) the only one of TLUSTY takes all its Λ iterations
    if all(h -> isfinite(h.change), history)
        next = length(history) + 1
        model = relax(model, plan(next), isempty(history) ? nλ : 1)
        model = settle(spec.object, model, () -> linear(model, plan(next), true, next))
    end

    radiation = solve(method, spec, atoms, model, grid; kw..., profiles = held, iron = iron[], abund, bergfc,
                      composition)
    Convergence(model, radiation, history, converged)
end

# The grid of the LTE model that starts a chain: TLUSTY has no opacity sampling for its LTE-grey run (NSTPAR)
classical(freq::Frequencies{<:Real,<:Explicit}, spec::Spec, atoms::Atoms; kw...) = freq
classical(::Frequencies{<:Real,Sampled}, spec::Spec, atoms::Atoms; kw...) = sample(spec, atoms; kw...,
    sampling = nothing)

function converge(method::Feautrier, spec::Spec, atoms::Atoms, abund::Abundances, freq::Frequencies; kw...)
    spec.lte || spec.ltgrey || isbalanced(atoms) ||
        throw(ArgumentError("lines out of detailed balance need the stages before theirs, with other atoms and " *
                            "frequencies: use converge(Feautrier(), spec; dir)"))
    spec.lte || spec.ltgrey || return resume(converge(method, thermalize(spec), atoms, abund, classical(freq, spec, atoms; kw...); kw...),
                                             method, spec, atoms, abund, freq; kw...)
    converge(method, spec, atoms, abund, solve(spec, atoms, abund, freq; kw...), freq; kw...)
end

function converge(method::Feautrier, spec::Spec; kw...)
    atoms = assemble(spec; kw...)
    abund = compose(spec; kw...)
    freq = sample(spec, atoms; kw...)
    (spec.lte || spec.ltgrey || isbalanced(atoms)) && return converge(method, spec, atoms, abund, freq; kw...)
    resume(converge(method, balance(spec); kw...), method, spec, atoms, abund, freq; kw...)
end

# the iterations from the model of earlier ones, which are kept with their result
function resume(start::Convergence, method::Feautrier, spec::Spec, atoms::Atoms, abund::Abundances,
                freq::Frequencies; kw...)
    c = converge(method, spec, atoms, abund, start.model, freq; kw...)
    typeof(c)(c.model, c.radiation, c.history, c.converged, start)
end
