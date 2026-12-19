# The iterations of complete linearization to a converged model (the main program, RESOLV, SOLVE and ACCEL2 of TLUSTY):
# each one linearizes the model, solves for the corrections of the variables and rebuilds the model from them. Some
# iterations reuse the matrix of an earlier one (Kantorovich), some start from variables extrapolated from the last
# four (Ng). Out of LTE the populations are brought into statistical equilibrium before each linearization. The
# convective parts are not implemented.

const NG_LAST_COMPLETE = 18     # TLUSTY makes no iteration after this one complete for following an extrapolation
const NG_EARLIEST = 4           # an extrapolation needs four iterations
const DIVERGENCE = 1e16         # a larger relative change after the first iteration stops the run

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

# the last iteration that is complete because it follows an extrapolation
horizon(::Corrected) = typemax(Int)
horizon(::Tlusty208) = NG_LAST_COMPLETE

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

# the iterations do not follow TLUSTY yet with lines out of detailed balance
function restrict(spec::Spec, atoms::Atoms)
    spec.lte || all(t -> !isline(t) || t.mode == 0, atoms.transitions) ||
        throw(ArgumentError("iterating a model with lines that are not in detailed balance is not implemented yet"))
end

"""
    converge(Feautrier(), spec, atoms, abund, model, freq) -> Convergence
    converge(Feautrier(), spec, atoms, abund, freq) -> Convergence

Iterate complete linearization from the `model`, until no variable changes by more than a fraction `Δmax` or `niter`
iterations are done. Without a model the iterations start from the LTE-grey one; out of LTE (`spec.lte = false`) with
`spec.ltgrey = false` they start from the converged LTE model instead, which is made first and returned as `start`.

In LTE the `model` of the result has the variables of the last iteration. Out of LTE every iteration first brings the
populations into statistical equilibrium with the radiation, `nλ` times (`nλtemp` times once no temperature changes by
more than a fraction `Δmaxtemp`), and the result is that of one more such step after the last iteration.

The keywords are those of [`linearize`](@ref) and [`solve`](@ref)`(linearization)`, `niter`, `Δmax`, `kantorovich`
(the matrix is reused after this iteration, except where the variables are extrapolated; negative: in all iterations
after its absolute value; zero: never), `ngstart` and `ngstep` (the first iteration with Ng extrapolation, at least 4 or
0 for none, and the interval to the next ones), `popzero` and, for the grey model, those of `solve(spec, …)`. Out of LTE
also those of [`irradiate`](@ref) and [`populate`](@ref), `zeroiter` (the iterations that choose the negligible levels)
and `popzch` (level groups below this fraction of the atoms of their element do not count in the convergence). `ksng`,
`ncorrection` and `ngformal` must keep their default behaviour. Out of LTE the lines must be in detailed balance: the
iterations with other lines are not implemented yet, though [`linearize`](@ref) and [`solve`](@ref) take them. With
[`Tlusty208`](@ref) no iteration after the 18th is complete because of the extrapolation schedule.
"""
function converge(method::Feautrier, spec::Spec, atoms::Atoms, abund::Abundances, model::Model{T},
                  freq::Frequencies;
                  niter::Integer = 30, Δmax::Real = 1e-3, kantorovich::Integer = 4, ngstart::Integer = 7,
                  ngstep::Integer = 4, ksng::Integer = 0, ncorrection::Integer = -1, overrelax::Real = 1.0,
                  limitglobal::Real = 10.0, limittemp::Real = 1.25, limitdensity::Real = 10.0, popzero::Real = 1e-20,
                  popzch::Real = 1e-15, zeroiter::Integer = 1, nλ::Integer = 2, Δmaxtemp::Real = 0.01,
                  nλtemp::Integer = 1, ngformal::Integer = 7, bergfc::Real = 1.0, kw...) where {T}
    ngstart == 0 || ngstart >= NG_EARLIEST ||
        throw(ArgumentError("the extrapolation needs $NG_EARLIEST iterations: ngstart = $ngstart"))
    restrict(spec, atoms)
    ksng == 0 || throw(ArgumentError("only the extrapolation of all variables (ksng = 0) is implemented"))
    ncorrection <= 1 || throw(ArgumentError("the correction of the electron density (ielcor) is not implemented"))
    spec.lte || zeroiter >= 1 ||
        throw(ArgumentError("the negligible levels are chosen in the first iterations: zeroiter = $zeroiter"))
    spec.lte || (nλ >= 1 && nλtemp >= 1) ||
        throw(ArgumentError("every iteration needs a Λ iteration: nλ = $nλ, nλtemp = $nλtemp"))
    spec.lte || ngformal <= 0 || max(nλ, nλtemp) < ngformal ||
        throw(ArgumentError("the acceleration of the Λ iterations (iacpp) is not implemented"))
    b = behaviour()
    s = track(spec, T)
    history = Iteration{T}[]
    past = Matrix{T}[]                  # the variables of the latest iterations that were not extrapolated
    forms = nothing                     # the forms of the radiative equilibrium, chosen in the first iteration
    matrix = nothing
    converged = false
    loops = nλ                          # the Λ iterations of each iteration
    groups = spec.lte ? linearize(atoms) : lump(atoms)

    # what iteration i does: whether it reuses the matrix, still empties populations and still chooses the levels
    plan(i) = (reused = matrix !== nothing && isreused(b, i; kantorovich, ngstart, ngstep);
               (; reused, kept = !reused && (ngstart == 0 || i < ngstart), zeroing = i <= zeroiter))
    relax(model, p, loops) = relax!(s, method, spec, atoms, abund, model, freq; kw..., loops, p..., popzero, bergfc)
    # reused: TLUSTY then takes the opacities of the formal solutions, whose electron scattering is Thomson's, and not
    # those of the derivatives (ALISK2 in place of ALIST2)
    linear(model, p, reused) =
        linearize(method, spec, atoms, abund, model, freq; kw..., bergfc, forms,
                  scattering = reused ? Corrected() : b, configure(s; p.kept, p.zeroing, popzero)...)
    remake(model, ψ, l) = rebuild(s, model, atoms, abund, ψ, length(l.equilibrium.points) + 1, groups; limitdensity,
                                  bergfc, popzero)

    for i in 1:niter
        p = plan(i)
        extrapolated = isaccelerated(i; ngstart, ngstep) && length(past) >= 3
        model = relax(model, p, loops)
        i == 1 && (forms = divide(s, method, spec, atoms, abund, freq; kw..., bergfc))
        if extrapolated
            # TLUSTY extrapolates from the variables of the formal solutions, before it forms the sums
            l = linear(model, p, true)
            model = relax(remake(model, extrapolate(l.ψ, past[end], past[end-1], past[end-2]), l), p, loops)
        end
        l = linear(model, p, p.reused)
        record!(s, l, atoms, abund, model; p.kept, p.zeroing, popzch)
        forms === nothing && (forms = (l.equilibrium.reint, l.equilibrium.redif))
        if !extrapolated
            push!(past, l.ψ)
            length(past) > 3 && popfirst!(past)
        end
        p.reused ? (l = Linearization(matrix, l.rhs, l.ψ, l.equilibrium)) : (matrix = l.matrix)
        c = solve(l; overrelax, limitglobal, limittemp, limitdensity)
        number = length(l.equilibrium.points) + 1
        temperature = maximum(abs, view(c.change, number + TEMPERATURE_ROW, :))
        change = maximum(abs, discount!(c.change, s, number + FIXED_ROWS))
        push!(history, Iteration{T}(change, temperature, p.reused, extrapolated))
        model = remake(model, c.ψ, l)
        temperature < Δmaxtemp && (loops = nλtemp)

        converged = change <= Δmax
        (converged || !isfinite(change) || (i > 1 && change > DIVERGENCE)) && break
    end
    # out of LTE the populations of the final model are those of its own radiation
    all(h -> isfinite(h.change), history) && (model = relax(model, plan(length(history) + 1), 1))

    radiation = solve(method, spec, atoms, model, freq; bergfc, kw...)
    Convergence(model, radiation, history, converged)
end

function converge(method::Feautrier, spec::Spec, atoms::Atoms, abund::Abundances, freq::Frequencies; kw...)
    restrict(spec, atoms)               # before the LTE iterations that would precede the refusal
    spec.lte || spec.ltgrey || return resume(converge(method, thermalize(spec), atoms, abund, freq; kw...),
                                             method, spec, atoms, abund, freq; kw...)
    converge(method, spec, atoms, abund, solve(spec, atoms, abund, freq; kw...), freq; kw...)
end

# the iterations from the model of earlier ones, which are kept with their result
function resume(start::Convergence, method::Feautrier, spec::Spec, atoms::Atoms, abund::Abundances,
                freq::Frequencies; kw...)
    c = converge(method, spec, atoms, abund, start.model, freq; kw...)
    typeof(c)(c.model, c.radiation, c.history, c.converged, start)
end
