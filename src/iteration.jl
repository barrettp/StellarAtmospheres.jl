# The iterations of complete linearization to a converged model (the main program, RESOLV, SOLVE and ACCEL2 of TLUSTY):
# each one linearizes the model, solves for the corrections of the variables and rebuilds the model from them. Some
# iterations reuse the matrix of an earlier one (Kantorovich), some start from variables extrapolated from the last
# four (Ng). The convective and non-LTE parts are not implemented.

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

The result of [`converge`](@ref): the `model`, its `radiation` field, the `history` of the iterations and whether the
largest relative change fell below the limit (`converged`).
"""
struct Convergence{T<:Real,R<:Radiation}
    model::Model{T}
    radiation::R
    history::Vector{Iteration{T}}
    converged::Bool
end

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

# the model of new variables ψ: its temperature, densities and LTE populations (INILAM and STEQEQ)
function rebuild(model::Model, atoms::Atoms, abund::Abundances, ψ::AbstractMatrix, number::Integer; limitdensity,
                 bergfc, popzero)
    nd = length(model.dm)
    wmm = abund.wmm[1:nd]
    N, temp = ψ[number, :], ψ[number+TEMPERATURE_ROW, :]
    elec = ψ[number+ELECTRON_ROW, :]
    dens = clamp.(wmm .* (N .- elec), model.dens ./ limitdensity, model.dens .* limitdensity)
    popul = reduce(hcat, [populate(atoms, abund, id, elec[id], temp[id], dens[id] / wmm[id]; bergfc,
                                   popzer = popzero) for id in 1:nd])
    totn = isempty(model.totn) ? model.totn : dens ./ wmm .+ elec
    Model(model.dm, temp, elec, dens; totn, zd = model.zd, popul)
end

"""
    converge(Feautrier(), spec, atoms, abund, model, freq) -> Convergence
    converge(Feautrier(), spec, atoms, abund, freq) -> Convergence

Iterate complete linearization from the LTE `model`, or from the LTE-grey model, until no variable changes by more than
a fraction `Δmax` or `niter` iterations are done. The `model` of the result has the variables of the last iteration.

The keywords are those of [`linearize`](@ref) and [`solve`](@ref)`(linearization)`, `niter`, `Δmax`, `kantorovich`
(the matrix is reused after this iteration, except where the variables are extrapolated; negative: in all iterations
after its absolute value; zero: never), `ngstart` and `ngstep` (the first iteration with Ng extrapolation, at least 4 or
0 for none, and the interval to the next ones), `popzero` and, for the grey model, those of `solve(spec, …)`. `ksng` and
`ncorrection` must keep their default behaviour. With [`Tlusty208`](@ref) no iteration after the 18th is complete
because of the extrapolation schedule.
"""
function converge(method::Feautrier, spec::Spec, atoms::Atoms, abund::Abundances, model::Model{T},
                  freq::Frequencies;
                  niter::Integer = 30, Δmax::Real = 1e-3, kantorovich::Integer = 4, ngstart::Integer = 7,
                  ngstep::Integer = 4, ksng::Integer = 0, ncorrection::Integer = -1, overrelax::Real = 1.0,
                  limitglobal::Real = 10.0, limittemp::Real = 1.25, limitdensity::Real = 10.0, popzero::Real = 1e-20,
                  bergfc::Real = 1.0, kw...) where {T}
    ngstart == 0 || ngstart >= NG_EARLIEST ||
        throw(ArgumentError("the extrapolation needs $NG_EARLIEST iterations: ngstart = $ngstart"))
    ksng == 0 || throw(ArgumentError("only the extrapolation of all variables (ksng = 0) is implemented"))
    ncorrection <= 1 || throw(ArgumentError("the correction of the electron density (ielcor) is not implemented"))
    b = behaviour()
    history = Iteration{T}[]
    past = Matrix{T}[]                  # the variables of the latest iterations that were not extrapolated
    forms = nothing                     # the forms of the radiative equilibrium, chosen in the first iteration
    matrix = nothing
    converged = false
    # reused: TLUSTY then takes the opacities of the formal solutions, whose electron scattering is Thomson's, and not
    # those of the derivatives (ALISK2 in place of ALIST2)
    linear(model, reused) = linearize(method, spec, atoms, abund, model, freq; bergfc, forms,
                                      scattering = reused ? Corrected() : b, kw...)
    remake(ψ, l) = rebuild(model, atoms, abund, ψ, length(l.equilibrium.points) + 1; limitdensity, bergfc, popzero)

    for i in 1:niter
        reused = matrix !== nothing && isreused(b, i; kantorovich, ngstart, ngstep)
        extrapolated = isaccelerated(i; ngstart, ngstep) && length(past) >= 3
        if extrapolated
            # TLUSTY extrapolates from the variables of the formal solutions, before it forms the sums
            l = linear(model, true)
            model = remake(extrapolate(l.ψ, past[end], past[end-1], past[end-2]), l)
        end
        l = linear(model, reused)
        forms === nothing && (forms = (l.equilibrium.reint, l.equilibrium.redif))
        if !extrapolated
            push!(past, l.ψ)
            length(past) > 3 && popfirst!(past)
        end
        reused ? (l = Linearization(matrix, l.rhs, l.ψ, l.equilibrium)) : (matrix = l.matrix)
        c = solve(l; overrelax, limitglobal, limittemp, limitdensity)
        number = length(l.equilibrium.points) + 1
        change = maximum(abs, c.change)
        push!(history, Iteration{T}(change, maximum(abs, view(c.change, number + TEMPERATURE_ROW, :)), reused,
                                    extrapolated))
        model = remake(c.ψ, l)

        converged = change <= Δmax
        (converged || !isfinite(change) || (i > 1 && change > DIVERGENCE)) && break
    end

    radiation = solve(method, spec, atoms, model, freq; bergfc, kw...)
    Convergence(model, radiation, history, converged)
end

converge(method::Feautrier, spec::Spec, atoms::Atoms, abund::Abundances, freq::Frequencies; kw...) =
    converge(method, spec, atoms, abund, solve(spec, atoms, abund, freq; kw...), freq; kw...)
