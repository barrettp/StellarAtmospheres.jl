# The sums over the frequencies that the approximate lambda operator treats: the radiative equilibrium in its integral
# and differential forms, the radiative force of the hydrostatic equilibrium, and their derivatives, after ALIFR1 and
# ALIST2 of TLUSTY with the default settings (`ifali = 5`, `ilmcor = 3`, `irder = 3`). The sums of the rate equations of a
# non-LTE model are in kinetics.jl.

const EMISSIVITY_FLOOR = degrade(1e-35)   # ALIFR1 keeps the emissivity above this value

"""
    Linearized

A sum over the frequencies at every depth point, `value`, and its derivatives with respect to the linearization
variables (see [`Gradient`](@ref)) at the same depth, `B`, and at the depth above, `A`, both matrices (variable,
depth). The names are those of the blocks of the linearized equations.
"""
struct Linearized{T<:Real}
    value::Vector{T}
    B::Matrix{T}
    A::Matrix{T}
end

Linearized(nx::Integer, nd::Integer) = Linearized(zeros(nd), zeros(nx, nd), zeros(nx, nd))

"""
    Equilibrium

What [`integrate`](@ref) gives for a model, summed over the frequencies that the approximate lambda operator treats.

- `integral`: the net cooling ∫(η - χₐJ) dν (`FCOOLI`; χₐ is the extinction less the Thomson scattering) and its
  derivatives (`REIT`, `REIN`, `REIP`)
- `differential`: the Eddington flux ∫d(fK J)/dτ dν (`FLFIX`; at the surface ∫fH J dν) and its derivatives (`REDT`,
  `REDN`, `REDP` and, for the depth above, `REDTM`, `REDNM`, `REDPM`)
- `hydrostatic`: the radiative force (`FPRD`, which times 4π/c is a force per cm²) and its derivatives (`HEIT`,
  `HEIN`, `HEIP`, `HEITM`, `HEINM`, `HEIPM`)
- `density`: the derivatives of the differential form that come from the density, at the same depth and at the one
  above (rows 1 and 2; `REDX`, `REDXM`)
- `particles`: the derivatives of the differential form at the lower boundary through its condition by the total
  particle density there and at the depth above, which 3.02 has (`REDM`, `REDMM`)
- `τ`: the Rosseland optical depth
- `reint`, `redif`: the weights of the two forms of the radiative equilibrium at each depth
- `levels`, `points`: the linearized levels of an LTE model or level groups of a non-LTE one ([`linearize`](@ref),
  [`lump`](@ref)) and the linearized frequency points
- `kinetics`: the [`Kinetics`](@ref), the sums of the rate equations of a non-LTE model, or `nothing` for an LTE one
- `counted`: whether each frequency counts in the radiative force at each depth (frequency, depth): the strongest
  points of lines are left out where the force is large (`RADPRE`)
- `radiation`: the [`Radiation`](@ref) field at all frequencies
- `intensity`: the mean intensity at the linearized points (point, depth) that Ng's extrapolation takes (`RADEX`): that
  of `radiation`, or with [`Tlusty208`](@ref) that of the formal solutions of `RADPRE`, those of the `entering` model

The sums of a form of the radiative equilibrium are zero at the depths where its weight is zero.
"""
struct Equilibrium{T<:Real,R<:Radiation,L<:AbstractVector,K}
    integral::Linearized{T}
    differential::Linearized{T}
    hydrostatic::Linearized{T}
    density::Matrix{T}
    particles::Vector{T}
    τ::Vector{T}
    reint::Vector{T}
    redif::Vector{T}
    levels::L
    points::Vector{Int}
    counted::BitMatrix
    radiation::R
    intensity::Matrix{T}
    kinetics::K
end

Base.show(io::IO, e::Equilibrium) =
    print(io, "Equilibrium(", length(e.τ), " depths, ", length(e.levels), " linearized levels, ",
          length(e.points), " linearized frequencies)")

# The derivatives dS (variable, depth) of the source function at one frequency, with the corrections of the improved
# boundary conditions. `dS₋` receives those at the lower boundary with respect to the depth above and, after them, the ones
# with respect to the total particle density at the depth above and at the boundary itself, which only 3.02 has.
function derive!(dS, dS₋, boundary::Boundary, ν, lowerbc, m, T, ρ, wmm, χ, η, σ, σₑ, J, Λ, q₀, dχ, dη)
    nd = length(m)
    coupled = couples(behaviour())
    for id in 1:nd
        S = η[id] / χ[id]
        if coupled                                      # of the whole source function, S + σJ/χ
            whole = S + σ[id] * J[id] / χ[id]
            for x in axes(dS, 1)
                dS[x, id] = S * dη[x, id] / η[id] - whole * dχ[x, id] / χ[id]
            end
            dS[ELECTRON_ROW, id] += σₑ * J[id] / χ[id]  # the Thomson scattering
            continue
        end
        correction = 1 / (1 - Λ[id] * σ[id] / χ[id])
        a = b = S                                       # factors of the emissivity and the population derivatives
        if id == 1
            Δτ = (χ[1] / ρ[1] + χ[2] / ρ[2]) * (m[2] - m[1]) / 2
            a = S * (1 + 2 / Δτ * q₀)
            b = S * (1 + 4 / Δτ * q₀)                   # ALIFR1 uses another factor for the populations
        end
        for x in axes(dS, 1)
            dS[x, id] = correction * (a * dη[x, id] / η[id] - (x > FIXED_ROWS ? b : a) * dχ[x, id] / χ[id])
        end
    end

    fill!(dS₋, 0)
    improve!(dS, dS₋, boundary, ν, lowerbc, m, T, ρ, wmm, χ, dχ)
end

# the corrections of the derivatives at the lower boundary of a stellar atmosphere, from the diffusion approximation;
# the central plane of a disk needs none
improve!(dS, dS₋, ::Midplane, ν, lowerbc, m, T, ρ, wmm, χ, dχ) = dS

function improve!(dS, dS₋, ::Semiinfinite, ν, lowerbc, m, T, ρ, wmm, χ, dχ)
    nd = length(m)
    h = 1 / ((m[nd] - m[nd-1]) / 2 * (χ[nd] / ρ[nd] + χ[nd-1] / ρ[nd-1]))
    ∂B = differentiate(planck, ν, T[nd]) * h
    if lowerbc === :firstorder
        dS[TEMPERATURE_ROW, nd] += ∂B
        return dS
    end
    Bν, Bν₋ = planck(ν, T[nd]), planck(ν, T[nd-1])
    D = (Bν * (1 + 4 / 3 * h) - 4 / 3 * Bν₋ * h) * h * h
    column(id) = (m[nd] - m[nd-1]) / 2 / ρ[id]
    E = D * column(nd)
    for x in axes(dS, 1)
        dS[x, nd] -= E * dχ[x, nd]
    end
    dS[TEMPERATURE_ROW, nd] += ∂B * (1 + 2 / 3 * h)
    dS[ELECTRON_ROW, nd] -= E * χ[nd] * wmm[nd] / ρ[nd]
    if lowerbc === :exact
        E = D * column(nd - 1)
        for x in axes(dS, 1)
            dS₋[x] = -E * dχ[x, nd-1]
        end
        dS₋[TEMPERATURE_ROW] -= differentiate(planck, ν, T[nd-1]) * h * h * 2 / 3
        dS₋[ELECTRON_ROW] -= E * χ[nd-1] * wmm[nd-1] / ρ[nd-1]
        if couples(behaviour())
            dS₋[end-1] = E * χ[nd-1] * wmm[nd-1] / ρ[nd-1]
            dS₋[end] = D * column(nd) * χ[nd] * wmm[nd] / ρ[nd]
        end
    end
    dS
end

# the opacities of a model at all frequencies and depths, matrices (frequency, depth), and their derivatives with
# respect to the linearization variables at the frequencies that are kept, arrays (variable, depth, frequency)
struct Opacities{T<:Real}
    χ::Matrix{T}                    # extinction
    η::Matrix{T}                    # thermal emissivity
    σ::Matrix{T}                    # scattering coefficient
    dχ::Array{T,3}
    dη::Array{T,3}
    σₑ::Vector{T}                   # electron scattering cross-section at each frequency
end

const BLOCK = 256                   # number of frequencies whose derivatives are held at a time

# the extinction, thermal emissivity and scattering coefficient that the linearized equations take, with the electron
# scattering cross-sections σₑ
function opacify(atoms::Atoms, table::CrossSections, model::Model, layers::AbstractVector{<:Layer},
                 σₑ::AbstractVector; neutrals::Union{Nothing,AbstractVector{Neutrals}} = nothing,
                 background::Union{Nothing,TableSections} = nothing, kw...)
    nν, nd = length(table.ν), length(model.dm)
    χ, η, σ = zeros(nν, nd), zeros(nν, nd), zeros(nν, nd)
    thomson = constants().THOMSON
    buffers = [Continuum(nν) for _ in 1:recruit(nd)]
    spread(nd, length(buffers)) do id, worker
        c = buffers[worker]
        sweep!(c, nothing, atoms, table, layers[id], 1:nν;
               neutrals = neutrals === nothing ? Neutrals() : neutrals[id], kw...)
        ne = model.elec[id]
        for ij in 1:nν
            Δ = ne * (σₑ[ij] - thomson)
            χ[ij, id] = (c.abso[ij] + Δ) + ((c.scat[ij] + Δ) - ne * σₑ[ij])
            η[ij, id] = c.emis[ij]
            σ[ij, id] = c.scat[ij] + Δ
        end
    end
    shroud!(χ, η, background, model)
    χ, η, σ
end

# the work arrays of one task that differentiates the opacities of a depth
struct Workspace{T<:Real}
    χ::Matrix{T}                    # with respect to all populations
    η::Matrix{T}
    c::Continuum{T}
end

Workspace(nall::Integer, n::Integer) = Workspace(zeros(nall, n), zeros(nall, n), Continuum(n))

# The derivatives of the opacities of a model with respect to the linearization variables, block by block of
# frequencies, in work arrays that all blocks share
struct Derivatives{T<:Real}
    dχ::Array{T,3}                  # (variable, depth, frequency of the block)
    dη::Array{T,3}
    spaces::Vector{Workspace{T}}    # one for each task
    relations::Vector{Matrix{T}}    # `relate` at each depth
end

function Derivatives(atoms::Atoms, model::Model, levels::AbstractVector, nν::Integer)
    nd, nx, nall = length(model.dm), FIXED_ROWS + length(levels), FIXED_ROWS + length(atoms.levels)
    n = min(BLOCK, nν)
    relations = [relate(atoms, levels, model.temp[id], model.elec[id], view(model.popul, :, id)) for id in 1:nd]
    spaces = [Workspace(nall, n) for _ in 1:recruit(nd)]
    Derivatives(zeros(nx, nd, n), zeros(nx, nd, n), spaces, relations)
end

# fill the derivatives of the frequencies `block`
function differentiate!(d::Derivatives, atoms::Atoms, table::CrossSections, model::Model,
                        layers::AbstractVector{<:Layer}, block::AbstractUnitRange{<:Integer}, scattering::Behaviour; kw...)
    n = length(block)
    spread(length(layers), length(d.spaces)) do id, worker
        (; χ, η, c) = d.spaces[worker]
        s = Tally(float(model.temp[id]), float(model.elec[id]), layers[id].pop, χ, η)
        differentiate!(c, s, atoms, table, layers[id], block, scattering; kw...)
        mul!(view(d.dχ, :, id, 1:n), d.relations[id], view(χ, :, 1:n))
        mul!(view(d.dη, :, id, 1:n), d.relations[id], view(η, :, 1:n))
    end
    d
end

# The source derivatives of the frequencies of one block, dS (variable, depth, frequency) and dS₋ (of `derive!`,
# frequency), and the depth columns of one frequency of each task
struct Sources{T<:Real}
    dS::Array{T,3}
    dS₋::Matrix{T}
    columns::Vector{NTuple{4,Vector{T}}}    # χ, η, σ and Λ
end

function Sources(nx::Integer, nd::Integer, n::Integer)
    columns = [ntuple(_ -> zeros(nd), 4) for _ in 1:recruit(n)]
    Sources(zeros(nx, nd, n), zeros(nx + 2, n), columns)
end

# Add all frequencies to the sums, block by block of their derivatives: first the derivatives of the source function,
# frequency by frequency, and then the sums, group by group of depths with the frequencies in order. The loop is in a
# function of its own so that the types of its variables are known in it.
function traverse!(e::Equilibrium, kinetics, responses, work::Derivatives, sources::Sources, dχ::Array, dη::Array,
                   frequencies, atoms::Atoms, table::CrossSections, model::Model, freq::Frequencies,
                   abund::Abundances, layers, radiation::Radiation, χ::Matrix, η::Matrix, σ::Matrix, σₑ::Vector,
                   counted, surveys, index, profiles; boundary::Boundary, lowerbc::Symbol, reused::Bool,
                   bergfc::Real, scattering::Behaviour, contributions)
    nν, nd = length(freq), length(model.dm)
    points = e.points
    (; dS, dS₋, columns) = sources
    depths = share(nd)
    for block in Iterators.partition(1:nν, BLOCK)
        differentiate!(work, atoms, table, model, layers, block, scattering; contributions...)
        clear!(responses)
        spread(length(block), length(columns)) do i, worker
            ij = block[i]
            ∂χ, ∂η = view(work.dχ, :, :, i), view(work.dη, :, :, i)
            for m in searchsorted(frequencies, ij)
                dχ[:, :, m] .= ∂χ
                dη[:, :, m] .= ∂η
            end
            insorted(ij, points) && return      # linearized frequencies enter the equations themselves
            χν, ην, σν, Λ = columns[worker]
            for id in 1:nd
                χν[id], ην[id], σν[id] = χ[ij, id], max(η[ij, id], EMISSIVITY_FLOOR), σ[ij, id]
                Λ[id] = radiation.Λ[ij, id]
            end
            derive!(view(dS, :, :, i), view(dS₋, :, i), boundary, freq.ν[ij], lowerbc, model.dm, model.temp,
                    model.dens, abund.wmm, χν, ην, σν, σₑ[ij], view(radiation.J, ij, :), Λ, radiation.q₀[ij], ∂χ, ∂η)
            nothing                                     # or the view that `derive!` returns would be allocated
        end
        spread(length(depths)) do k, _
            for (i, ij) in enumerate(block)
                J = view(radiation.J, ij, :)
                if insorted(ij, points)
                    kinetics === nothing && continue
                    for id in depths[k]
                        add!(kinetics, atoms, table, ij, freq.w[ij], J, id, surveys[id], nothing; bergfc, index, profiles)
                    end
                    continue
                end
                ∂S, ∂S₋, Λ = view(dS, :, :, i), view(dS₋, :, i), view(radiation.Λ, ij, :)
                χν, ην, σν = view(χ, ij, :), view(η, ij, :), view(σ, ij, :)
                fK, fH, counts = view(radiation.fK, ij, :), radiation.fH[ij], view(counted, ij, :)
                ∂χ, ∂η = view(work.dχ, :, :, i), view(work.dη, :, :, i)
                for id in depths[k]
                    add!(e, id, freq.w[ij], σₑ[ij], ∂S, ∂S₋, lowerbc, model.dm, model.dens, χν, ην, σν, J, fK, Λ, fH, ∂χ,
                         ∂η, model.elec; reused, counted = counts)
                    kinetics === nothing ||
                        add!(kinetics, atoms, table, ij, freq.w[ij], J, id, surveys[id], (responses, i, ∂S, Λ, view(dS₋, :, i));
                             bergfc, index, profiles)
                end
            end
            kinetics === nothing && return
            for id in depths[k]
                add!(kinetics, responses, length(block), id)
            end
        end
    end
    nothing
end

# The fractions of the gravity above which the radiative force of lines is cut (RADPRE, XGRAD), at each of the top depths;
# the last holds below them. `xgrad` = 0, -1 or -2 chooses a table and a positive value is the fraction itself.
const FORCE_LIMITS = ((0.1, 0.3, 0.5, 0.7, 0.9, 0.92, 0.94, 0.96, 0.98, 0.99),
                      (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.92, 0.94, 0.96, 0.98, 0.99),
                      (0.1, 0.2, 0.3, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.84, 0.87, 0.9, 0.93, 0.95,
                       0.97, 0.98, 0.99))

function fraction(xgrad::Real, d::Integer)
    xgrad > 0 && return store(behaviour(), Float64(xgrad))
    xgrad in (0, -1, -2) ||
        throw(ArgumentError("linearizing further frequencies of strong lines (xgrad = $xgrad) is not implemented"))
    table = FORCE_LIMITS[1-Int(xgrad)]
    spell(behaviour(), table[min(d, length(table))])
end

# The gravity at each depth against which RADPRE measures the radiative force. TLUSTY takes what its variable GRAV holds,
# which for a disk it has not set before the first linearization and which afterwards is the gravity between the last two
# depths, `gravity`.
oppose(::Behaviour, star::Star, model::Model, gravity::Real) = fill(weigh(star), length(model.dm))
oppose(::Corrected, disk::Disk, model::Model, gravity::Real) = weigh(disk) .* model.zd
oppose(::Tlusty, disk::Disk, model::Model, gravity::Real) = fill(float(gravity), length(model.dm))

# The model of which TLUSTY uses what it computed for the last Λ iteration, although the populations have changed since:
# the `entering` model, if there was one. RADPRE takes its opacities to choose the points that it leaves out, and INILAM
# the ratios of its levels to share an extrapolated total among them.
lag(::Corrected, model::Model, entering) = model
lag(::Tlusty, model::Model, ::Nothing) = model
lag(::Tlusty, model::Model, entering::Model) = entering

# Whether OPAINI runs again after the Λ iterations, as it does in 3.02: the mean intensities of Ng's extrapolation and
# the shares of an extrapolated level group are then those of the populations they ended with, and RADPRE alone lags
refreshes(::Behaviour) = false
refreshes(::Tlusty302) = true

# Whether each frequency counts in the radiative force at each depth (RADPRE): where the force per unit mass exceeds the
# allowed fraction of the gravity, the points of lines are left out, the largest contributions first, until it does not.
# The two deepest points keep all.
function screen(::Nothing, w, radiation, χ, model::Model, gravity; xgrad::Real)
    trues(size(radiation.J))
end

function screen(lines::LineProfiles, w, radiation, χ, model::Model, gravity; xgrad::Real)
    (; J, fK, fH) = radiation
    nν, nd = size(J)
    m, ρ = model.dm, model.dens
    K = constants()
    counted = trues(nν, nd)
    online = [lines.start[ij+1] > lines.start[ij] for ij in 1:nν]
    force = zeros(nν)
    for d in 1:nd
        if xgrad > 0 && d > 1
            counted[:, d] .= view(counted, :, 1)
            continue
        end
        d < nd - 1 || continue
        for ij in 1:nν
            force[ij] = d == 1 ? K.PCK * w[ij] * fH[ij] * J[ij, 1] * χ[ij, 1] / ρ[1] :
                        K.PCK * w[ij] * (fK[ij, d] * J[ij, d] - fK[ij, d-1] * J[ij, d-1]) / (m[d] - m[d-1])
        end
        total = sum(force)
        limit = gravity[d] * fraction(xgrad, d)
        for ij in sortperm(force; rev = true)
            total > limit || break
            online[ij] || continue
            counted[ij, d] = false
            total -= force[ij]
        end
    end
    counted
end

# The scattering that the net cooling leaves out of the extinction, of all of it (s) and that of the electrons alone (sₑ).
# TLUSTY's ALIFR1 leaves out only the latter, and so counts Rayleigh scattering as absorption, where ALIFRK, which takes
# its place in an iteration that reuses a matrix, and BRE at the linearized frequencies leave out all of it.
exclude(::Behaviour, s, sₑ, reused::Bool) = s
exclude(::Tlusty208, s, sₑ, reused::Bool) = reused ? s : sₑ

# Whether the radiative equilibrium at the depth id has the terms that come from the density: 3.02 has them (`F0`,
# `F0M`) at the lower boundary alone
densifies(::Behaviour, id::Integer, nd::Integer) = true
densifies(::Tlusty302, id::Integer, nd::Integer) = id == nd

# 3.02 multiplies the derivatives of the surface flux by no Eddington factor
shed(::Behaviour, fH::Real) = fH
shed(::Tlusty302, fH::Real) = one(fH)

# The depth whose Eddington factor the lower boundary's derivatives by the depth above take, and their sign in the
# hydrostatic equilibrium: 3.02 takes that of the depth above, and the other sign
borrow(::Behaviour, nd::Integer) = nd, 1
borrow(::Tlusty302, nd::Integer) = nd - 1, -1

# add the frequency with weight w, at which the electron scattering cross-section is σₑ, to the sums at the depth id
function add!(e::Equilibrium, id::Integer, w, σₑ, dS, dS₋, lowerbc, m, ρ, χ, η, σ, J, fK, Λ, fH, dχ, dη, ne;
              reused::Bool, counted)
    nd = length(m)
    I, D, H = e.integral, e.differential, e.hydrostatic
    xs = axes(dS, 1)

    if id == 1                                          # the surface
        if counted[1]
            H.value[1] += w * fH * χ[1] * J[1]
            for x in xs
                # 3.02 takes here the derivative of the thermal source alone
                thermal = dS[x, 1]
                if couples(behaviour())
                    thermal += σ[1] * J[1] / χ[1] * dχ[x, 1] / χ[1]
                    x == ELECTRON_ROW && (thermal -= σₑ * J[1] / χ[1])
                end
                H.B[x, 1] += w * fH * χ[1] * Λ[1] * thermal + w * fH * J[1] * dχ[x, 1]
            end
        end
        D.value[1] += w * fH * J[1]
        if e.redif[1] > 0
            for x in xs
                D.B[x, 1] += w * shed(behaviour(), fH) * Λ[1] * dS[x, 1]
            end
        end
    else
        # the hydrostatic equilibrium
        if counted[id]
            d, a = w * fK[id], w * fK[id-1]
            H.value[id] += d * J[id] - a * J[id-1]
            for x in xs
                H.B[x, id] += d * Λ[id] * dS[x, id]
                H.A[x, id] -= a * Λ[id-1] * dS[x, id-1]
            end
        end
        # the differential form of the radiative equilibrium
        ddt = 1 / (χ[id] / ρ[id] + χ[id-1] / ρ[id-1])
        inverse = ddt / ((m[id] - m[id-1]) / 2)         # 1 / Δτ
        flux = (J[id] * fK[id] - J[id-1] * fK[id-1]) * inverse
        D.value[id] += w * flux
        if e.redif[id] > 0
            here, above = w * fK[id] * inverse * Λ[id], -w * fK[id-1] * inverse * Λ[id-1]
            E = w * flux * ddt
            if densifies(behaviour(), id, nd)
                e.density[1, id] += E * χ[id]
                e.density[2, id] += E * χ[id-1]
            end
            for x in xs
                D.B[x, id] += here * dS[x, id] - E / ρ[id] * dχ[x, id]
                D.A[x, id] += above * dS[x, id-1] - E / ρ[id-1] * dχ[x, id-1]
            end
        end
    end

    # the dependence of the lower boundary condition on the depth above
    if id == nd && lowerbc === :exact
        of, sense = borrow(behaviour(), nd)
        d = w * fK[of] * Λ[nd]
        inverse = 1 / ((m[nd] - m[nd-1]) / 2 * (χ[nd] / ρ[nd] + χ[nd-1] / ρ[nd-1]))
        for x in xs
            counted[nd] && (H.A[x, nd] -= sense * d * dS₋[x])
            e.redif[nd] > 0 && (D.A[x, nd] += d * inverse * dS₋[x])
        end
        if e.redif[nd] > 0
            e.particles[1] += w * fK[nd] * Λ[nd] * inverse * dS₋[end]
            e.particles[2] += d * inverse * dS₋[end-1]
        end
    end

    # the integral form of the radiative equilibrium
    if e.reint[id] > 0
        # without the electron scattering; 3.02 leaves out all of it here as well
        χₐ = χ[id] - (couples(behaviour()) ? σ[id] : ne[id] * σₑ)
        emissivity = max(η[id], EMISSIVITY_FLOOR)
        I.value[id] += w * (emissivity - (χ[id] - exclude(behaviour(), σ[id], ne[id] * σₑ, reused)) * J[id])
        for x in xs
            dχₐ = dχ[x, id] - (x == ELECTRON_ROW ? σₑ : 0.0)
            I.B[x, id] += w * (χₐ * Λ[id] * dS[x, id] + J[id] * dχₐ - dη[x, id])
        end
    end
    e
end

"""
    integrate(Feautrier(), spec, atoms, abund, model, freq) -> Equilibrium

The sums over frequency of the linearized equilibrium equations of the `model`: its opacities and their derivatives,
the radiation field, and from them the radiative equilibrium, the radiative force, the Rosseland depth at which the
form of the radiative equilibrium changes and, unless `spec` is LTE, the radiative rates and their derivatives
(subroutines `ALIST2`, `ALIFR1` and `ROSSTD` of TLUSTY in its first iteration).

The keywords are those of [`solve`](@ref)`(Feautrier(), spec, …)`, and `τdiv` (the differential form of the radiative
equilibrium applies below this Rosseland depth) and `lowerboundary` (the number of depths at the bottom without the
integral form, `idlst`, at least 1). `forms`, a pair of weights per depth of the integral and the differential form,
replaces this choice, and `scattering`, a [`Behaviour`](@ref), gives the electron scattering of the opacities in place
of the current one. For a non-LTE model, `previous`, the rates of the last [`irradiate`](@ref), and `popzero2` decide
which ions are negligible, as there, and the populations `reference`, by default those of the model, choose the
reference level of each element; TLUSTY takes those of the model that `previous` belongs to. Other keywords are
ignored; `ndre`, `ifalih`, `refmode` and `radiationpressure` must keep their default values.

The lines with points on the grid count in all of these, with the profiles of the model unless `profiles`, a
[`LineProfiles`](@ref), gives them: those of [`select`](@ref), with its frequencies, for the sums that TLUSTY takes.

Where the radiative force is large compared with gravity, the strongest points of lines are left out of it (`RADPRE`):
`xgrad` = 0, -1 or -2 chooses a table of the allowed fractions of gravity and a positive value is the fraction at every
depth. For a disk the gravity is that of each depth; with [`Tlusty208`](@ref) it is `gravity`, by default 0, which
[`converge`](@ref) takes from the linearization before. With [`Tlusty208`](@ref) the points are chosen by the opacities
and the radiation of `entering`, the model that the last Λ iteration started from, where one is given. The `counted`
field of the result records which points count.
`reused` says that the sums are those of an iteration that keeps the matrix of an earlier one.
"""
function integrate(method::Feautrier, spec::Spec, atoms::Atoms, abund::Abundances, model::Model, freq::Frequencies;
                   kw...)
    last(prepare(method, spec, atoms, abund, model, freq; kw...))
end

# the weights of the integral and the differential form of the radiative equilibrium at each Rosseland depth (ROSSTD)
function divide(τ::AbstractVector, τdiv::Real, lowerboundary::Integer)
    nd = length(τ)
    idr = something(findlast(<=(τdiv), τ), 0)
    [id <= nd - lowerboundary ? 1.0 : 0.0 for id in 1:nd], [id < idr ? 0.0 : 1.0 for id in 1:nd]
end

# the opacities of the model and the sums over its frequencies
function prepare(method::Feautrier, spec::Spec, atoms::Atoms, abund::Abundances, model::Model, freq::Frequencies;
                 nμ::Integer = 3, scheme::Symbol = :feautrier, lowerbc::Symbol = :exact,
                 λcorrection::Union{Nothing,Symbol} = :scattering,
                 ali::Union{Nothing,Symbol} = :diagonal, Trad::Real = 0.0, bergfc::Real = 1.0, ifmoff::Bool = false,
                 hminus::Bool = true,
                 heminus::Bool = true, rayleighH::Bool = true, rayleighHe::Bool = true, h2plus::Bool = true,
                 τdiv::Real = 0.5, lowerboundary::Integer = 5, ndre::Bool = false, ifalih::Bool = false,
                 refmode::Symbol = :populated, radiationpressure::Bool = true, forms = nothing,
                 scattering::Behaviour = behaviour(),
                 previous::Union{Nothing,Rates} = nothing, popzero2::Real = 1e-20,
                 reference::AbstractMatrix = model.popul, zeroed::Union{Nothing,AbstractMatrix{Bool}} = nothing,
                 bfinterp::Bool = true, profiles::Union{Nothing,LineProfiles} = nothing, reused::Bool = false,
                 xgrad::Real = 0.0,
                 rayleigh::Union{Nothing,Symbol} = :analytic, gravity::Real = 0.0,
                 entering::Union{Nothing,Model} = nothing, kept = nothing,
                 composition::Union{Nothing,Composition} = nothing, kw...)
    restrict(spec; scheme, lowerbc, λcorrection, ali, Trad)
    !ndre && !ifalih || throw(ArgumentError("only ndre = false and ifalih = false are implemented"))
    refmode === :populated || throw(ArgumentError("only the reference levels of refmode = :populated are implemented"))
    radiationpressure || throw(ArgumentError("only radiationpressure = true is implemented"))
    lowerboundary >= 1 || throw(ArgumentError("the integral form at the lowest depth is not implemented"))
    size(reference) == size(model.popul) ||
        throw(DimensionMismatch("the reference populations must have the size of those of the model"))
    sources = choose(spec; bergfc, ifmoff, hminus, heminus, rayleighH, rayleighHe, h2plus)
    gas = composition === nothing ? abund : composition
    sources, neutrals = supplement(gas, spec, atoms, model, sources; kw...)

    nν, nd = length(freq), length(model.dm)
    length(abund.wmm) == nd || throw(DimensionMismatch("the abundances must have the $nd depths of the model"))
    levels, points = spec.lte ? linearize(atoms) : lump(atoms), linearize(atoms, freq)
    nx = FIXED_ROWS + length(levels)
    shapes = supply(profiles, spec, atoms, model, freq; abund, bergfc, kw...)
    table = tabulate(atoms, freq; bfinterp, ξ = get(kw, :ξ, 0.0))
    iron = spec.lte || !(shapes isa LineProfiles) ? nothing : shapes.iron
    layers = [condense(atoms, table, model, id; bergfc, profiles = shapes, iron) for id in 1:nd]
    σₑ = [scatter(scattering, ν) for ν in freq.ν]
    sources = withhold(table.background, sources)       # those that an opacity table has
    χ, η, σ = opacify(atoms, table, model, layers, σₑ; neutrals, table.background, sources...)
    boundary = bound(spec.object; kw...)
    radiation = solve(method, Angles(nμ), freq.ν, model.dm, model.temp, model.dens, χ, η, σ; boundary)

    # the Rosseland optical depth, and with it the depths of the two forms of the radiative equilibrium (ROSSTD); TLUSTY
    # takes it from the formal solutions of the lambda iterations, with Thomson scattering
    thomson = constants().THOMSON
    κ = map(1:nd) do id
        extinction = χ[:, id] .- model.elec[id] .* (σₑ .- thomson)
        first(average(freq.ν, freq.w, Continuum(extinction, η[:, id], σ[:, id]), model.temp[id])) / model.dens[id]
    end
    τ = zeros(nd)
    τ[1] = κ[1] * model.dm[1] / 2
    for id in 2:nd
        τ[id] = τ[id-1] + (model.dm[id] - model.dm[id-1]) / 2 * (κ[id] + κ[id-1])
    end
    reint, redif = forms === nothing ? divide(τ, τdiv, lowerboundary) : forms
    chooser = lag(behaviour(), model, entering)
    seen, extinction = chooser === model ? (radiation, χ) :
                       trace(method, spec, atoms, table, chooser; nμ, scheme, lowerbc, λcorrection, ali, Trad, bergfc,
                             ifmoff, hminus, heminus, rayleighH, rayleighHe, h2plus, profiles = shapes,
                             abund, composition, kw...)
    counted = screen(shapes, freq.w, seen, extinction, model, oppose(behaviour(), spec.object, model, gravity); xgrad)

    kinetics = spec.lte ? nothing :
               Kinetics(length(atoms.transitions), nx, length(levels), length(points), length(atoms.levels), nd;
                        iron = shapes isa LineProfiles ? shapes.iron : nothing)
    surveys = spec.lte ? nothing :
              [survey(atoms, table, model, id; bergfc, popzero2, previous, reference, zeroed, profiles = shapes)
               for id in 1:nd]
    index = spec.lte ? nothing : assign(levels, length(atoms.levels))

    e = Equilibrium(Linearized(nx, nd), Linearized(nx, nd), Linearized(nx, nd), zeros(2, nd), zeros(2), τ, reint, redif,
                    levels, points, counted, radiation,
                    (refreshes(behaviour()) ? radiation : seen).J[points, :], kinetics)
    frequencies = kept === nothing ? points : kept          # those whose derivatives are returned
    dχ, dη = zeros(nx, nd, length(frequencies)), zeros(nx, nd, length(frequencies))
    work = Derivatives(atoms, model, levels, nν)
    responses = spec.lte ? nothing : Responses(nx, length(levels), nd, min(BLOCK, nν))
    traverse!(e, kinetics, responses, work, Sources(nx, nd, min(BLOCK, nν)), dχ, dη, frequencies, atoms, table,
              model, freq, abund, layers, radiation, χ, η, σ, σₑ, counted, surveys, index, shapes; boundary, lowerbc,
              reused, bergfc, scattering, contributions = sources)
    if kinetics !== nothing
        invert!(kinetics, atoms, surveys)
        neglect!(kinetics, atoms, surveys; popzero2, zeroed)
        for (point, ij) in enumerate(points)
            add!(kinetics, atoms, table, ij, freq.w[ij], surveys, point; bergfc, index, profiles = shapes)
        end
    end
    for id in 1:nd
        e.density[1, id] *= abund.wmm[id] / model.dens[id]^2
        id > 1 && (e.density[2, id] *= abund.wmm[id-1] / model.dens[id-1]^2)
    end
    # only the transfer equations of a complete iteration take the scattering that TLUSTY adds there
    reused || stray!(σ, behaviour(), table.background, neutrals, model; rayleigh)
    Opacities(χ, η, σ, dχ, dη, σₑ), e
end
