# The derivatives of the continuum opacity and emissivity with respect to the temperature, the electron density and
# the populations of the linearized levels, after OPACFD of TLUSTY, and the choice of the linearized levels and
# frequencies (LEVSET, REFLEV, INIFRC).

const SAHA_EXPONENT = 1.5         # the Saha-Boltzmann factor goes as T^(-3/2)
const SHARED_GROUP = -100         # a group code (IMODL) below this joins the levels of an ion that have it
const ALL_POINTS = 100            # a linearized range of a continuum that ends here or later takes in all higher points
const COMPTON = 8.0935e-21        # h / mₑc² in Hz⁻¹ (XCON of COMSET)

# the rows of the derivative matrices: temperature, electron density and then the levels
const TEMPERATURE_ROW = 1
const ELECTRON_ROW = 2
const FIXED_ROWS = 2

"""
    Gradient

The derivatives `χ` of the extinction (absorption less stimulated emission plus scattering) and `η` of the thermal
emissivity, per cm³, at one depth point. They are matrices (variable, frequency); the variables are the temperature,
the electron density and then the populations of the linearized levels, in the order of [`linearize`](@ref)`(atoms)`
for an LTE model, or the total populations of the level groups of [`lump`](@ref)`(atoms)` for a non-LTE one.
"""
struct Gradient{T<:Real}
    χ::Matrix{T}
    η::Matrix{T}
end

Base.show(io::IO, g::Gradient) = print(io, "Gradient(", size(g.χ, 1), " variables at ", size(g.χ, 2), " frequencies)")

# The cross-section of the electron scattering in the linearized equations. COMSET gives the array SIGEC, which OPACFD
# uses, the Klein-Nishina correction of first order even without Compton scattering (ICOMPT = 0); OPACF1, which the
# formal solutions of the lambda iterations use, keeps the Thomson cross-section.
scatter(::Corrected, ν::Real) = constants().THOMSON
scatter(::Tlusty208, ν::Real) = constants().THOMSON * (1 - 2 * COMPTON * ν)

"""
    linearize(atoms) -> Vector{Int}

The levels whose populations are linearization variables for an LTE model (`LEVSET` with `iflev = 1`): the ground
level of each explicit ion and the level above the last one. The other levels follow these (see [`relate`](@ref)).
"""
linearize(atoms::Atoms) = sort!(unique!(Int[n for ion in atoms.ions for n in (ion.nfirst, ion.nnext)]))

"""
    lump(atoms) -> Vector{Vector{Int}}

The groups of levels whose total populations are the linearization variables of a non-LTE model (`LEVSET` with
`iflev = 0`): the levels of an ion that have the same group code in the data file (`IMODL < -100`) form one group, and
every other level is a group of its own. Within a group the ratios of the populations stay fixed while the equations
are linearized. Levels that follow another level are not implemented, nor are levels in LTE that share their group.
"""
function lump(atoms::Atoms)
    any(l -> !(l.group == 0 || (l.group < SHARED_GROUP && !l.lte)), atoms.levels) &&
        throw(ArgumentError(
            "the linearization of levels that follow others, or in LTE within a group, is not implemented"))
    groups = Vector{Int}[]
    shared = Dict{Tuple{Int,Int},Int}()             # the group of an ion with a group code
    for (n, level) in enumerate(atoms.levels)
        k = level.group < SHARED_GROUP ? get!(shared, (level.ion, level.group), length(groups) + 1) : length(groups) + 1
        k > length(groups) && push!(groups, Int[])
        push!(groups[k], n)
    end
    groups
end

"""
    linearize(atoms, freq) -> Vector{Int}

The points of the frequency grid at which the mean intensity is a linearization variable (`IJALI = 0`): those next
to the ionization edges that the continua of the data files ask for (subroutine `INIFRC`), and the points of lines that
the data files select (`IJALIS`). The approximate lambda operator treats all the others.
"""
function linearize(atoms::Atoms, freq::Frequencies)
    points = Int[]
    for (k, tr) in enumerate(atoms.transitions)
        if isline(tr)
            append!(points, choose(freq.treatment, tr, k, freq.range[k]))
        else
            isempty(tr.points) || append!(points, choose(freq.treatment, tr, freq.level[tr.lower], length(freq)))
        end
    end
    sort!(unique!(points))
end

# The points of a continuum that are linearization variables, counted back from the point `level` just above its edge,
# on a grid of n points
function choose(::Explicit, tr::Transition, level::Integer, n::Integer)
    j₀ = level + 1
    last(tr.points) < ALL_POINTS ? [j₀ - k for k in tr.points if 1 <= j₀ - k <= n] : collect(1:min(j₀, n))
end

# Opacity sampling (IJALI2): as many points as the data file names, from the one above the edge. Where it asks for all
# points TLUSTY, in INIFRC, adds the first of the grid.
function choose(::Sampled, tr::Transition, level::Integer, n::Integer)
    points = first(tr.points) > 0 ? collect(max(level - length(tr.points) + 1, 1):level) : Int[]
    takes(behaviour(), tr.points) && push!(points, 1)
    points
end

# The points of a line of an opacity-sampling grid that are linearization variables (IJALI2): as many as the data file
# names, around the point at the centre of the line; for an explicit line all but the middle ones
function choose(s::Sampled, tr::Transition, k::Integer, own::AbstractUnitRange)
    isempty(own) && return own
    listed = tr.data.linear
    first(listed) >= 0 || throw(ArgumentError("linearized points of a line read from unit 57 are not supported"))
    (isempty(listed) || first(listed) == 0) && return tr.mode < 0 ? own[1:0] : own        # IFC0 = 0
    n = length(listed)
    n == length(own) && return tr.mode < 0 ? own : own[1:0]
    c, half = s.centre[k], n ÷ 2
    c > 0 || return own[1:0]
    tr.mode < 0 ? intersect(c-half:c+half, own) : setdiff(own, c-half+1:c+half-1)
end

choose(::Explicit, tr::Transition, k::Integer, own::AbstractUnitRange) = choose(tr, own)

# The points of a line that are linearization variables (IJALIS), of its points `own`: those that the data file lists
# for a line that the approximate lambda operator treats otherwise (mode < 0), and all but those for an explicit line
function choose(tr::Transition, own::AbstractUnitRange)
    isempty(own) && return own
    listed = tr.data.linear
    first(listed) >= 0 || throw(ArgumentError("linearized points of a line read from unit 57 are not supported"))
    named = first(listed) == 0 ? own[1:0] : own[first(listed):min(last(listed), length(own))]
    tr.mode < 0 ? named : setdiff(own, named)
end

# the ions of each explicit element
group(atoms::Atoms) = [[i for i in atoms.ions if i.atom == atom] for atom in unique(i.atom for i in atoms.ions)]

# the ion of the chain that has the level n
seek(chain::AbstractVector{IonLevels}, n::Integer) = findfirst(i -> i.nfirst <= n <= i.nlast, chain)

# the reference level of the element with the ions `chain`: the ground level of the ion that has the most populated
# level, or the highest level (REFLEV with modref = 1)
function refer(chain::AbstractVector{IonLevels}, pop::AbstractVector)
    span = first(chain).nfirst:last(chain).nnext
    ref, most = first(span), 0.0
    for n in span
        pop[n] >= most && ((ref, most) = (n, pop[n]))
    end
    ref == last(span) ? ref : chain[seek(chain, ref)].nfirst
end

"""
    relate(atoms, levels, T, ne, pop) -> Matrix

How the temperature, the electron density and the populations of all levels depend on the linearization variables of
an LTE model at one depth: the matrix (variable, temperature, electron density and level) that turns derivatives with
respect to all level populations into those with respect to the variables, `levels` = [`linearize`](@ref)`(atoms)`.

A level that is not linearized keeps its Saha-Boltzmann ratio to the reference level of its atom, the ground level of
the most populated ion or the highest level (`refmode = :populated`), so that its population changes with that of the
reference level, with the temperature and with the electron density (`REFLEV`, `LEVGRP`, `OPAINI`).
"""
function relate(atoms::Atoms, levels::AbstractVector{<:Integer}, T::Real, ne::Real, pop::AbstractVector)
    kT = constants().BOLTZMANN * T
    nlevel = length(atoms.levels)
    R = zeros(FIXED_ROWS + length(levels), FIXED_ROWS + nlevel)
    R[TEMPERATURE_ROW, TEMPERATURE_ROW] = R[ELECTRON_ROW, ELECTRON_ROW] = 1
    row = Dict(n => FIXED_ROWS + k for (k, n) in enumerate(levels))
    for (n, r) in row
        R[r, FIXED_ROWS+n] = 1
    end
    saha(n) = -(SAHA_EXPONENT + atoms.levels[n].E / kT) / T      # ∂ ln(Saha-Boltzmann factor) / ∂T
    stage = zeros(Int, nlevel)        # ionizations from a level to the highest one of its atom
    slope = zeros(nlevel)             # ∂ ln(population / that of the highest level) / ∂T
    for chain in group(atoms)
        span = first(chain).nfirst:last(chain).nnext
        above = 0.0
        for (k, ion) in enumerate(reverse(chain))
            for n in ion.nfirst:ion.nlast
                stage[n], slope[n] = k, above + saha(n)
            end
            above += saha(ion.nfirst)
        end
        stage[last(span)], slope[last(span)] = 0, 0.0

        ref = refer(chain, pop)
        pop[ref] > 0 || continue
        for n in span
            haskey(row, n) && continue
            R[row[ref], FIXED_ROWS+n] = pop[n] / pop[ref]
            R[TEMPERATURE_ROW, FIXED_ROWS+n] = pop[n] * (slope[n] - slope[ref])
            R[ELECTRON_ROW, FIXED_ROWS+n] = pop[n] * (stage[n] - stage[ref]) / ne
        end
    end
    R
end

"""
    relate(atoms, groups, T, ne, pop) -> Matrix

The same for a non-LTE model, whose variables are the total populations of the level `groups` of [`lump`](@ref)`(atoms)`:
each level of a group changes with the total in proportion to its share of it (`SBPSI` of `LEVGRP`), and does not depend
on the temperature or the electron density.
"""
function relate(atoms::Atoms, groups::AbstractVector{<:AbstractVector}, T::Real, ne::Real, pop::AbstractVector)
    R = zeros(FIXED_ROWS + length(groups), FIXED_ROWS + length(atoms.levels))
    R[TEMPERATURE_ROW, TEMPERATURE_ROW] = R[ELECTRON_ROW, ELECTRON_ROW] = 1
    for (k, levels) in enumerate(groups)
        total = sum(n -> pop[n], levels)
        total > 0 || continue
        for n in levels
            R[FIXED_ROWS+k, FIXED_ROWS+n] = pop[n] / total
        end
    end
    R
end

# the derivatives that `sweep` collects, with respect to the temperature, the electron density and all populations
struct Tally{T<:Real,V<:AbstractVector}
    temp::T
    ne::T
    pop::V
    χ::Matrix{T}
    η::Matrix{T}
end

# a continuum: its absorption is proportional to the population of the lower level, its emission to that of the upper
# one and to the electron density
function tally!(s::Tally, ij::Integer, tr::Transition, σ::Real, emission::Real)
    s.η[TEMPERATURE_ROW, ij] -= emission * (SAHA_EXPONENT + tr.ν * constants().HK / s.temp) / s.temp
    s.η[ELECTRON_ROW, ij] += emission / s.ne
    s.pop[tr.upper] != 0 && (s.η[FIXED_ROWS+tr.upper, ij] += emission / s.pop[tr.upper])
    s.pop[tr.lower] != 0 && (s.χ[FIXED_ROWS+tr.lower, ij] += σ)
    nothing
end

# a line: its absorption is proportional to the population of the lower level and its emission to that of the upper
# one. The temperature dependence of the profile is neglected, which leaves that of the factor exp(hν₀/kT) in the
# emission.
function tally!(s::Tally, ij::Integer, ::LineView, tr::Transition, absorption::Real, emission::Real)
    s.η[TEMPERATURE_ROW, ij] -= emission * tr.ν * constants().HK / s.temp^2
    s.pop[tr.upper] != 0 && (s.η[FIXED_ROWS+tr.upper, ij] += emission / s.pop[tr.upper])
    s.pop[tr.lower] != 0 && (s.χ[FIXED_ROWS+tr.lower, ij] += absorption / s.pop[tr.lower])
    nothing
end

# free-free absorption of an ion, proportional to the electron density and the population of the next ion
function tally!(s::Tally, ij::Integer, ion::IonLevels, off::Real, decay::Real)
    for d in (s.χ, s.η)
        d[TEMPERATURE_ROW, ij] -= off * decay
        d[ELECTRON_ROW, ij] += off / s.ne
        s.pop[ion.nnext] != 0 && (d[FIXED_ROWS+ion.nnext, ij] += off / s.pop[ion.nnext])
    end
    nothing
end

# A line that is quenched, at the frequency ν with the Boltzmann factor x: its absorption is its stimulated emission
# whatever the upper level and the temperature, so that the difference of the two has no derivatives.
function quench!(s::Tally, ij::Integer, tr::Transition, emission::Real, ν::Real, x::Real)
    hk = constants().HK
    s.η[TEMPERATURE_ROW, ij] -= emission * tr.ν * hk / s.temp^2
    s.χ[TEMPERATURE_ROW, ij] += emission * x * (ν - tr.ν) * hk / s.temp^2
    if s.pop[tr.upper] != 0
        s.η[FIXED_ROWS+tr.upper, ij] += emission / s.pop[tr.upper]
        s.χ[FIXED_ROWS+tr.upper, ij] += emission * x / s.pop[tr.upper]
    end
    return nothing
end

# the stimulated emission, as `sweep` applies it to the sum `e`: the absorption loses e exp(-hν/kT), the emissivity
# is e exp(-hν/kT) times `B` = 2hν³/c²
function stimulate!(s::Tally, ij::Integer, e::Real, ν::Real, xkf::Real, B::Real)
    s.η[TEMPERATURE_ROW, ij] += e * ν * constants().HK / s.temp^2
    for x in axes(s.χ, 1)
        s.χ[x, ij] -= s.η[x, ij] * xkf
        s.η[x, ij] *= B * xkf
    end
    nothing
end

"""
    differentiate(atoms, table, T, ne, pop, wop, wnhint, g, sbf; levels = linearize(atoms), kw...)
        -> (Continuum, Gradient)

The opacity and emissivity that [`absorb`](@ref) gives for the same arguments, those of the continua and, with its
keyword `lines`, of the lines, and their derivatives with respect to the linearization variables (subroutine
`OPACFD`). With the behaviour [`Tlusty208`](@ref) the electron
scattering, in `abso` and `scat`, has the Klein-Nishina correction of first order, which `OPACFD` applies. As there,
the temperature dependence of the Gaunt factors, of the line profiles and of the additional sources of `OPADD` is
neglected, and so are the derivatives of the scattering coefficient other than that of the Thomson scattering. So is
all that changes with the occupation probabilities, by temperature and electron density: the dissolved fractions of the
pseudo-continua, and the cross-sections and statistical weights of the merged levels. The keyword `scattering`, a
[`Behaviour`](@ref), gives the electron scattering in place of the current behaviour.
"""
function differentiate(atoms::Atoms, table::CrossSections, T::Real, ne::Real, pop::AbstractVector,
                       wop::AbstractVector, wnhint::AbstractVector, g::AbstractVector, sbf::AbstractVector;
                       levels::AbstractVector = linearize(atoms), scattering::Behaviour = behaviour(), lines = nothing,
                       kw...)
    n, nx = length(table.ν), FIXED_ROWS + length(atoms.levels)
    s = Tally(float(T), float(ne), pop, zeros(nx, n), zeros(nx, n))
    c = Continuum(n)
    layer = condense(atoms, table, T, ne, pop, wop, wnhint, g, sbf; lines)
    differentiate!(c, s, atoms, table, layer, 1:n, scattering; kw...)
    R = relate(atoms, levels, T, ne, pop)
    c, Gradient(R * s.χ, R * s.η)
end

# the opacity and emissivity of the layer at the frequencies `points` of the table, into the first elements of `c`, and
# in the tally their derivatives with respect to the temperature, the electron density and all populations
function differentiate!(c::Continuum, s::Tally, atoms::Atoms, table::CrossSections, layer::Layer,
                        points::AbstractUnitRange{<:Integer}, scattering::Behaviour; kw...)
    fill!(s.χ, 0)
    fill!(s.η, 0)
    for (i, ij) in enumerate(points)
        s.χ[ELECTRON_ROW, i] = scatter(scattering, table.ν[ij])
    end
    sweep!(c, s, atoms, table, layer, points; kw...)
    thomson = constants().THOMSON
    for (i, ij) in enumerate(points)
        Δ = layer.ne * (scatter(scattering, table.ν[ij]) - thomson)
        c.abso[i] += Δ
        c.scat[i] += Δ
    end
    c
end
