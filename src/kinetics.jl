# The linearized rate equations of a non-LTE model: the sums over frequency of the radiative rates and their derivatives
# (ALIST2 and BPOPE of TLUSTY), and the rows of the level groups in the linearized equations (BPOP).

const COLLISION_STEP = 1e-4                      # relative step of the temperature derivative of the collisional rates

"""
    Kinetics

The sums over frequency of the rate equations of a non-LTE model, from [`integrate`](@ref).

- `rates`: the radiative [`Rates`](@ref) of all transitions, matrices (transition, depth), in the radiation field of the
  linearization, without preconditioning (`RRU`, `RRD`)
- `slope`: the derivative of the downward rates with respect to the temperature at a fixed radiation field, a matrix
  (transition, depth) (`DRDT`)
- `B`: the derivatives of the rate equations that come from the radiation field at the frequencies of the approximate
  lambda operator, through `Λ*` and the source function, an array (variable, level group, depth) (`APT`, `APN`, `APP`)
- `edge`: those at the lower boundary through its condition, an array (variable, level group) with the variables of
  `derive!`'s `dS₋` (`AAPT`, `AAPN`, `AAPP`, `AAPM`, `APM`), which only 3.02 has
- `J`: the derivatives of the rate equations with respect to the mean intensities at the linearized frequencies, an
  array (frequency, level group, depth)
- `replaced`: the reference levels, whose rate equations give way to the conservation of the atoms, (level, depth)
- `zeroed`: the levels that are negligible by these rates and are left out of the linearized rate equations,
  (level, depth)

The variables of `B` are the temperature, the electron density and the populations of the level groups of
[`lump`](@ref), and the second index of `B` and `J` is the group whose rate equation the derivative belongs to. The
equation of a reference level has no share in them. A transition counts positively in the group of its lower level and
negatively in that of its upper one.
"""
struct Kinetics{T<:Real}
    rates::Rates{Matrix{T}}
    slope::Matrix{T}
    B::Array{T,3}
    edge::Matrix{T}
    J::Array{T,3}
    replaced::BitMatrix
    zeroed::BitMatrix
    iron::Union{Nothing,IronSections}
end

Kinetics(nk::Integer, nx::Integer, ng::Integer, nf::Integer, nlevel::Integer, nd::Integer; iron = nothing) =
    Kinetics(Rates(zeros(nk, nd), zeros(nk, nd)), zeros(nk, nd), zeros(nx, ng, nd), zeros(nx + 2, ng), zeros(nf, ng, nd),
             falses(nlevel, nd), falses(nlevel, nd), iron)

Base.show(io::IO, k::Kinetics) =
    print(io, "Kinetics(", size(k.B, 3), " depths, ", size(k.B, 2), " level groups, ", size(k.slope, 1),
          " transitions)")

# the group of each level
function assign(groups::AbstractVector{<:AbstractVector}, nlevel::Integer)
    index = zeros(Int, nlevel)
    for (k, levels) in enumerate(groups)
        index[levels] .= k
    end
    index
end

# The derivatives of the rate equations through the frequencies of the approximate lambda operator of one block, which
# are gathered to be added at once. The mean intensity follows the source function: `source[v, id, i]` is Λ dS/dv at
# the depth id and the frequency i of the block, and `net[g, id, i]` the sum over the transitions of the derivatives of
# the rate equation of the level group g with respect to that mean intensity.
struct Responses{T<:Real}
    source::Array{T,3}
    net::Array{T,3}
    edge::Matrix{T}                  # Λ dS₋ at the lower boundary (variable, i)
end

Responses(nx::Integer, ng::Integer, nd::Integer, n::Integer) =
    Responses(zeros(nx, nd, n), zeros(ng, nd, n), zeros(nx + 2, n))

clear!(::Nothing) = nothing
clear!(r::Responses) = (fill!(r.net, 0); r)

# set the source derivatives of one depth and frequency; there are none at a linearized point
prime!(::Nothing, id::Integer) = nothing

function prime!((r, i, dS, Λ, dS₋)::Tuple, id::Integer)
    for v in axes(dS, 1)
        r.source[v, id, i] = Λ[id] * dS[v, id]
    end
    if id == size(dS, 2) && couples(behaviour())        # no other behaviour has these terms in its rate equations
        for v in axes(dS₋, 1)
            r.edge[v, i] = Λ[id] * dS₋[v]
        end
    end
    nothing
end

respond!(::Kinetics, ::Nothing, g::Integer, id::Integer, net::Real) = nothing
function respond!(::Kinetics, (r, i)::Tuple, g::Integer, id::Integer, net::Real)
    r.net[g, id, i] += net
    nothing
end

# add the first n frequencies of a block to the sums of the depth id
function add!(s::Kinetics, r::Responses, n::Integer, id::Integer)
    mul!(view(s.B, :, :, id), view(r.source, :, id, 1:n), view(r.net, :, id, 1:n)', true, true)
    id == size(s.B, 3) && mul!(s.edge, view(r.edge, :, 1:n), view(r.net, :, id, 1:n)', true, true)
    s
end

# the derivative by the mean intensity of the net rate upward of a transition with the cross-section σ and the
# populations abtra and emtra that absorb and emit in it, at a frequency of weight w₀ and Boltzmann factor x
slope(σ::Real, abtra::Real, emtra::Real, x::Real, w₀::Real) = (abtra - emtra * x) * σ * w₀

# Add the frequency `ij` with weight w to the sums of the depth id, of the survey d, where J is the mean intensity at
# each depth. `response` is (responses, i, dS, Λ, dS₋) at a frequency of the approximate lambda operator, the i-th of its
# block, and `nothing` at a linearized one, and `index` the group of each level. The downward rates still lack the
# factor of `invert!`.
function add!(s::Kinetics, atoms::Atoms, table::CrossSections, ij::Integer, w::Real, J::AbstractVector, id::Integer, d,
              response; bergfc::Real, index::AbstractVector{<:Integer}, profiles::Union{Nothing,LineProfiles} = nothing)
    K = constants()
    ν = table.ν[ij]
    w₀ = w * K.PI4H / ν                              # weight of the integral of 4πJ/hν
    B = K.BN * (ν * FREQUENCY_UNIT)^3                # 2hν³/c²
    x = exp(-K.HK * (1 / d.T) * ν)
    prime!(response, id)
    probe(atoms, table, profiles, ij, id, d; bergfc) do k, σ, abtra, emtra
        t = atoms.transitions[k]
        (σ <= 0 || d.zeroed[t.lower] || d.zeroed[t.upper]) && return
        down = σ * w₀ * (J[id] + B) * x
        s.rates.up[k, id] += σ * w₀ * J[id]
        s.rates.down[k, id] += down
        s.slope[k, id] += down * ν * K.HK / d.T^2
        net = slope(σ, abtra, emtra, x, w₀)
        for (level, sense) in ((t.lower, 1), (t.upper, -1))
            d.replaced[level] || respond!(s, response, index[level], id, sense * net)
        end
    end
    s
end

# Add the derivatives of the rate equations with respect to the mean intensity at the linearized point `point`, the
# frequency `ij` with weight w (BPOPE). This follows `neglect!`, whose levels these derivatives leave out.
function add!(s::Kinetics, atoms::Atoms, table::CrossSections, ij::Integer, w::Real, surveys, point::Integer;
              bergfc::Real, index::AbstractVector{<:Integer}, profiles::Union{Nothing,LineProfiles} = nothing)
    K = constants()
    ν = table.ν[ij]
    w₀ = w * K.PI4H / ν
    for (id, d) in enumerate(surveys)
        x = exp(-K.HK * (1 / d.T) * ν)
        probe(atoms, table, profiles, ij, id, d; bergfc) do k, σ, abtra, emtra
            t = atoms.transitions[k]
            (σ <= 0 || s.zeroed[t.lower, id] || s.zeroed[t.upper, id]) && return
            net = slope(σ, abtra, emtra, x, w₀)
            for (level, sense) in ((t.lower, 1), (t.upper, -1))
                s.replaced[level, id] || (s.J[point, index[level], id] += sense * net)
            end
        end
    end
    s
end

# give the downward rates the ratio of the two coefficients of each transition
function invert!(s::Kinetics, atoms::Atoms, surveys)
    for (id, d) in enumerate(surveys), (k, t) in enumerate(atoms.transitions)
        factor = invert(atoms, t, d.T, d.ne, d.sbf, d.g)
        s.rates.down[k, id] *= factor
        s.slope[k, id] *= factor
    end
    s
end

# the reference levels, and the levels that are negligible by the rates of the linearization (REFLEV in BPOP) unless
# `zeroed` says which to leave out
function neglect!(s::Kinetics, atoms::Atoms, surveys; popzero2::Real,
                  zeroed::Union{Nothing,AbstractMatrix{Bool}} = nothing)
    for (id, d) in enumerate(surveys)
        rates = Rates(view(s.rates.up, :, id), view(s.rates.down, :, id))
        s.replaced[:, id] .= d.replaced
        for chain in group(atoms)
            span = first(chain).nfirst:last(chain).nnext
            ref = first(span) - 1 + findfirst(view(d.replaced, span))
            s.zeroed[span, id] .= zeroed === nothing ? neglect(atoms, chain, ref, d.ne, d.sbf, rates; popzero2) :
                                  view(zeroed, span, id)
        end
    end
    s
end

# whether a level is left out of the charge conservation and the rate equations
excluded(s::Kinetics, n::Integer, d::Integer) = s.zeroed[n, d]

# Whether a group whose levels are all left out of the rate equations has an identity for its equation. TLUSTY's RATMAT
# gives one only to the levels of atoms none of whose levels are lumped (IIEXP > 0); in the others the sums of the
# approximate lambda operator are all that is left of the equation, which is then nearly singular.
ispinned(::Corrected, atoms::Atoms, members) = true
function ispinned(::Tlusty, atoms::Atoms, members)
    atom(level) = atoms.ions[level.ion].atom
    own = atom(atoms.levels[first(members)])
    !any(l -> l.group < SHARED_GROUP && atom(l) == own, atoms.levels)
end

# The rate equations of the level groups at depth d, with the conservation of the atoms in the rows of the groups of
# the reference levels (BPOP). The derivatives hold the radiation field fixed, except for what `s` has added to it.
function equilibrate!(M::BlockTridiagonal, b, d, p, c, s::Kinetics; bergfc::Real, hcollisions::Union{Nothing,Symbol},
                      popzero::Real, removed::Union{Nothing,AbstractVector{Bool}})
    K = constants()
    (; atoms, abund, levels, R) = c
    T, ne = p.T[d], p.ne[d]
    pop = view(p.popul, :, d)
    wop, wnhint = weigh(atoms, ne, T; bergfc, iron = s.iron, depth = d, perturbers = perturb(Structure, atoms, pop))
    sbf, _, g = balance(atoms, ne, T, wnhint)
    collisional = collide(atoms, ne, T; bergfc, hcollisions, wnhint, iron = s.iron)
    δT = COLLISION_STEP * T
    warmer = collide(atoms, ne, T + δT; bergfc, hcollisions, wnhint, iron = s.iron)

    number = p.nf + 1
    temp, elec = number + TEMPERATURE_ROW, number + ELECTRON_ROW
    column(group) = number + FIXED_ROWS + group
    index = assign(levels, length(pop))
    share(n) = R[FIXED_ROWS+index[n], FIXED_ROWS+n]

    # the groups that are negligible in their element hold no atoms, and like them the emptied ones have no correction
    held = collect(float(eltype(pop)), pop)
    empty, void = falses(length(levels)), falses(length(levels))
    for (k, members) in enumerate(levels)
        atom = atoms.ions[atoms.levels[first(members)].ion].atom
        total = p.ρ[d] / p.wmm[d] * abund.abundance[atom, d] / abund.ytot[d]
        n = sum(i -> pop[i], members)
        gone = removed !== nothing && all(view(removed, members))
        negligible = !(n > 0 && n / total >= popzero)
        (gone || negligible) || continue
        empty[k], void[k] = true, gone || n <= 0
        negligible && (held[members] .= 0)
    end

    for chain in group(atoms)
        ref = findfirst(n -> s.replaced[n, d], first(chain).nfirst:last(chain).nnext) + first(chain).nfirst - 1
        conserve!(M, b, d, column(index[ref]), p, c, chain, held)
    end

    for (k, t) in enumerate(atoms.transitions)
        i, j = t.lower, t.upper
        (s.zeroed[i, d] || s.zeroed[j, d]) && continue
        up = (collisional.up[k] + s.rates.up[k, d]) * wop[j]
        down = (collisional.down[k] + s.rates.down[k, d]) * wop[i]
        net = up * held[i] - down * held[j]

        # the derivatives of the net rate by T and nₑ: those of the collisional coefficient, of the radiative rate
        # downward and of the factor that gives the rates downward
        dC = (warmer.up[k] - collisional.up[k]) / δT
        lower = isline(t) ? pop[i] * wop[j] : crowd(behaviour(), pop[i], wop[j])
        upper = pop[j] * wop[i]
        flux = upper * (s.rates.down[k, d] + collisional.down[k])
        dlnfdT = isline(t) ? -K.HK * t.ν / T^2 : -(SAHA_EXPONENT + K.HK * t.ν / T) / T
        dlnfdne = isline(t) ? 0.0 : 1 / ne
        excess = lower - upper * invert(atoms, t, T, ne, sbf, g)
        ∂T = excess * dC - flux * dlnfdT - upper * s.slope[k, d]
        ∂ne = excess * collisional.up[k] / ne - flux * dlnfdne

        for (level, sense) in ((i, 1), (j, -1))
            s.replaced[level, d] && continue
            row = column(index[level])
            M.B[row, column(index[i]), d] += sense * up * share(i)
            M.B[row, column(index[j]), d] -= sense * down * share(j)
            M.B[row, temp, d] += sense * ∂T
            M.B[row, elec, d] += sense * ∂ne
            b[row, d] -= sense * net
        end
    end

    for k in eachindex(levels)
        row = column(k)
        for point in 1:p.nf
            M.B[row, point, d] += s.J[point, k, d]
        end
        for v in axes(s.B, 1)
            M.B[row, number+v, d] += s.B[v, k, d]
        end
        if d == size(s.B, 3)                            # through the condition at the lower boundary
            for v in axes(s.B, 1)
                M.A[row, number+v, d] += s.edge[v, k]
            end
            M.A[row, number, d] += s.edge[end-1, k]
            M.B[row, number, d] += s.edge[end, k]
        end
        # A negligible group loses its derivatives by the populations only, as in TLUSTY. One with no atoms enters no
        # other equation and gets no correction; TLUSTY takes an emptied one out of the system, after summing the
        # other equations with the populations that it has gained since.
        members = levels[k]
        if empty[k]
            M.B[row, void[k] ? Colon() : column.(eachindex(levels)), d] .= 0
            M.A[row, :, d] .= 0
            M.B[row, row, d] = 1
            b[row, d] = 0
        elseif all(n -> s.zeroed[n, d] && !s.replaced[n, d], members) && ispinned(behaviour(), atoms, members)
            # Levels that are left out have no rate equation of their own. What they still hold, when the radiation that
            # leaves them out is newer than their populations, is taken away (RATMAT).
            M.B[row, :, d] .= 0
            M.A[row, :, d] .= 0
            M.B[row, row, d] = 1
            b[row, d] = -sum(n -> pop[n], members)
        end
    end

    # A level that its data file keeps in LTE has its Saha ratio to the ground level of the next ion for its equation,
    # which neither the rates nor the radiation enter. The derivatives of the ratio by T and nₑ are not formed, so the
    # structure must be held (`fixmodel`).
    for ion in atoms.ions, n in ion.nfirst:ion.nlast
        (atoms.levels[n].lte && !s.replaced[n, d] && !s.zeroed[n, d] && !empty[index[n]]) || continue
        row = column(index[n])
        ratio = ne * sbf[n] * wop[n]
        M.B[row, :, d] .= 0
        M.A[row, :, d] .= 0
        M.B[row, row, d] = 1
        M.B[row, column(index[ion.nnext]), d] = -ratio * share(ion.nnext)
        b[row, d] = ratio * held[ion.nnext] - held[n]
    end
    nothing
end
