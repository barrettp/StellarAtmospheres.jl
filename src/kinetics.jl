# The sums over the frequencies of the linearized rate equations of a non-LTE model: the radiative rates and their
# derivatives, after ALIST2 of TLUSTY.

"""
    Kinetics

The sums over frequency of the rate equations of a non-LTE model, from [`integrate`](@ref).

- `rates`: the radiative [`Rates`](@ref) of all transitions, matrices (transition, depth), in the radiation field of the
  linearization, without preconditioning (`RRU`, `RRD`)
- `slope`: the derivative of the downward rates with respect to the temperature at a fixed radiation field, a matrix
  (transition, depth) (`DRDT`)
- `B`: the derivatives of the rate equations that come from the radiation field at the frequencies of the approximate
  lambda operator, through `Λ*` and the source function, an array (variable, level group, depth) (`APT`, `APN`, `APP`)

The variables of `B` are the temperature, the electron density and the populations of the level groups of
[`lump`](@ref), and its second index is the group whose rate equation the derivative belongs to. The equation of the
reference level of each element, which the conservation of its atoms replaces, has no share in it. A transition counts
positively in the group of its lower level and negatively in that of its upper one.
"""
struct Kinetics{T<:Real}
    rates::Rates{Matrix{T}}
    slope::Matrix{T}
    B::Array{T,3}
end

Kinetics(nk::Integer, nx::Integer, ng::Integer, nd::Integer) =
    Kinetics(Rates(zeros(nk, nd), zeros(nk, nd)), zeros(nk, nd), zeros(nx, ng, nd))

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

# Add the frequency `ij` with weight w, where the mean intensity is J at each depth. `response` holds the derivatives dS
# of the source function, the diagonal lambda operator Λ and the group of each level, at the frequencies that the
# approximate lambda operator treats. The downward rates still lack the factor of `invert!`.
function add!(s::Kinetics, atoms::Atoms, table::CrossSections, ij::Integer, w::Real, J::AbstractVector, surveys;
              bergfc::Real, response = nothing)
    K = constants()
    ν = table.ν[ij]
    w₀ = w * K.PI4H / ν                              # weight of the integral of 4πJ/hν
    B = K.BN * (ν * FREQUENCY_UNIT)^3                # 2hν³/c²
    for (id, d) in enumerate(surveys)
        x = exp(-K.HK * (1 / d.T) * ν)
        for (j, k) in enumerate(table.transitions)
            σ = section(atoms, table, ij, j, d.dissolved, d.ne, d.T; bergfc)
            t = atoms.transitions[k]
            (σ <= 0 || d.zeroed[t.lower] || d.zeroed[t.upper]) && continue
            down = σ * w₀ * (J[id] + B) * x
            s.rates.up[k, id] += σ * w₀ * J[id]
            s.rates.down[k, id] += down
            s.slope[k, id] += down * ν * K.HK / d.T^2
            response === nothing && continue
            (; dS, Λ, index) = response
            net = (d.abtra[j] - d.emtra[j] * x) * σ * w₀ * Λ[id]        # of dS in the net rate upward
            for (level, sense) in ((t.lower, 1), (t.upper, -1))
                d.replaced[level] && continue
                for v in axes(dS, 1)
                    s.B[v, index[level], id] += sense * net * dS[v, id]
                end
            end
        end
    end
    s
end

# give the downward rates of the continua the ratio of the two coefficients of each transition
function invert!(s::Kinetics, atoms::Atoms, surveys)
    for (id, d) in enumerate(surveys), (k, t) in enumerate(atoms.transitions)
        isline(t) && continue
        factor = invert(atoms, t, d.T, d.ne, d.sbf, d.g)
        s.rates.down[k, id] *= factor
        s.slope[k, id] *= factor
    end
    s
end
