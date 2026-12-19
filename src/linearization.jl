# The linearized equations of a model and their solution: the blocks of the transfer equation at the linearized
# frequencies (BRTE), of the hydrostatic and radiative equilibrium (BHE, BRE) and of the charge conservation and the
# level populations (BPOP; the rate equations of non-LTE are in kinetics.jl), and the correction of the variables
# (SOLVE). Convection (MATCON) is not included.
#
# The variables at each depth are the mean intensities at the linearized frequencies, the total particle density, the
# temperature, the electron density and the populations of the linearized levels (of the level groups in non-LTE). A row
# of a derivative matrix of `Gradient` (temperature, electron density, levels) is thus the variable that many places
# after the particle density.

"""
    Linearization

The linearized equations `matrix * δ = rhs` of a model ([`BlockTridiagonal`](@ref); a column of `δ` and `rhs` for each
depth) at the values `ψ` of the variables. The variables at each depth are, in this order, the mean intensity at each
linearized frequency of `equilibrium.points`, the total particle density, the temperature, the electron density and
the population of each level or level group of `equilibrium.levels`. The equations are the transfer equation at each
linearized frequency, the hydrostatic equilibrium, the radiative equilibrium, the charge conservation and, for each
population, in LTE the Saha-Boltzmann relation of the level to the reference level of its atom and in non-LTE the rate
equation of the group. The conservation of the atoms replaces the equation of the reference level of each element.
`equilibrium` is the [`Equilibrium`](@ref) of the model.
"""
struct Linearization{T<:Real,E<:Equilibrium}
    matrix::BlockTridiagonal{T}
    rhs::Matrix{T}
    ψ::Matrix{T}
    equilibrium::E
end

Base.show(io::IO, l::Linearization) =
    print(io, "Linearization(", size(l.rhs, 1), " variables at ", size(l.rhs, 2), " depths)")

"""
    Correction

The solution of the linearized equations: the corrections `δ` of the variables, the relative changes `change = δ / ψ`
(0 where a variable is not positive) and the new values `ψ`, for which the changes are over-relaxed and limited. All
are matrices (variable, depth), in the order of the variables of [`Linearization`](@ref).
"""
struct Correction{T<:Real}
    δ::Matrix{T}
    change::Matrix{T}
    ψ::Matrix{T}
end

Base.show(io::IO, c::Correction) =
    print(io, "Correction(", size(c.δ, 1), " variables at ", size(c.δ, 2), " depths, largest relative change ",
          maximum(abs, c.change), ")")

# the frequency that goes with the k-th linearized mean intensity where BRTE compares intensities: TLUSTY takes the
# k-th frequency of the whole grid instead of that of the point
pick(::Corrected, ν, points) = ν[points]
pick(::Tlusty208, ν, points) = ν[eachindex(points)]

# The derivative of the radiative force through the density in the hydrostatic equilibrium at the surface. BHE never
# sets the switches GN and GP of its density columns, so that TLUSTY, built to keep local variables, leaves the term
# out.
keep(::Corrected, x) = x
keep(::Tlusty208, x) = zero(x)

# add to row k of the block X of depth d the derivatives with respect to the quantities at depth j: a times those of
# the extinction and e times those of the emissivity and the electron scattering, and r, the derivative of the density
# through the particle numbers
function couple!(X, k, d, j, a, e, r, p)
    for x in axes(p.dχ, 1)
        scattering = x == ELECTRON_ROW ? p.σₑ[k] * p.J[k, j] : 0.0
        X[k, p.nf+1+x, d] = a * p.dχ[x, j, k] + e * (p.dη[x, j, k] + scattering)
    end
    X[k, p.nf+1, d] = -r
    X[k, p.nf+1+ELECTRON_ROW, d] += r
    nothing
end

# the transfer equation of the k-th linearized frequency, row k at every depth (BRTE)
function transfer!(M::BlockTridiagonal, b, k, p)
    m, ρ, wmm, T = p.m, p.ρ, p.wmm, p.T
    nd = length(m)
    ν = p.ν[k]
    J, fK = view(p.J, k, :), view(p.fK, k, :)
    χ, η, σ = view(p.χ, k, :), view(p.η, k, :), view(p.σ, k, :)
    ω(d) = χ[d] / ρ[d]
    source(d) = (η[d] + σ[d] * J[d]) / χ[d]

    # the surface
    Δτ = (ω(1) + ω(2)) * (m[2] - m[1]) / 2
    α = (fK[1] * J[1] - fK[2] * J[2]) / Δτ
    S = source(1)
    β = Δτ / 2 * (J[1] - S)
    x = (α - β) / (ω(1) + ω(2))
    b2 = (Δτ / 2 + p.q₀[k]) / χ[1]
    b1, c1 = x / ρ[1], x / ρ[2]
    couple!(M.B, k, 1, 1, b1 - b2 * S, b2, ω(1) * wmm[1] * b1, p)
    couple!(M.C, k, 1, 2, c1, 0.0, ω(2) * wmm[2] * c1, p)
    M.B[k, k, 1] = -fK[1] / Δτ - p.fH[k] - Δτ / 2 * (1 - σ[1] / χ[1]) + p.q₀[k] * σ[1] / χ[1]
    M.C[k, k, 1] = fK[2] / Δτ
    b[k, 1] = α + β + p.fH[k] * J[1] - S * p.q₀[k]

    for d in 2:nd-1
        ω₋, ω₀, ω₊ = ω(d - 1), ω(d), ω(d + 1)
        Δτ₋ = (ω₀ + ω₋) * (m[d] - m[d-1]) / 2
        Δτ₊ = (ω₀ + ω₊) * (m[d+1] - m[d]) / 2
        Δτ = (Δτ₊ + Δτ₋) / 2
        α = (fK[d] * J[d] - fK[d+1] * J[d+1]) / Δτ₊ / Δτ
        γ = (fK[d] * J[d] - fK[d-1] * J[d-1]) / Δτ₋ / Δτ
        β = α + γ
        x = β / 2 / Δτ
        a1 = (γ + x * Δτ₋) / (ω₀ + ω₋)
        c1 = (α + x * Δτ₊) / (ω₀ + ω₊)
        b1 = (a1 + c1) / ρ[d]
        a1 /= ρ[d-1]
        c1 /= ρ[d+1]
        S = source(d)
        b2 = 1 / χ[d]
        couple!(M.A, k, d, d - 1, a1, 0.0, ω₋ * wmm[d-1] * a1, p)
        couple!(M.B, k, d, d, b1 - b2 * S, b2, ω₀ * wmm[d] * b1, p)
        couple!(M.C, k, d, d + 1, c1, 0.0, ω₊ * wmm[d+1] * c1, p)
        M.A[k, k, d] = fK[d-1] / Δτ₋ / Δτ
        M.B[k, k, d] = -fK[d] / Δτ * (1 / Δτ₊ + 1 / Δτ₋) - (1 - σ[d] / χ[d])
        M.C[k, k, d] = fK[d+1] / Δτ₊ / Δτ
        b[k, d] = β + J[d] - S
    end

    # the lower boundary, with the diffusion approximation for the incoming radiation
    ω₋, ω₀ = ω(nd - 1), ω(nd)
    Δτ = (ω₀ + ω₋) * (m[nd] - m[nd-1]) / 2
    γ = (fK[nd] * J[nd] - fK[nd-1] * J[nd-1]) / Δτ
    S = source(nd)
    β = Δτ / 2 * (J[nd] - S)
    b2 = Δτ / 2 / χ[nd]
    B, B₋ = planck(ν, T[nd]), planck(ν, T[nd-1])
    third = (B - B₋) / Δτ / 3
    c1 = (γ - β) / (ω₀ + ω₋) - third / (ω₀ + ω₋)
    γ -= third
    a1, b1 = c1 / ρ[nd-1], c1 / ρ[nd]
    couple!(M.A, k, nd, nd - 1, a1, 0.0, ω₋ * wmm[nd-1] * a1, p)
    couple!(M.B, k, nd, nd, b1 - b2 * S, b2, ω₀ * wmm[nd] * b1, p)
    T_column = p.nf + 1 + TEMPERATURE_ROW
    M.A[k, T_column, nd] -= differentiate(planck, ν, T[nd-1]) / Δτ / 3
    M.B[k, T_column, nd] += (1 / 2 + 1 / Δτ / 3) * differentiate(planck, ν, T[nd])
    M.A[k, k, nd] = fK[nd-1] / Δτ
    M.B[k, k, nd] = -fK[nd] / Δτ - Δτ / 2 * (1 - σ[nd] / χ[nd]) - p.fHlower[k]
    b[k, nd] = γ + β - B / 2 + p.fHlower[k] * J[nd]
    nothing
end

# the hydrostatic equilibrium, the row of the particle density (BHE)
function press!(M::BlockTridiagonal, b, p, e::Equilibrium, grav)
    K = constants()
    m, ρ, T, N, wmm = p.m, p.ρ, p.T, p.N, p.wmm
    nd, nf = length(m), p.nf
    row = nf + 1
    H = e.hydrostatic
    temp, elec = row + TEMPERATURE_ROW, row + ELECTRON_ROW      # the columns of T and nₑ

    # the surface: the weight of the first cell against the gas pressure and the radiative force
    x1 = K.PCK / ρ[1]
    force = H.value[1]
    dforce = H.B[:, 1]
    for k in 1:nf
        flux = p.w[k] * p.fH[k] * p.J[k, 1]
        force += flux * p.χ[k, 1]
        for x in axes(p.dχ, 1)
            dforce[x] += flux * p.dχ[x, 1, k]
        end
        M.B[row, k, 1] = x1 * p.w[k] * p.fH[k] * p.χ[k, 1]
    end
    rtn = keep(behaviour(), x1 * wmm[1] / ρ[1] * force)
    for x in axes(p.dχ, 1)
        M.B[row, row+x, 1] = x1 * dforce[x]
    end
    M.B[row, row, 1] = K.BOLTZMANN * T[1] / m[1] - rtn
    M.B[row, temp, 1] += K.BOLTZMANN * N[1] / m[1]
    M.B[row, elec, 1] += rtn
    b[row, 1] = grav - K.BOLTZMANN * T[1] * N[1] / m[1] - x1 * force

    for d in 2:nd
        force = H.value[d]
        for k in 1:nf
            force += (p.fK[k, d] * p.J[k, d] - p.fK[k, d-1] * p.J[k, d-1]) * p.w[k]
            M.A[row, k, d] = -K.PCK * p.w[k] * p.fK[k, d-1]
            M.B[row, k, d] = K.PCK * p.w[k] * p.fK[k, d]
        end
        for x in axes(p.dχ, 1)
            M.A[row, row+x, d] = K.PCK * H.A[x, d]
            M.B[row, row+x, d] = K.PCK * H.B[x, d]
        end
        M.A[row, row, d] = -K.BOLTZMANN * T[d-1]
        M.B[row, row, d] = K.BOLTZMANN * T[d]
        M.A[row, temp, d] -= K.BOLTZMANN * N[d-1]
        M.B[row, temp, d] += K.BOLTZMANN * N[d]
        b[row, d] = grav * (m[d] - m[d-1]) - K.BOLTZMANN * (T[d] * N[d] - T[d-1] * N[d-1]) - K.PCK * force
    end
    nothing
end

# the radiative equilibrium, the row of the temperature, in its integral and differential forms (BRE)
function heat!(M::BlockTridiagonal, b, p, e::Equilibrium, teff)
    K = constants()
    m, ρ, wmm = p.m, p.ρ, p.wmm
    nd, nf = length(m), p.nf
    number = nf + 1
    row = number + TEMPERATURE_ROW
    elec = number + ELECTRON_ROW
    I, D = e.integral, e.differential
    xs = axes(p.dχ, 1)

    for d in 1:nd
        reint, redif = e.reint[d], e.redif[d]
        b[row, d] = reint * I.value[d] - redif * D.value[d]
        if reint > 0
            for x in xs
                M.B[row, number+x, d] += reint * I.B[x, d]
            end
            for k in 1:nf
                w = p.w[k]
                J = p.J[k, d]
                for x in xs
                    dχₐ = p.dχ[x, d, k] - (x == ELECTRON_ROW ? p.σₑ[k] : 0.0)   # without the electron scattering
                    M.B[row, number+x, d] += (dχₐ * J - p.dη[x, d, k]) * w * reint
                end
                heat = p.χ[k, d] - p.σ[k, d]
                M.B[row, k, d] = w * heat * reint
                b[row, d] -= (heat * J - p.η[k, d]) * w * reint
            end
        end
        redif > 0 || continue
        b[row, d] += K.SIG4P * teff^4 * redif
        if d == 1
            for k in 1:nf
                wf = p.w[k] * p.fH[k] * redif
                M.B[row, k, 1] += wf
                b[row, 1] -= wf * p.J[k, 1]
            end
            for x in xs
                M.B[row, number+x, 1] += redif * D.B[x, 1]
            end
            M.B[row, number, 1] += redif * e.density[1, 1]
            continue
        end
        for x in xs
            M.A[row, number+x, d] += redif * D.A[x, d]
            M.B[row, number+x, d] += redif * D.B[x, d]
        end
        for k in 1:nf
            w = p.w[k]
            ω₋, ω₀ = p.χ[k, d-1] / ρ[d-1], p.χ[k, d] / ρ[d]
            Δτ = (ω₀ + ω₋) * (m[d] - m[d-1]) / 2
            flux = (p.fK[k, d] * p.J[k, d] - p.fK[k, d-1] * p.J[k, d-1]) / Δτ
            a1 = flux / (ω₀ + ω₋)
            a3, b3 = a1 / ρ[d-1] * w, a1 / ρ[d] * w
            M.A[row, k, d] = -w * p.fK[k, d-1] / Δτ * redif
            M.B[row, k, d] += w * p.fK[k, d] / Δτ * redif
            for (X, j, c, r) in ((M.A, d - 1, a3, ω₋ * wmm[d-1] * a3), (M.B, d, b3, ω₀ * wmm[d] * b3))
                for x in xs
                    X[row, number+x, d] -= c * p.dχ[x, j, k] * redif
                end
                X[row, number, d] += r * redif
                X[row, elec, d] -= r * redif
            end
            b[row, d] -= w * flux * redif
        end
        # the derivatives that come from the density
        M.A[row, number, d] += e.density[2, d] * redif
        M.B[row, number, d] += e.density[1, d] * redif
        M.A[row, elec, d] -= e.density[2, d] * redif
        M.B[row, elec, d] -= e.density[1, d] * redif
    end
    nothing
end

# whether a level is left out of the charge conservation: none in LTE
excluded(::Nothing, n::Integer, d::Integer) = false

# The charge conservation and the level populations at depth d (BPOP). The row of the charge is that of the electron
# density, the row of each linearized level or level group that of its population. `kinetics` holds the sums of the rate
# equations of a non-LTE model and is `nothing` in LTE.
function constrain!(M::BlockTridiagonal, b, d, p, atoms::Atoms, abund::Abundances, levels, kinetics; bergfc::Real,
                    hcollisions::Integer, popzero::Real, removed)
    T, ne, heavy = p.T[d], p.ne[d], p.ρ[d] / p.wmm[d]
    pop = view(p.popul, :, d)
    number = p.nf + 1
    charge_row = number + ELECTRON_ROW
    temp = number + TEMPERATURE_ROW

    _, wnhint = weigh(atoms, ne, T; bergfc)
    _, usum, _, dusumdT, dusumdne = balance(atoms, ne, T, wnhint)
    R = relate(atoms, levels, T, ne, pop)

    weight = float.(charge(atoms))                  # charge of each level and of the upper levels it stands for
    members = ones(length(atoms.levels))            # atoms of each level, with those of its upper levels
    for (k, ion) in enumerate(atoms.ions)
        n = ion.nnext
        members[n] += ne * usum[k]
        weight[n] += (ion.iz - 1) * ne * usum[k]
        excluded(kinetics, n, d) && continue
        M.B[charge_row, temp, d] += (ion.iz - 1) * ne * dusumdT[k] * pop[n]
        M.B[charge_row, charge_row, d] += (ion.iz - 1) * (ne * dusumdne[k] + usum[k]) * pop[n]
    end

    # the charge conservation, with the charge of the elements that have no explicit levels
    qq = first(ionize(abund, d, T, ne; explicit = false)) * abund.abundance[abund.reference, d] / abund.ytot[d]
    total = 0.0
    for n in eachindex(pop)
        excluded(kinetics, n, d) && continue
        total += weight[n] * pop[n]
        for x in axes(R, 1)
            M.B[charge_row, number+x, d] += weight[n] * R[x, FIXED_ROWS+n]
        end
    end
    M.B[charge_row, charge_row, d] -= qq + 1
    M.B[charge_row, number, d] = qq
    b[charge_row, d] = ne - qq * heavy - total

    c = (; atoms, abund, levels, R, members, usum, dusumdT, dusumdne)
    equilibrate!(M, b, d, p, c, kinetics; bergfc, hcollisions, popzero, removed)
end

# the conservation of the atoms of the element with the ions `chain`, in row `row`, where `held` are the populations
# that count
function conserve!(M::BlockTridiagonal, b, d, row, p, c, chain, held)
    (; atoms, abund, R, members, usum, dusumdT, dusumdne) = c
    ne = p.ne[d]
    number = p.nf + 1
    charge_row = number + ELECTRON_ROW
    temp = number + TEMPERATURE_ROW
    atom = first(chain).atom
    share = abund.abundance[atom, d] / abund.ytot[d]
    atoms_held = 0.0
    for i in first(chain).nfirst:last(chain).nnext
        atoms_held += members[i] * held[i]
        for x in axes(R, 1)
            M.B[row, number+x, d] += members[i] * R[x, FIXED_ROWS+i]
        end
    end
    for (k, ion) in enumerate(atoms.ions)
        ion.atom == atom || continue
        M.B[row, temp, d] += p.popul[ion.nnext, d] * ne * dusumdT[k]
        M.B[row, charge_row, d] += p.popul[ion.nnext, d] * (usum[k] + ne * dusumdne[k])
    end
    M.B[row, charge_row, d] += share
    M.B[row, number, d] -= share
    b[row, d] = p.ρ[d] / p.wmm[d] * share - atoms_held
    nothing
end

# the populations of the levels in LTE
function equilibrate!(M::BlockTridiagonal, b, d, p, c, ::Nothing; kw...)
    (; atoms, levels) = c
    T, ne = p.T[d], p.ne[d]
    pop = view(p.popul, :, d)
    number = p.nf + 1
    charge_row = number + ELECTRON_ROW
    temp = number + TEMPERATURE_ROW
    first_level = number + FIXED_ROWS
    column = Dict(n => first_level + i for (i, n) in enumerate(levels))

    elements = group(atoms)
    refs = sort!([refer(chain, pop) for chain in elements])
    Rref = relate(atoms, refs, T, ne, pop)          # how every level follows the reference level of its atom
    for chain in elements
        span = first(chain).nfirst:last(chain).nnext
        ref = refer(chain, pop)
        for n in span
            haskey(column, n) || continue
            row = column[n]
            if pop[n] == 0
                M.B[row, row, d] = 1
            elseif n != ref
                i = findfirst(==(ref), refs)
                M.B[row, row, d] = 1
                M.B[row, column[ref], d] = -Rref[FIXED_ROWS+i, FIXED_ROWS+n]
                M.B[row, temp, d] = -Rref[TEMPERATURE_ROW, FIXED_ROWS+n]
                M.B[row, charge_row, d] = -Rref[ELECTRON_ROW, FIXED_ROWS+n]
            else
                conserve!(M, b, d, row, p, c, chain, pop)
            end
        end
    end
    nothing
end

# the charge of the ion of each explicit level
function charge(atoms::Atoms)
    q = zeros(Int, length(atoms.levels))
    for ion in atoms.ions
        q[ion.nfirst:ion.nlast] .= ion.iz - 1
        q[ion.nnext] = ion.iz
    end
    q
end

# replace the transfer equation by δJ = 0 where the mean intensity is negligible at its depth
function silence!(M::BlockTridiagonal, b, p, ν, radzero)
    for d in axes(b, 2)
        peak = maximum((ν[k] * p.J[k, d] for k in 1:p.nf); init = 0.0)
        for k in 1:p.nf
            ν[k] * p.J[k, d] < radzero * peak || continue
            M.A[k, :, d] .= 0
            M.B[k, :, d] .= 0
            M.C[k, :, d] .= 0
            M.B[k, k, d] = 1
            b[k, d] = 0
        end
    end
    nothing
end

"""
    linearize(Feautrier(), spec, atoms, abund, model, freq) -> Linearization

The linearized equations of the `model`: the transfer equation at the linearized frequencies, the hydrostatic and
radiative equilibrium, the charge conservation and the level populations (subroutines `MATGEN`, `BRTE`, `BHE`, `BRE`
and `BPOP` of TLUSTY in its first iteration), with the rate equations of the level groups for a non-LTE `spec`, so far
without the radiative rates of lines. [`solve`](@ref) gives the corrections of the model.

The keywords are those of [`integrate`](@ref), `radzero` (a mean intensity below this fraction of the largest
ν Jν at its depth is left unchanged), `ξ`, the microturbulent velocity, which must be zero, and for the rate equations
`hcollisions`, `popzero` (a level group below this fraction of the atoms of its element is left unchanged) and
`removed` (the levels emptied at every depth: a group of only such levels is zero and takes no correction).
Convection is not included. With the behaviour [`Tlusty208`](@ref) the test of `radzero` uses the frequencies that
TLUSTY takes for it.
"""
function linearize(method::Feautrier, spec::Spec, atoms::Atoms, abund::Abundances, model::Model, freq::Frequencies;
                   radzero::Real = 1e-20, ξ::Real = 0.0, bergfc::Real = 1.0, hcollisions::Integer = 0,
                   popzero::Real = 1e-20, removed::Union{Nothing,AbstractVector{Bool}} = nothing, kw...)
    ξ == 0 || throw(ArgumentError("microturbulence is not implemented in the linearized equations"))
    spec.lte || all(t -> !isline(t) || t.mode == 0, atoms.transitions) ||
        throw(ArgumentError("the linearized equations of lines that are not in detailed balance are not implemented yet"))
    o, e = prepare(method, spec, atoms, abund, model, freq; bergfc, kw...)
    levels, points, radiation = e.levels, e.points, e.radiation
    nf, nd = length(points), length(model.dm)
    wmm = abund.wmm[1:nd]
    N = model.dens ./ wmm .+ model.elec
    p = (; nf, m = model.dm, T = model.temp, ρ = model.dens, ne = model.elec, popul = model.popul, wmm, N,
         ν = freq.ν[points], w = freq.w[points], J = radiation.J[points, :], fK = radiation.fK[points, :],
         fH = radiation.fH[points], fHlower = radiation.fHlower[points], q₀ = radiation.q₀[points],
         χ = o.χ[points, :], η = o.η[points, :], σ = o.σ[points, :], dχ = o.dχ[:, :, points],
         dη = o.dη[:, :, points], σₑ = o.σₑ[points])

    n = nf + 1 + FIXED_ROWS + length(levels)
    M, b = BlockTridiagonal(n, nd), zeros(n, nd)
    for k in 1:nf
        transfer!(M, b, k, p)
    end
    silence!(M, b, p, pick(behaviour(), freq.ν, points), radzero)
    press!(M, b, p, e, weigh(spec.object))
    heat!(M, b, p, e, spec.object.teff)
    for d in 1:nd
        constrain!(M, b, d, p, atoms, abund, levels, e.kinetics; bergfc, hcollisions, popzero, removed)
    end

    ψ = vcat(p.J, N', model.temp', model.elec', gather(model.popul, levels))
    spec.lte || vanish!(ψ, levels, removed, nf + 1 + FIXED_ROWS)
    Linearization(M, b, ψ, e)
end

# the population of each linearized level or level group at each depth
gather(popul::AbstractMatrix, levels::AbstractVector{<:Integer}) = popul[levels, :]
gather(popul::AbstractMatrix, groups::AbstractVector{<:AbstractVector}) =
    [sum(n -> popul[n, d], groups[k]) for k in eachindex(groups), d in axes(popul, 2)]

# a group all of whose levels are emptied has no variable: it is zero and takes no correction
vanish!(ψ, groups, ::Nothing, offset::Integer) = ψ
function vanish!(ψ, groups, removed::AbstractVector{Bool}, offset::Integer)
    for (k, members) in enumerate(groups)
        all(view(removed, members)) && (ψ[offset+k, :] .= 0)
    end
    ψ
end

# the matrix whose columns are multiplied by the values of their variables, so that the unknowns are relative changes
function rescale(M::BlockTridiagonal, ψ::AbstractMatrix)
    scale = map(v -> v > 0 ? v : one(v), ψ)
    A, B, C = copy(M.A), copy(M.B), copy(M.C)
    nd = size(ψ, 2)
    for d in 1:nd
        d > 1 && (A[:, :, d] .*= view(scale, :, d - 1)')
        B[:, :, d] .*= view(scale, :, d)'
        d < nd && (C[:, :, d] .*= view(scale, :, d + 1)')
    end
    BlockTridiagonal(A, B, C), scale
end

# the relative change c, limited to factors of the variable between 1 / limit and limit
bound(c, limit) = clamp(c, 1 / limit - 1, limit - 1)

"""
    solve(linearization; overrelax = 1.0, limitglobal = 10.0, limittemp = 1.25, limitdensity = 10.0) -> Correction

Solve the linearized equations and correct the variables (subroutine `SOLVE`). The relative changes of the level
populations are multiplied by `overrelax`. No variable changes by more than a factor `limitglobal`, the temperature by
no more than `limittemp` and the particle and electron densities by no more than `limitdensity`.
"""
function solve(l::Linearization; overrelax::Real = 1.0, limitglobal::Real = 10.0, limittemp::Real = 1.25,
               limitdensity::Real = 10.0)
    M, scale = rescale(l.matrix, l.ψ)
    δ = scale .* (M \ l.rhs)
    change = map((δ, ψ) -> ψ > 0 ? δ / ψ : zero(δ), δ, l.ψ)
    number = length(l.equilibrium.points) + 1
    ψ = similar(l.ψ)
    for d in axes(ψ, 2), x in axes(ψ, 1)
        c = x > number + ELECTRON_ROW ? overrelax * change[x, d] : change[x, d]
        limit = x == number + TEMPERATURE_ROW ? limittemp :
                x == number || x == number + ELECTRON_ROW ? limitdensity : limitglobal
        ψ[x, d] = l.ψ[x, d] * (1 + bound(bound(c, limitglobal), limit))
    end
    Correction(δ, change, ψ)
end
