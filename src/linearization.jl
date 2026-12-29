# The linearized equations of a model and their solution: the blocks of the transfer equation at the linearized
# frequencies (BRTE), of the hydrostatic and radiative equilibrium (BHE, BRE) and of the charge conservation and the
# level populations (BPOP; the rate equations of non-LTE are in kinetics.jl), and the correction of the variables
# (SOLVE). A disk has its own hydrostatic equilibrium (BHED), in which the height above the central plane is a variable
# too, and releases energy by viscosity (VISINI). Convection (MATCON) is not included.
#
# The variables at each depth are the mean intensities at the linearized frequencies, the total particle density, the
# temperature, the electron density, the populations of the linearized levels (of the level groups in non-LTE) and, for
# a disk, the height; TLUSTY has the height before the populations. A row of a derivative matrix of `Gradient`
# (temperature, electron density, levels) is thus the variable that many places after the particle density.

"""
    Linearization

The linearized equations `matrix * δ = rhs` of a model ([`BlockTridiagonal`](@ref); a column of `δ` and `rhs` for each
depth) at the values `ψ` of the variables. The variables at each depth are, in this order, the mean intensity at each
linearized frequency of `equilibrium.points`, the total particle density, the temperature, the electron density and
the population of each level or level group of `equilibrium.levels`. The equations are the transfer equation at each
linearized frequency, the hydrostatic equilibrium, the radiative equilibrium, the charge conservation and, for each
population, in LTE the Saha-Boltzmann relation of the level to the reference level of its atom and in non-LTE the rate
equation of the group. The conservation of the atoms replaces the equation of the reference level of each element.
For a [`Disk`](@ref) the last variable is the height above the central plane, and the last equation its relation to the
density, dz = -dm / ρ with z = 0 at the central plane. `equilibrium` is the [`Equilibrium`](@ref) of the model.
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

const SQRT_PI_HALF = 8.86226925e-1              # √π / 2, the value that BHED uses
const DIFFERENCE_STEP = 1.01                     # factor of the argument of the numerical derivative of `overlie`

# the frequency that goes with the k-th linearized mean intensity where BRTE compares intensities: TLUSTY takes the
# k-th frequency of the whole grid instead of that of the point
pick(::Corrected, ν, points) = ν[points]
pick(::Tlusty, ν, points) = ν[eachindex(points)]

# A derivative that TLUSTY, built to keep local variables, leaves out because a variable that it needs has no value
# yet: BHE and BHED never set the switches GN and GP of their density columns (the radiative force at the surface, and
# the turbulent pressure in the hydrostatic equilibrium, the densities in the height equation of a disk), BHED sets
# the place NZD of the height only after its surface row,
# which therefore lacks that column in the first iteration, and RHSGEN, which computes the right-hand side of an iteration
# that reuses a matrix, never sets the height of the radiative force at the surface of a disk.
keep(::Behaviour, x) = x
keep(::Tlusty208, x) = zero(x)

# The column mass that decides which law of the viscosity holds for the fraction of the energy released above the point
# `mid` halfway to the point `m`: VISINI takes the law of the point.
decide(::Behaviour, m, mid) = mid
decide(::Tlusty208, m, mid) = m

# 3.02 counts twice how the radiative force at the surface changes with the density there
amplify(::Behaviour, x) = x
amplify(::Tlusty302, x) = 2x

# The derivative of the column of `overlie` where the surface is at or below the height of the radiative force: BHED takes
# the value of the function there in place of its derivative, which is -1.
incline(::Behaviour, F) = -one(F)
incline(::Tlusty208, F) = F

# The depth down to which the heights of `elevate` are replaced, given those at which they fail to increase, from the
# central plane up: the first of these. PZEVLD goes on to the last depth before the next one, and to the surface if
# there is none.
divert(::Corrected, failures) = isempty(failures) ? 0 : first(failures)
function divert(::Tlusty, failures)
    isempty(failures) && return 0
    length(failures) == 1 ? 1 : failures[2] + 1
end

# What viscosity does at each depth of a model: the fraction `θ` of the flux that is released above the point halfway to
# the depth above, the energy released per volume (`TVISC`) and its derivative with respect to the number of heavy
# particles (`DTVISR`) (VISINI). A stellar atmosphere releases none.
function dissipate(::Star, model::Model, wmm::AbstractVector; kw...)
    nd = length(model.dm)
    (; θ = zeros(nd), heating = zeros(nd), slope = zeros(nd))
end

function dissipate(disk::Disk, model::Model, wmm::AbstractVector; kw...)
    a = accrete(disk; kw...)
    m = model.dm
    total = m[end]
    flux = constants().SIG4P * a.teff^4 / total                  # released per unit column mass
    upper(x) = x <= a.dmvisc * total
    θ = map(eachindex(m)) do d
        mid = d == 1 ? m[1] : (m[d] + m[d-1]) / 2
        first(dissipate(a, mid / total, upper(decide(behaviour(), m[d], mid))))
    end
    slope = [flux * last(dissipate(a, m[d] / total, upper(m[d]))) * wmm[d] for d in eachindex(m)]
    (; θ, heating = slope ./ wmm .* model.dens, slope)
end

# The variables of the heights above the central plane at the start of an iteration, a row for a disk and none for a
# stellar atmosphere. In its first `zsymmetry` iterations TLUSTY takes the heights of a disk from the pressure gradient
# of the model, dP/dm = Q z (PZEVLD), and afterwards from the density, dz = -dm / ρ.
elevate(::Star, model::Model, e, g, J, fK, wmm::AbstractVector; kw...) = zeros(0, length(model.dm))

function elevate(disk::Disk, model::Model, e, g, J, fK, wmm::AbstractVector; iteration::Integer, zsymmetry::Integer,
                 hydrocorr::Bool)
    !hydrocorr || throw(ArgumentError("corrections of the heights or densities (hydrocorr = true) are not implemented"))
    K = constants()
    m, ρ = model.dm, model.dens
    nd = length(m)
    z = zeros(1, nd)
    if iteration > zsymmetry
        for d in nd-1:-1:1
            z[d] = z[d+1] + (m[d+1] - m[d]) / 2 * (1 / ρ[d+1] + 1 / ρ[d])
        end
        return z
    end

    P = [(ρ[d] / wmm[d] + model.elec[d]) * K.BOLTZMANN * model.temp[d] for d in 1:nd]        # gas pressure
    # the heights halfway between the points, from the gradient of the gas and the radiation pressure
    half = zeros(nd)
    for d in 2:nd
        force = e.hydrostatic.value[d]
        for k in axes(g, 1)
            force += g[k, d] * (fK[k, d] * J[k, d] - fK[k, d-1] * J[k, d-1])
        end
        half[d] = (P[d] - P[d-1] + spell(behaviour(), K.PCK) * force) / (m[d] - m[d-1]) / weigh(disk)
    end
    # the heights at the points whose means with those above and below are these, from the central plane up
    for d in nd-1:-1:1
        z[d] = 2 * half[d+1] - z[d+1]
    end
    # where these do not increase upwards, the means of the neighbouring halfway heights take their place
    top = divert(behaviour(), [d for d in nd-1:-1:1 if z[d] <= z[d+1]])
    for d in 1:top
        z[d] = d == 1 ? half[2] : (half[d] + half[d+1]) / 2
    end
    z
end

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
    # q₀ changes with the opacity, through the optical depth above the first point (UU0)
    b1, c1 = (x + overlying(p.boundary, p.u₀[k], m[1]) * S) / ρ[1], x / ρ[2]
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

    terminate!(p.boundary, M, b, k, p)
end

# the lower boundary of a stellar atmosphere, with the diffusion approximation for the incoming radiation
function terminate!(::Semiinfinite, M::BlockTridiagonal, b, k, p)
    m, ρ, wmm, T = p.m, p.ρ, p.wmm, p.T
    nd = length(m)
    ν = p.ν[k]
    J, fK = view(p.J, k, :), view(p.fK, k, :)
    χ, η, σ = view(p.χ, k, :), view(p.η, k, :), view(p.σ, k, :)
    ω(d) = χ[d] / ρ[d]
    source(d) = (η[d] + σ[d] * J[d]) / χ[d]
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

# the central plane of a disk, through which no flux passes
function terminate!(::Midplane, M::BlockTridiagonal, b, k, p)
    m, ρ, wmm = p.m, p.ρ, p.wmm
    nd = length(m)
    J, fK = view(p.J, k, :), view(p.fK, k, :)
    χ, η, σ = view(p.χ, k, :), view(p.η, k, :), view(p.σ, k, :)
    ω₋, ω₀ = χ[nd-1] / ρ[nd-1], χ[nd] / ρ[nd]
    Δτ = (ω₀ + ω₋) * (m[nd] - m[nd-1]) / 2
    γ = (fK[nd] * J[nd] - fK[nd-1] * J[nd-1]) / Δτ
    S = (η[nd] + σ[nd] * J[nd]) / χ[nd]
    β = Δτ / 2 * (J[nd] - S)
    b2 = Δτ / 2 / χ[nd]
    c1 = (γ - β) / (ω₀ + ω₋)
    a1, b1 = c1 / ρ[nd-1], c1 / ρ[nd]
    couple!(M.A, k, nd, nd - 1, a1, 0.0, ω₋ * wmm[nd-1] * a1, p)
    couple!(M.B, k, nd, nd, b1 - b2 * S, b2, ω₀ * wmm[nd] * b1, p)
    M.A[k, k, nd] = fK[nd-1] / Δτ
    M.B[k, k, nd] = -fK[nd] / Δτ - Δτ / 2 * (1 - σ[nd] / χ[nd])
    b[k, nd] = γ + β
    nothing
end

# the radiative force on the matter at the surface, of the frequencies of the sums and of the linearized ones, and its
# derivatives
function drive(p, e::Equilibrium)
    force = e.hydrostatic.value[1]
    dforce = e.hydrostatic.B[:, 1]
    for k in 1:p.nf
        flux = p.g[k, 1] * p.fH[k] * p.J[k, 1]
        force += flux * p.χ[k, 1]
        for x in axes(p.dχ, 1)
            dforce[x] += flux * p.dχ[x, 1, k]
        end
    end
    force, dforce
end

# the hydrostatic equilibrium between the depths d - 1 and d, where the gravity is `grav`
function weigh!(M::BlockTridiagonal, b, d, p, e::Equilibrium, grav)
    K = constants()
    m, T, N = p.m, p.T, p.N
    row = p.nf + 1
    temp = row + TEMPERATURE_ROW
    H = e.hydrostatic
    force = H.value[d]
    for k in 1:p.nf
        force += (p.fK[k, d] * p.J[k, d] - p.fK[k, d-1] * p.J[k, d-1]) * p.g[k, d]
        M.A[row, k, d] = -K.PCK * p.g[k, d] * p.fK[k, d-1]
        M.B[row, k, d] = K.PCK * p.g[k, d] * p.fK[k, d]
    end
    for x in axes(p.dχ, 1)
        M.A[row, row+x, d] = K.PCK * H.A[x, d]
        M.B[row, row+x, d] = K.PCK * H.B[x, d]
    end
    M.A[row, row, d] = -K.BOLTZMANN * T[d-1]
    M.B[row, row, d] = K.BOLTZMANN * T[d]
    M.A[row, temp, d] -= K.BOLTZMANN * N[d-1]
    M.B[row, temp, d] += K.BOLTZMANN * N[d]
    # the turbulent pressure ρ vturb² / 2, where ρ = wmm (N - nₑ)
    turb = p.vturb^2 / 2
    slope = keep(behaviour(), turb)                             # its derivative
    elec = row + ELECTRON_ROW
    M.A[row, row, d] -= slope * p.wmm[d-1]
    M.B[row, row, d] += slope * p.wmm[d]
    M.A[row, elec, d] += slope * p.wmm[d-1]
    M.B[row, elec, d] -= slope * p.wmm[d]
    b[row, d] = grav * (m[d] - m[d-1]) - K.BOLTZMANN * (T[d] * N[d] - T[d-1] * N[d-1]) - K.PCK * force -
                turb * (p.ρ[d] - p.ρ[d-1])
    nothing
end

# the hydrostatic equilibrium, the row of the particle density, of a stellar atmosphere (BHE)
function press!(M::BlockTridiagonal, b, p, e::Equilibrium, star::Star)
    K = constants()
    m, ρ, T, N, wmm = p.m, p.ρ, p.T, p.N, p.wmm
    nd = length(m)
    row = p.nf + 1
    temp, elec = row + TEMPERATURE_ROW, row + ELECTRON_ROW      # the columns of T and nₑ
    grav = weigh(star)

    # the surface: the weight of the first cell against the gas pressure and the radiative force
    x1 = K.PCK / ρ[1]
    turb = p.vturb^2 / 2                                        # the turbulent pressure per unit density
    force, dforce = drive(p, e)
    for k in 1:p.nf
        M.B[row, k, 1] = x1 * p.g[k, 1] * p.fH[k] * p.χ[k, 1]
    end
    rtn = amplify(behaviour(), keep(behaviour(), x1 * wmm[1] / ρ[1] * force))
    for x in axes(p.dχ, 1)
        M.B[row, row+x, 1] = x1 * dforce[x]
    end
    drag = rtn - keep(behaviour(), turb * wmm[1] / m[1])        # the turbulent pressure grows with the density
    M.B[row, row, 1] = K.BOLTZMANN * T[1] / m[1] - drag
    M.B[row, temp, 1] += K.BOLTZMANN * N[1] / m[1]
    M.B[row, elec, 1] += drag
    b[row, 1] = grav - K.BOLTZMANN * T[1] * N[1] / m[1] - x1 * force - turb * ρ[1] / m[1]

    for d in 2:nd
        weigh!(M, b, d, p, e, grav)
    end
    nothing
end

# the column mass, in units of ρ times the scale height, above a surface x scale heights over the height of the
# radiative force, and its derivative with respect to x, by a difference of 1%
function overlie(x::Real)
    column(x) = x < SURFACE_SWITCH ? SQRT_PI_HALF * exp(x * x) * erfc(x) : (1 - 0.5 / x / x) / x / 2
    F, F₊ = column(x), column(x * DIFFERENCE_STEP)
    F, x > 0 ? (F₊ - F) / ((DIFFERENCE_STEP - 1) * x) : incline(behaviour(), F₊)
end

# The hydrostatic equilibrium of a disk, in which the gravity Q z grows with the height z above the central plane (BHED).
# At the surface the first column mass is that of the layer above in equilibrium (Hubeny 1990, eq. 4.19; `ibche = 1`),
# and below it the gravity between two depths is that at the mean of their heights.
function press!(M::BlockTridiagonal, b, p, e::Equilibrium, disk::Disk)
    K = constants()
    m, ρ, T, N, z = p.m, p.ρ, p.T, p.N, p.z
    nd = length(m)
    row, zrow = p.nf + 1, size(b, 1)
    temp = row + TEMPERATURE_ROW
    Q = weigh(disk)

    force, dforce = drive(p, e)
    c = K.PCK / Q
    zrad = c * force / ρ[1]                                     # the height of the radiative force
    p.reused && (zrad = keep(behaviour(), zrad))
    h = sqrt(2 * K.BOLTZMANN * N[1] * T[1] / ρ[1] / Q)          # the scale height of the gas
    F, slope = overlie(max((z[1] - zrad) / h, 0.0))
    column = ρ[1] * h * F
    s = ρ[1] * slope                                            # -∂column/∂zrad
    for k in 1:p.nf
        M.B[row, k, 1] = -c * slope * p.g[k, 1] * p.fH[k] * p.χ[k, 1]
    end
    for x in axes(p.dχ, 1)
        M.B[row, row+x, 1] = -c * slope * dforce[x]
    end
    M.B[row, row, 1] = (column + zrad * s) / N[1]
    M.B[row, temp, 1] += (column - s * z[1] + s * zrad) / 2 / T[1]
    M.B[row, zrow, 1] = p.iteration == 1 ? keep(behaviour(), s) : s
    b[row, 1] = m[1] - column

    for d in 2:nd
        weigh!(M, b, d, p, e, Q * (z[d] + z[d-1]) / 2)
        M.A[row, zrow, d] = M.B[row, zrow, d] = -Q * (m[d] - m[d-1]) / 2
    end
    stack!(M, b, p)
end

# The heights of a disk, the last row: dz = -dm / ρ between two depths, and z = 0 at the central plane
function stack!(M::BlockTridiagonal, b, p)
    m, ρ, wmm, z = p.m, p.ρ, p.wmm, p.z
    nd = length(m)
    number, zrow = p.nf + 1, size(b, 1)
    elec = number + ELECTRON_ROW
    for d in 1:nd
        M.B[zrow, zrow, d] = 1
        d < nd || continue
        half = (m[d+1] - m[d]) / 2
        M.C[zrow, zrow, d] = -1
        for (X, j) in ((M.B, d), (M.C, d + 1))
            r = keep(behaviour(), wmm[j] * half / ρ[j]^2)
            X[zrow, number, d] = r
            X[zrow, elec, d] = -r
        end
        b[zrow, d] = z[d+1] - z[d] + half / ρ[d] + half / ρ[d+1]
    end
    nothing
end

# the radiative equilibrium, the row of the temperature, in its integral and differential forms (BRE)
function heat!(M::BlockTridiagonal, b, p, e::Equilibrium, teff, viscous)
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
        b[row, d] = reint * (I.value[d] - viscous.heating[d]) - redif * D.value[d]
        if reint > 0
            for x in xs
                M.B[row, number+x, d] += reint * I.B[x, d]
            end
            M.B[row, number, d] += reint * viscous.slope[d]
            M.B[row, elec, d] -= reint * viscous.slope[d]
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
        b[row, d] += K.SIG4P * teff^4 * (1 - viscous.θ[d]) * redif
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
        if d == size(M.B, 3)
            M.B[row, number, d] += e.particles[1] * redif
            M.A[row, number, d] += e.particles[2] * redif
        end
    end
    nothing
end

# whether a level is left out of the charge conservation: none in LTE
excluded(::Nothing, n::Integer, d::Integer) = false

# The charge conservation and the level populations at depth d (BPOP). The row of the charge is that of the electron
# density, the row of each linearized level or level group that of its population. `kinetics` holds the sums of the rate
# equations of a non-LTE model and is `nothing` in LTE.
function constrain!(M::BlockTridiagonal, b, d, p, atoms::Atoms, abund::Abundances, levels, kinetics; bergfc::Real,
                    hcollisions::Union{Nothing,Symbol}, popzero::Real, removed)
    T, ne, heavy = p.T[d], p.ne[d], p.ρ[d] / p.wmm[d]
    pop = view(p.popul, :, d)
    number = p.nf + 1
    charge_row = number + ELECTRON_ROW
    temp = number + TEMPERATURE_ROW

    _, wnhint = weigh(atoms, ne, T; bergfc, perturbers = perturb(Structure, atoms, pop))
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
and `BPOP` of TLUSTY), with the rate equations of the level groups for a non-LTE `spec`, and for a disk `BHED` and the
viscous heating of `VISINI`. The lines with points on the grid count in all of these, with the profiles of the model unless `profiles` gives them, as in
[`integrate`](@ref). [`solve`](@ref) gives the corrections of the model.

The keywords are those of [`integrate`](@ref), `radzero` (a mean intensity below this fraction of the largest
ν Jν at its depth is left unchanged), `ξ`, the microturbulent velocity (km/s if below 1000, else cm/s), whose pressure
ρ ξ² / 2 counts in the hydrostatic equilibrium unless `turbpressure = false` or ξ is negative, and for the rate
equations
`hcollisions`, `popzero` (a level group below this fraction of the atoms of its element is left unchanged) and
`removed` (the levels emptied at every depth: a group of only such levels is zero and takes no correction).

For a disk the heights in `ψ` are computed from the model, as TLUSTY does before each iteration (`PZEVLD`): in the
first `zsymmetry` iterations (`iteration` is the number of this one) from the gradient of the gas and radiation
pressure, afterwards from the density.

With `reused` the linearization is that of an iteration that keeps the matrix of an earlier one, so that only its
right-hand sides count.

With `fixmodel = true` the corrections of the total particle density, the temperature and the electron density are zero,
and the model may have molecules, an opacity table and levels in LTE, whose derivatives by these variables are not
implemented. The structure of a disk cannot be held. Levels in LTE follow the Saha equation with the ground level of
the next ion. With [`Tlusty208`](@ref) the transfer equations of an iteration with its own matrix have the Rayleigh
scattering of a table in their scattering but not in their extinction.

Convection is not included. With the behaviour [`Tlusty208`](@ref) the test of `radzero` uses the frequencies that
TLUSTY takes for it.
"""
function linearize(method::Feautrier, spec::Spec, atoms::Atoms, abund::Abundances, model::Model, freq::Frequencies;
                   radzero::Real = 1e-20, ξ::Real = 0.0, turbpressure::Bool = true, bergfc::Real = 1.0,
                   hcollisions::Union{Nothing,Symbol} = nothing, popzero::Real = 1e-20,
                   removed::Union{Nothing,AbstractVector{Bool}} = nothing, iteration::Integer = 1,
                   zsymmetry::Integer = 9, hydrocorr::Bool = false, reused::Bool = false, fixmodel::Bool = false,
                   overlayer::Bool = overlays(behaviour()), kw...)
    hold(spec, atoms, abund, model, freq; fixmodel)
    o, e = prepare(method, spec, atoms, abund, model, freq; ξ, bergfc, zsymmetry, overlayer, reused, kw...)    # ξ: for the profiles too
    levels, points, radiation = e.levels, e.points, e.radiation
    nf, nd = length(points), length(model.dm)
    wmm = abund.wmm[1:nd]
    N = model.dens ./ wmm .+ model.elec
    w, J, fK = freq.w[points], radiation.J[points, :], radiation.fK[points, :]
    g = w .* view(e.counted, points, :)               # the weights of the frequencies in the radiative force
    z = elevate(spec.object, model, e, g, J, fK, wmm; iteration, zsymmetry, hydrocorr)
    p = (; nf, m = model.dm, T = model.temp, ρ = model.dens, ne = model.elec, popul = model.popul, wmm, N,
         vturb = stir(ξ, turbpressure), z = vec(z), iteration, reused, boundary = bound(spec.object; zsymmetry, overlayer),
         ν = freq.ν[points], w, g, J, fK,
         fH = radiation.fH[points], fHlower = radiation.fHlower[points], q₀ = radiation.q₀[points],
         u₀ = radiation.u₀[points],
         χ = o.χ[points, :], η = o.η[points, :], σ = o.σ[points, :], dχ = o.dχ, dη = o.dη, σₑ = o.σₑ[points])

    ψ = vcat(p.J, N', model.temp', model.elec', gather(model.popul, levels), z)
    spec.lte || vanish!(ψ, levels, removed, nf + 1 + FIXED_ROWS)
    n = size(ψ, 1)
    M, b = BlockTridiagonal(n, nd), zeros(n, nd)
    for k in 1:nf
        transfer!(M, b, k, p)
    end
    silence!(M, b, p, pick(behaviour(), freq.ν, points), radzero)
    press!(M, b, p, e, spec.object)
    heat!(M, b, p, e, emit(spec.object), dissipate(spec.object, model, wmm; kw...))
    for d in 1:nd
        constrain!(M, b, d, p, atoms, abund, levels, e.kinetics; bergfc, hcollisions, popzero, removed)
    end

    fixmodel && fix!(M, b, nf)
    Linearization(M, b, ψ, e)
end

# whether complete linearization takes the model: the derivatives of molecules, of an opacity table and of the Saha
# ratios of levels in LTE with respect to the temperature and density are not implemented, so it takes those only with
# the structure held (`fixmodel`)
function hold(spec::Spec, atoms::Atoms, abund::Abundances, model::Model, freq::Frequencies; fixmodel::Bool)
    if fixmodel
        spec.object isa Star || throw(ArgumentError("the structure of a disk cannot be held (fixmodel)"))
        return
    end
    admit(abund, model.temp)
    exclude(freq)
    !spec.lte && any(l -> l.lte, atoms.levels) && throw(ArgumentError(
        "the linearization of levels in LTE is implemented only with the structure held (fixmodel)"))
end

# hold the total particle density, the temperature and the electron density of the variables after the `nf` mean
# intensities: each gets the equation that its correction is zero (IFIXMO)
function fix!(M::BlockTridiagonal, b::AbstractMatrix, nf::Integer)
    for d in axes(b, 2), row in nf + 1 .+ (0:FIXED_ROWS)      # the density, then the fixed rows
        M.A[row, :, d] .= 0
        M.B[row, :, d] .= 0
        M.C[row, :, d] .= 0
        M.B[row, row, d] = 1
        b[row, d] = 0
    end
    M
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
    populations = number .+ FIXED_ROWS .+ eachindex(l.equilibrium.levels)
    ψ = similar(l.ψ)
    for d in axes(ψ, 2), x in axes(ψ, 1)
        c = x in populations ? overrelax * change[x, d] : change[x, d]
        limit = x == number + TEMPERATURE_ROW ? limittemp :
                x == number || x == number + ELECTRON_ROW ? limitdensity : limitglobal
        ψ[x, d] = l.ψ[x, d] * (1 + bound(bound(c, limitglobal), limit))
    end
    Correction(δ, change, ψ)
end
