# The emergent spectrum of a model atmosphere, after Synspec 54: the opacity of the continuum (`OPAC`), the mean
# intensity of the fourth-order Feautrier method (`RTECD`), and the emergent flux of the short characteristics that take
# the scattering from that mean intensity (`RTEDFE`). The lines are in blend.jl.

"""
    Hermite()

The fourth-order (Hermite) Feautrier method, with which Synspec finds the mean intensity of the continuum (`RTECD`).
"""
struct Hermite <: FormalSolver end

"""
    Discontinuous()

The discontinuous finite elements, short characteristics of first order, with which Synspec finds the emergent flux of
a known source function (`RTEDFE`).
"""
struct Discontinuous <: FormalSolver end

"""
    Spectrum

The emergent spectrum of a model atmosphere that [`synthesize`](@ref) computes.

- `λ`: vacuum wavelengths, Å
- `H`: Eddington flux at the surface per unit wavelength, erg cm⁻² s⁻¹ Å⁻¹ sr⁻¹, so that the flux that leaves the
  surface is 4πH
"""
struct Spectrum{T<:Real}
    λ::Vector{T}
    H::Vector{T}
end

Base.length(s::Spectrum) = length(s.λ)

Base.show(io::IO, s::Spectrum) = print(io, "Spectrum(", length(s), " wavelengths)")

# the optical depths between the points of an atmosphere with the extinction per gram κ
intervals(m::SVector{ND,R}, κ::SVector{ND,R}) where {ND,R} =
    SVector(ntuple(i -> (m[i+1] - m[i]) / 2 * (κ[i+1] + κ[i]), Val(ND - 1)))

"""
    solve(Hermite(), angles, ν, m, T, ρ, χ, η, σ) -> J

The mean intensity at frequency `ν` of an atmosphere with column masses `m`, temperatures `T` and densities `ρ`, from the
surface down, with the extinction `χ`, the thermal emissivity `η` and the scattering coefficient `σ`, per cm³. A first
solution for the intensities at each of the `angles` gives the Eddington factors, a second one the mean intensity.
"""
function solve(::Hermite, angles::Angles, ν::Real, m::AbstractVector, T::AbstractVector, ρ::AbstractVector,
               χ::AbstractVector, η::AbstractVector, σ::AbstractVector)
    nd = length(m)
    nd >= 3 || throw(ArgumentError("the transfer equation needs at least three depth points"))
    all(v -> length(v) == nd, (T, ρ, χ, η, σ)) || throw(DimensionMismatch("all depth columns must have $nd points"))
    R = float(promote_type(eltype(χ), eltype(η), eltype(σ), eltype(m), eltype(T), eltype(ρ)))
    column(x) = SVector{nd,R}(x)
    Vector(hermite(angles, ν, column(m), column(T), column(ρ), column(χ), column(η), column(σ)))
end

# the fourth-order weights of the source function at the depth above and below, for the optical depths on both sides
function weights(above::Real, below::Real)
    Δ = 2 / (above + below)
    α, γ = Δ / above, Δ / below
    a = (1 - α * below^2 / 2) / 6
    c = (1 - γ * above^2 / 2) / 6
    α, γ, a, c
end

function hermite(angles::Angles{N}, ν::Real, m::SVector{ND,R}, T::SVector{ND,R}, ρ::SVector{ND,R}, χ::SVector{ND,R},
                 η::SVector{ND,R}, σ::SVector{ND,R}) where {N,ND,R}
    μ, w = angles.μ, angles.w
    S = η ./ χ                                                        # thermal source function
    ε = σ ./ χ                                                        # scattering fraction
    κ = χ ./ ρ
    Δτ = intervals(m, κ)
    τ₀ = κ[1] * m[1] / 2                                              # optical depth above the first point
    Bν = planck(ν, T[ND])
    ∂B = (Bν - planck(ν, T[ND-1])) / Δτ[ND-1]

    # first solution: the Feautrier intensities u of all angles, -A u[i-1] + B u[i] - C u[i+1] = v
    unit = one(SMatrix{N,N,R})
    D = MVector{ND,typeof(unit)}(undef)         # u[i] = v[i] + D[i] u[i+1]
    u = MVector{ND,SVector{N,R}}(undef)         # v, and u after the back substitution
    P = .-expm1.(.-τ₀ ./ μ)
    q₀ = sum(P .* μ .* w)
    third = Δτ[1] ./ μ ./ 3
    B = (-ε[1] .* w') .* (third .+ P) .+ zero(unit) + Diagonal(μ ./ Δτ[1] .+ 1 .+ third)
    C = (ε[2] .* w') .* (third ./ 2) .+ zero(unit) + Diagonal(μ ./ Δτ[1] .- third ./ 2)
    F = lu(B)
    D[1] = F \ C
    u[1] = F \ (third .* (S[1] + S[2] / 2) .+ S[1] .* P)
    for id in 2:ND-1
        α, γ, a, c = weights(Δτ[id-1], Δτ[id])
        b = 1 - a - c
        A = (a * ε[id-1] .* w') .+ zero(unit) + Diagonal(μ .^ 2 .* α .- a)
        B = (-b * ε[id] .* w') .+ zero(unit) + Diagonal(μ .^ 2 .* (α + γ) .+ b)
        C = (c * ε[id+1] .* w') .+ zero(unit) + Diagonal(μ .^ 2 .* γ .- c)
        F = lu(B - A * D[id-1])
        D[id] = F \ C
        source = a * S[id-1] + b * S[id] + c * S[id+1]
        u[id] = F \ (A * u[id-1] .+ source)
    end
    a = μ ./ Δτ[ND-1]                           # the diffusion approximation at the bottom, to first order
    u[ND] = lu(Diagonal(a .+ 1) - Diagonal(a) * D[ND-1]) \ (Bν .+ μ .* ∂B .+ a .* u[ND-1])
    for id in ND-1:-1:1
        u[id] += D[id] * u[id+1]
    end

    fK = MVector{ND,R}(undef)
    for id in 1:ND-1
        fK[id] = sum(w .* μ .^ 2 .* u[id]) / sum(w .* u[id])
    end
    fK[ND] = one(R) / 3                         # not that of the first solution, at the bottom
    fH = sum(w .* μ .* u[1]) / sum(w .* u[1])

    # second solution: the mean intensity with these Eddington factors, -a J[i-1] + b J[i] - c J[i+1] = s
    d, J = MVector{ND,R}(undef), MVector{ND,R}(undef)        # J[i] = J′[i] + d[i] J[i+1]
    thirdτ = Δτ[1] / 3
    b = fK[1] / Δτ[1] + fH + thirdτ - ε[1] * (thirdτ + q₀)
    d[1] = (fK[2] / Δτ[1] - thirdτ / 2 * (1 - ε[2])) / b
    J[1] = (thirdτ * (S[1] + S[2] / 2) + S[1] * q₀) / b
    for id in 2:ND-1
        α, γ, a, c = weights(Δτ[id-1], Δτ[id])
        above = α * fK[id-1] - a * (1 - ε[id-1])
        below = γ * fK[id+1] - c * (1 - ε[id+1])
        b = (α + γ) * fK[id] + (1 - a - c) * (1 - ε[id]) - above * d[id-1]
        d[id] = below / b
        J[id] = (a * S[id-1] + c * S[id+1] + (1 - a - c) * S[id] + above * J[id-1]) / b
    end
    above = fK[ND-1] / Δτ[ND-1]
    b = fK[ND] / Δτ[ND-1] + one(R) / 2 - above * d[ND-1]
    J[ND] = (Bν / 2 + ∂B / 3 + above * J[ND-1]) / b
    for id in ND-1:-1:1
        J[id] += d[id] * J[id+1]
    end
    SVector(J)
end

"""
    solve(Discontinuous(), angles, ν, m, T, ρ, χ, S) -> H

The Eddington flux that leaves the surface of an atmosphere at frequency `ν`, for the source function `S`, scattered
light included. Only the intensity that goes outward is needed; at the bottom it is that of the diffusion
approximation.
"""
function solve(::Discontinuous, angles::Angles, ν::Real, m::AbstractVector, T::AbstractVector, ρ::AbstractVector,
               χ::AbstractVector, S::AbstractVector)
    nd = length(m)
    nd >= 3 || throw(ArgumentError("the transfer equation needs at least three depth points"))
    all(v -> length(v) == nd, (T, ρ, χ, S)) || throw(DimensionMismatch("all depth columns must have $nd points"))
    step(i) = (m[i+1] - m[i]) / 2 * (χ[i+1] / ρ[i+1] + χ[i] / ρ[i])
    Bν = planck(ν, T[nd])
    ∂B = (Bν - planck(ν, T[nd-1])) / step(nd - 1)
    H = zero(float(eltype(S)))
    for (μ, w) in zip(angles.μ, angles.w)
        t = step(nd - 1) / μ
        I = ((t^2 + 2 * (t + 1)) * (Bν + μ * ∂B) - t * (t + 1) * S[nd] + t * S[nd-1]) / (2 * (t + 1))
        for i in nd-1:-1:1
            t = step(i) / μ
            I = (2 * I + t * S[i+1] + t * (t + 1) * S[i]) / (t^2 + 2 * (t + 1))
        end
        H += w * μ * I
    end
    H / 2
end

# The abundance of element i relative to hydrogen as Synspec has it: the elements after the last one of the input are
# there with their solar abundance, from its table, which has no lost minus sign, unlike TLUSTY's.
function abundance(spec::Spec, c::Abundances, i::Integer, id::Integer)
    i <= length(c) && return c.mode[i] == 0 ? 0.0 : Float64(c.nominal[i, id])
    spec.iabset == 0 ? cite(ELEMENTS[i], Corrected()) : Float64(c.solar[i])
end

# the number of hydrogen nuclei per cm³ that Synspec finds from the mass density, with every element of its table
function hydrogen(spec::Spec, c::Abundances, model::Model, id::Integer)
    others = sum(i -> abundance(spec, c, i, id) * ELEMENTS[i].weight, length(c)+1:length(c.solar); init = 0.0)
    model.dens[id] / (constants().HMASS * (c.wmy[id] + others))
end

# the extinction, thermal emissivity and scattering coefficient of the continuum of the model, as Synspec has them
function absorb(spec::Spec, atoms::Atoms, table::CrossSections, model::Model; ifmoff::Bool = true, bergfc::Real = 1.0,
                hminus::Bool = true, heminus::Bool = true, rayleighH::Bool = true, rayleighHe::Bool = true,
                h2plus::Bool = true, molecules::Bool = false, gas::Union{Nothing,Gas} = nothing, kw...)
    size(model.popul) == (length(atoms.levels), length(model.dm)) ||
        throw(ArgumentError("the model needs the populations of the $(length(atoms.levels)) levels of the atoms"))
    gas = equilibrate(spec, model; molecules, gas, kw...)
    sources = choose(spec; bergfc, ifmoff, hminus, heminus, rayleighH, rayleighHe, h2plus)
    settled = settle(gas, model)
    χ, η, σ = opacify(atoms, table, settled; program = Synthesis, neutrals = unleveled(gas), sources...)
    overcount!(χ, σ, behaviour(), spec, atoms, table, settled; rayleighH, gas, kw...)
    molecular!(χ, η, σ, gas, atoms, table, settled; heminus, rayleighHe, kw...)
    χ, η, σ
end

# the hydrogen and helium atoms of the depths with molecules, which the opacity takes where they have no levels
unleveled(::Nothing) = nothing
unleveled(gas::Gas) = [gas.molecular[id] ? Neutrals(; hydrogen = gas.hydrogen[id], helium = gas.helium[id]) : Neutrals()
                       for id in eachindex(gas.molecular)]

# the hydrogen atoms that collide: Synspec takes all its particles but electrons over those per hydrogen nucleus
collider(::Tlusty208, gas::Gas, id::Integer) = gas.nuclei[id]
collider(::Behaviour, gas::Gas, id::Integer) = gas.hydrogen[id]

# what Synspec adds to the helium atoms of the ground level, whose place it gives to those of the equilibrium
surplus(::Tlusty, atoms::Real, level::Real) = atoms - level
surplus(::Corrected, atoms::Real, level::Real) = 0.0

# the absorption induced by collisions of H₂ and H, whose table ends at 2500 K: above it Synspec takes its highest
# temperature, and the structure of a model nothing. Below the table SYNSPEC 2.01 extrapolates
collide(::Tlusty, table::Induced, ν::Real, T::Real, n₁::Real, n₂::Real) = absorb(table, ν, T, n₁, n₂)
collide(::Tlusty302, table::Induced, ν::Real, T::Real, n₁::Real, n₂::Real) =
    absorb(table, ν, T, n₁, n₂; extrapolate = true)
collide(::Corrected, table::Induced, ν::Real, T::Real, n₁::Real, n₂::Real) =
    T > maximum(table.T) ? 0.0 : absorb(table, ν, T, n₁, n₂)

# Add the continuum of the molecules of the gas (OPADD): the absorption of CH, OH and H₂⁻, that induced by collisions,
# and the scattering by H₂
molecular!(χ, η, σ, ::Nothing, atoms, table, model; kw...) = nothing

function molecular!(χ::AbstractMatrix, η::AbstractMatrix, σ::AbstractMatrix, gas::Gas, atoms::Atoms,
                    table::CrossSections, model::Model; rayleighH2::Bool = true, h2minus::Bool = true,
                    ch::Bool = true, oh::Bool = true, ciah2h2::Bool = true, ciah2he::Bool = true,
                    ciah2h::Bool = true, ciahhe::Bool = true, heminus::Bool = true, rayleighHe::Bool = true, kw...)
    induced = gas.induced
    induced === nothing && (ciah2h2 || ciah2he || ciah2h || ciahhe) &&
        throw(ArgumentError("collision-induced absorption needs the tables: give `dir` with data/CIA_*.dat, or switch it off"))
    b = behaviour()::Union{Corrected,Tlusty302,Tlusty208}
    ihe = findfirst(i -> i.atom == 2, atoms.ions)
    spread(length(model.dm)) do id, _
        gas.molecular[id] || return
        T, ne = model.temp[id], model.elec[id]
        h2, He, H = gas.h2[id], gas.helium[id], collider(b, gas, id)
        more = ihe === nothing ? 0.0 : surplus(b, He, model.popul[atoms.ions[ihe].nfirst, id])
        for (ij, ν) in enumerate(table.ν)
            # the cross sections of CH and OH as they are: Synspec leaves out the partition functions of ATLAS9
            emitted = ch * absorb(Corrected(), Methylidyne(), ν, T) * gas.ch[id] +
                      oh * absorb(Corrected(), Hydroxyl(), ν, T) * gas.oh[id]
            heminus && more != 0 && (emitted += absorb(HeliumAnion(), ν, T, ne, more))
            κ = emitted * stimulated(ν, T)
            h2minus && (κ += absorb(MolecularAnion(), ν, T, ne, h2))
            ciah2h2 && (κ += absorb(induced.h2h2, ν, T, h2, h2))
            ciah2he && (κ += absorb(induced.h2he, ν, T, h2, He))
            ciah2h && (κ += collide(b, induced.h2h, ν, T, h2, H))
            ciahhe && (κ += absorb(induced.hhe, ν, T, H, He))
            scattered = rayleighH2 * h2 * table.rayleigh[ij, 3]
            rayleighHe && (scattered += more * table.rayleigh[ij, 2])
            χ[ij, id] += κ + scattered
            η[ij, id] += κ * thermalemission(ν, T)
            σ[ij, id] += scattered
        end
    end
    nothing
end

# Synspec takes the Rayleigh cross-section of hydrogen times all the hydrogen, not only the neutral atoms
overcount!(χ::AbstractMatrix, σ::AbstractMatrix, ::Behaviour, spec, atoms, table, model; kw...) = nothing

function overcount!(χ::AbstractMatrix, σ::AbstractMatrix, ::Tlusty208, spec::Spec, atoms::Atoms, table::CrossSections,
                    model::Model; rayleighH::Bool = true, abund::Union{Nothing,Abundances} = nothing,
                    gas::Union{Nothing,Gas} = nothing, kw...)
    rayleighH || return nothing
    ih = findfirst(i -> i.atom == 1 && i.iz == 1, atoms.ions)
    ih === nothing && return nothing
    composed = gas !== nothing ? nothing :
               abund === nothing ? compose(spec; kw..., nd = length(model.dm), irwin = false) : abund
    ground = atoms.ions[ih].nfirst
    for id in eachindex(model.dm)
        nuclei = gas === nothing ? hydrogen(spec, composed, model, id) : gas.nuclei[id]
        for ij in eachindex(table.ν)
            extra = (nuclei - model.popul[ground, id]) * table.rayleigh[ij, 1]
            χ[ij, id] += extra
            σ[ij, id] += extra
        end
    end
    nothing
end

# Synspec does not take the pseudo-continua of H I and He II from the data files (`RDATA`): each of their levels that is
# not merged has one, which ends at the ionization limit that the level PSEUDO_REACH levels higher would have
const PSEUDO_REACH = 3
const HIGH_REACH = 2                 # from the level HIGH_LEVEL on
const HIGH_LEVEL = 8

# Synspec finds the high levels by their place i among all the levels, not by their quantum number
reach(::Corrected, level::Level, i::Integer) = level.n >= HIGH_LEVEL ? HIGH_REACH : PSEUDO_REACH
reach(::Tlusty, level::Level, i::Integer) = i >= HIGH_LEVEL ? HIGH_REACH : PSEUDO_REACH

# the frequency at which the pseudo-continuum of the level i ends, unless `set` gives it, as a frequency or a wavelength
function cut(b::Behaviour, level::Level, i::Integer; set::Real = 0.0)
    set != 0 && return abs(normalize(set))
    level.E / constants().PLANCK * (1 - (level.n / (level.n + reach(b, level, i)))^2)
end

# the cross-section of a continuum whose pseudo-continuum ends at νcut
prolong(x::XSection, atoms::Atoms, tr::Transition, level::Level, ion::IonLevels, ν::Real, νcut::Real) =
    absorb(x, atoms, tr, level, ion, ν)
prolong(x::Hydrogenic, atoms::Atoms, tr::Transition, level::Level, ion::IonLevels, ν::Real, νcut::Real) =
    absorb(x, atoms, tr, level, ion, ν; decay = level.atom == 1 && tr.lower > ion.nfirst + 2 ? νcut : 0.0,
           program = Synthesis)

# the cross-sections σ of such a continuum at the frequencies ν; the kind of cross-section is known here
function dissolve!(σ::AbstractVector, b::Behaviour, x::XSection, atoms::Atoms, tr::Transition, ν::AbstractVector,
                   νcut::Real)
    level = atoms.levels[tr.lower]
    ion = atoms.ions[level.ion]
    for (ij, fr) in enumerate(ν)
        σ[ij] = fr < νcut ? 0.0 : store(b, prolong(x, atoms, tr, level, ion, fr, νcut))
    end
    σ
end

# give the levels of H I and He II in the table the pseudo-continua of Synspec; `cutlym` and `cutbal` set where those of
# the first two levels of H I end
function dissolve!(table::CrossSections, atoms::Atoms; νcutlyman::Real = 0.0, νcutbalmer::Real = 0.0, kw...)
    b = behaviour()::Union{Corrected,Tlusty302,Tlusty208}
    for (j, k) in enumerate(table.transitions)
        tr = atoms.transitions[k]
        level = atoms.levels[tr.lower]
        ion = atoms.ions[level.ion]
        table.merged[j] == 0 && ion.iz == ion.atom <= 2 && tr.upper >= ion.nnext || continue
        table.pseudo[j] = true
        place = ion.atom == 1 ? tr.lower - ion.nfirst + 1 : 0               # of the level among those of H I
        set = place == 1 ? νcutlyman : place == 2 ? νcutbalmer : 0.0
        dissolve!(view(table.σ, :, j), b, tr.data.xsection, atoms, tr, table.ν, cut(b, level, tr.lower; set))
    end
    table
end

# Synspec takes the detailed cross-sections of its tables (PHTX) linearly in frequency, and as those of levels in
# equilibrium at the local temperature, which emit their absorption times the Planck function
adapt!(::Behaviour, table::CrossSections, atoms::Atoms; kw...) = dissolve!(table, atoms; kw...)

function adapt!(::Tlusty, table::CrossSections, atoms::Atoms; kw...)
    dissolve!(table, atoms; kw...)
    for (j, k) in enumerate(table.transitions)
        x = atoms.transitions[k].data.xsection
        x isa Precomputed || continue
        table.thermal[j] = true
        table.σ[:, j] .= chord.(Ref(x), table.ν)
    end
    table
end

"""
    synthesize(spec, atoms, model, λ) -> Spectrum

The emergent continuum of the `model` of a star at the vacuum wavelengths `λ` (Å), as Synspec computes it. The `atoms`
are those of the `model`, whose populations give the opacity; other methods of `synthesize` add lines. At each
wavelength the mean intensity is found with [`Hermite`](@ref) and the emergent flux with [`Discontinuous`](@ref).

The free-free absorption takes the levels above the explicit ones of each ion with it (`ifmoff = true`, as Synspec has
it). The other keywords of the opacity are those of `NSTPAR`: `nμ`, `bergfc`, `hminus`, `heminus`, `rayleighH`,
`rayleighHe` and `h2plus`; other keywords are ignored. With [`Tlusty208`](@ref) the Rayleigh scattering of hydrogen
counts the protons too, as Synspec does.
"""
function synthesize(spec::Spec{T,<:Star}, atoms::Atoms, model::Model, λ::AbstractVector{<:Real}; nμ::Integer = 3,
                    kw...) where {T}
    all(>(0), λ) || throw(ArgumentError("wavelengths must be positive"))
    light = constants().LIGHT
    ν = light ./ λ
    χ, η, σ = absorb(spec, atoms, adapt!(behaviour(), tabulate(atoms, ν; program = Synthesis), atoms; kw...), model; kw...)

    H = similar(ν)
    emerge!(H, Val(length(model.dm)), Angles(nμ), ν, model, χ, η, σ)
    Spectrum(collect(float.(λ)), H)
end

# the flux per unit wavelength at each frequency ν, with the depth columns as static vectors so that nothing is allocated
# for a frequency
function emerge!(H::AbstractVector{R}, ::Val{ND}, angles::Angles, ν, model::Model, χ, η, σ) where {R,ND}
    light = constants().LIGHT
    m, T, ρ = SVector{ND,R}(model.dm), SVector{ND,R}(model.temp), SVector{ND,R}(model.dens)
    spread(length(ν)) do ij, _
        row(x) = SVector(ntuple(id -> R(x[ij, id]), Val(ND)))
        κ, ε, s = row(χ), row(η), row(σ)
        J = hermite(angles, ν[ij], m, T, ρ, κ, ε, s)
        S = (ε .+ s .* J) ./ κ
        H[ij] = solve(Discontinuous(), angles, ν[ij], m, T, ρ, κ, S) * ν[ij]^2 / light
    end
    H
end
