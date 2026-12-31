# The opacity of the lines of a spectrum, after `LINOP` and `PROFIL` of Synspec: lines in local thermodynamic
# equilibrium or with the populations of the explicit levels, and with Voigt profiles, on top of the continuum.

# the damping constants of `PROFIL` and `INIBLA`
const HELIUM_PERTURBER = degrade(0.42)          # helium broadens as this many hydrogen atoms
const H2_PERTURBER = degrade(0.85)              # and a hydrogen molecule as this many
const PERTURBER_TEMPERATURE = degrade(1.0e-4)
const PERTURBER_EXPONENT = degrade(0.45)
const INVERSE_FOURPI = degrade(7.95774715e-2)
const INVERSE_LIGHT = degrade(3.33564e-11)      # 1/c, s cm⁻¹
const TWICE_BOLTZMANN_AMU = degrade(1.651e8)    # 2k over the atomic mass unit, cm² s⁻² K⁻¹
const ATOMIC_MASS = 1.66053906892e-24           # atomic mass unit, g
const LEVEL_SAHA = degrade(2.0706e-16)          # of the population of a level over that of the next ion
const POINT_ROUNDING = 1.0e-6                   # of the position of a line among the points of an interval

# the Voigt function of Kurucz (`PRETAB`, `VOIGTK`): tables at 200 points per Doppler width up to 10 widths
const VOIGT_STEPS = 200
const VOIGT_POINTS = 2001
const VOIGT_ARGUMENTS = degrade.([0:0.1:3.9; 4.0:0.2:12.0])
const VOIGT_ODD = degrade.([-1.12838, -1.10596, -1.04048, -0.93703, -0.80346, -0.64945, -0.48552, -0.32192, -0.16772,
    -0.03012, 0.08594, 0.17789, 0.24537, 0.28981, 0.31394, 0.32130, 0.31573, 0.30094, 0.28027, 0.25648, 0.231726,
    0.207528, 0.184882, 0.164341, 0.146128, 0.130236, 0.116515, 0.104739, 0.094653, 0.086005, 0.078565, 0.072129,
    0.066526, 0.061615, 0.057281, 0.053430, 0.049988, 0.046894, 0.044098, 0.041561, 0.039250, 0.035195, 0.031762,
    0.028824, 0.026288, 0.024081, 0.022146, 0.020441, 0.018929, 0.017582, 0.016375, 0.015291, 0.014312, 0.013426,
    0.012620, 0.0118860, 0.0112145, 0.0105990, 0.0100332, 0.0095119, 0.0090306, 0.0085852, 0.0081722, 0.0077885,
    0.0074314, 0.0070985, 0.0067875, 0.0064967, 0.0062243, 0.0059688, 0.0057287, 0.0055030, 0.0052903, 0.0050898,
    0.0049006, 0.0047217, 0.0045526, 0.0043924, 0.0042405, 0.0040964, 0.0039595])

# the three terms of the expansion of the Voigt function in the damping parameter
const VOIGT_TABLE = map(0:VOIGT_POINTS-1) do i
    v = i / VOIGT_STEPS
    k = clamp(searchsortedfirst(VOIGT_ARGUMENTS, v), 2, length(VOIGT_ARGUMENTS))
    x₁, x₂ = VOIGT_ARGUMENTS[k-1], VOIGT_ARGUMENTS[k]
    H₁ = VOIGT_ODD[k-1] * (v - x₂) / (x₁ - x₂) + VOIGT_ODD[k] * (v - x₁) / (x₂ - x₁)
    H₀ = exp(-v * v)
    (H₀, H₁, H₀ - 2 * v * v * H₀)
end

# the Voigt function of a spectrum: that of TLUSTY, or Kurucz's as Synspec has it
convolve(::Behaviour, v::Real, a::Real) = convolve(v, a)

function convolve(::Tlusty, v::Real, a::Real)
    small, middle, sum_limit = degrade(0.2), degrade(1.4), degrade(3.2)
    table(v) = VOIGT_TABLE[floor(Int, v * VOIGT_STEPS + 1.5)]
    if a < small
        v <= 10 || return degrade(0.5642) * a / (v * v)
        H₀, H₁, H₂ = table(v)
        return (H₂ * a + H₁) * a + H₀
    end
    v² = v * v
    if a <= middle && a + v <= sum_limit
        H₀, H₁, H₂ = table(v)
        c₁, c₂, c₃ = degrade(1.12838), degrade(0.37613), degrade(2 / 3)
        h₁ = H₁ + H₀ * c₁
        h₂ = H₂ + h₁ * c₁ - H₀
        h₃ = (1 - H₂) * c₂ - h₁ * c₃ * v² + h₂ * c₁
        h₄ = (3 * h₃ - h₁) * c₂ + H₀ * c₃ * v² * v²
        fit = ((degrade(-0.122727278) * a + degrade(0.532770573)) * a + degrade(-0.96284325)) * a + degrade(0.979895032)
        return ((((h₄ * a + h₃) * a + h₂) * a + h₁) * a + H₀) * fit
    end
    a² = a * a
    u = (a² + v²) * degrade(1.4142)
    u² = u * u
    ((((a² - 10 * v²) * a² * 3 + 15 * v² * v²) / u² + 3 * v² - a²) / u² + 1) * a * degrade(0.79788) / u
end

# the Doppler width of a line of an element of atomic weight A, over its frequency
doppler(::Behaviour, T::Real, A::Real, vturb::Real) =
    sqrt(2 * constants().BOLTZMANN * T / (A * ATOMIC_MASS) + (vturb * 1.0e5)^2) / constants().LIGHT_CGS
doppler(::Tlusty, T::Real, A::Real, vturb::Real) =
    INVERSE_LIGHT * sqrt(TWICE_BOLTZMANN_AMU * T / A + (vturb * 1.0e5)^2)

damping(::Behaviour, Γ::Real, Δν::Real) = Γ / (4π * Δν)
damping(::Tlusty, Γ::Real, Δν::Real) = Γ * INVERSE_FOURPI / Δν

# neutral hydrogen from its number over the partition function, for a model without explicit hydrogen; Synspec takes the
# number over the partition function itself
statistical(::Behaviour) = 2
statistical(::Tlusty) = 1

# the stimulated emission and the Planck function at the frequency ν, in the units of the opacity of the continuum
stimulated(ν::Real, T::Real) = -expm1(-constants().HK * ν / T)
thermalemission(ν::Real, T::Real) = constants().BN * (ν * 1.0e-15)^3 / expm1(constants().HK * ν / T)

# the neutral hydrogen atoms of a gas with molecules; Synspec takes all its particles but protons for them
neutral(::Tlusty, gas::Gas, id::Integer, protons::Real) = gas.nuclei[id] - protons
neutral(::Corrected, gas::Gas, id::Integer, protons::Real) = gas.hydrogen[id]

# What the lines need of the gas at each depth: the atoms of each stage over their partition functions, and the
# hydrogen atoms that broaden as much as all the neutral perturbers do (`VDWC`)
function perturbers(spec::Spec, atoms::Atoms, model::Model; gas::Union{Nothing,Gas} = nothing, kw...)
    nd = length(model.dm)
    composed = compose(spec; kw..., nd)
    n = gas === nothing ? [inventory(spec, composed, model, id) for id in 1:nd] : gas.atoms
    ih = findfirst(i -> i.atom == 1 && i.iz == 1, atoms.ions)
    broadening = map(1:nd) do id
        cool = gas !== nothing && gas.molecular[id]
        protons = ih === nothing ? 0.0 : model.popul[atoms.ions[ih].nlast+1, id]
        H = ih === nothing ? statistical(behaviour()) * n[id][1][1] :
            cool ? neutral(behaviour(), gas, id, protons) : hydrogen(spec, composed, model, id) - protons
        He = n[id][2][1]
        H₂ = gas === nothing ? 0.0 : gas.h2[id]
        (H + HELIUM_PERTURBER * He + H2_PERTURBER * H₂) * (model.temp[id] * PERTURBER_TEMPERATURE)^PERTURBER_EXPONENT
    end
    n, broadening
end

# the line at depth id: its opacity at the center but for the profile and the stimulated emission, its damping parameter
# and its Doppler width, taken at the frequency ν
pace(::SelectedLine) = 2

function center(line::SelectedLine, b::Behaviour, ν::Real, T::Real, ne::Real, broadening::Real, n, vturb::Real)
    atom = line.line.atom
    Δν = ν * doppler(b, T, ELEMENTS[atom].weight, vturb)
    κ = exp(line.gf - line.χ[1] / T) * n[atom][line.line.stage] / Δν
    Γ = line.γ[1] + line.γ[2] * ne + line.γ[3] * broadening
    κ, damping(b, Γ, Δν), Δν
end

# whether a line takes the populations of explicit levels
departs(line::SelectedLine) = line.levels[1] > 0
departs(line) = false

# The opacity of a line of explicit levels at its center, but for the profile and the Doppler width and with its
# stimulated emission, and its source function (`LINOP` of Synspec), from the populations `popul` of one depth. A level
# that the line lacks is in equilibrium with the ground level of the next ion.
function depart(line::SelectedLine, b::Behaviour, atoms::Atoms, popul::AbstractVector, T::Real, ne::Real)
    k, lower, upper = line.levels
    next = atoms.ions[k].nnext
    reference = popul[next] / atoms.levels[next].g * ne / (T * sqrt(T)) * LEVEL_SAHA
    ionization = ELEMENTS[line.line.atom].χ[line.line.stage] * WAVENUMBER_EV * WAVENUMBER_KELVIN
    weighted(level, χ) = level > 0 ? popul[level] / atoms.levels[level].g : reference * exp((ionization - χ) / T)
    pₗ, pᵤ = weighted(lower, line.χ[1]), weighted(upper, line.χ[2])
    # the energies of the levels of the line, which are not quite those of the atom
    shift = upper > 0 ? (atoms.levels[upper].E - atoms.levels[lower].E) / constants().BOLTZMANN : 0.0
    x = pᵤ > 0 ? pₗ / pᵤ * (upper > 0 ? exp((line.χ[2] - line.χ[1] + shift) / T) : 1.0) : 1.0
    x == 1 && (x = exp(constants().HK * line.ν / T))
    S = store(b, constants().BN * (line.ν * 1.0e-15)^3) / (x - 1)
    κ = pₗ > 0 ? pₗ * (1 - 1 / x) * exp(line.gf) : 0.0
    κ, S
end

# The line at depth id: its opacity at the center but for the profile, with the stimulated emission at the frequency
# νstim, its damping parameter, its Doppler width and its source function, which is `planck` for a line in LTE
function excite(line, b::Behaviour, ν::Real, νstim::Real, atoms::Atoms, popul::AbstractVector, T::Real, ne::Real,
                broadening::Real, n, vturb::Real, planck::Real)
    κ, a, Δν = center(line, b, ν, T, ne, broadening, n, vturb)
    departs(line) || return κ * stimulated(νstim, T), a, Δν, planck
    κ, S = depart(line, b, atoms, popul, T, ne)
    κ / Δν, a, Δν, S
end

# the distance from the center, in Doppler widths, to which a line is counted
function extent(κ::Real, a::Real, threshold::Real)
    x = κ / threshold * a
    x > 10 ? sqrt(x) : CORE_REACH
end

"""
    absorb!(χ, η, λ, lines, spec, atoms, model; strength = 1e-4, vturb = 2)

Add the `lines` that [`select`](@ref) chose to the extinction `χ` and the thermal emissivity `η` of the continuum,
matrices of the ascending vacuum wavelengths `λ` (Å) by the depths of the `model`. Each line is counted as far from its
center as its wing is at least `strength` times the continuum. A line of an ion with explicit levels that [`select`](@ref)
took in NLTE has the opacity and the source function of their populations; the others, and those of molecules, are in
local thermodynamic equilibrium.
"""
function absorb!(χ::AbstractMatrix, η::AbstractMatrix, λ::AbstractVector{<:Real},
                 lines::AbstractVector{<:SelectedLine}, spec::Spec, atoms::Atoms, model::Model; strength::Real = 1.0e-4,
                 vturb::Real = 2.0, molecules::Bool = false, gas::Union{Nothing,Gas} = nothing, kw...)
    gas = equilibrate(spec, model; molecules, gas, kw...)
    n, broadening = perturbers(spec, atoms, model; kw..., molecules, gas)
    deposit!(χ, η, λ, lines, atoms, settle(gas, model), id -> n[id], broadening; strength, vturb)
end

function absorb!(χ::AbstractMatrix, η::AbstractMatrix, λ::AbstractVector{<:Real},
                 lines::AbstractVector{<:SelectedMolecularLine}, spec::Spec, atoms::Atoms, model::Model;
                 strength::Real = 1.0e-4, vturb::Real = 2.0, molecules::Bool = false,
                 gas::Union{Nothing,Gas} = nothing, kw...)
    gas = equilibrate(spec, model; molecules, gas, kw...)
    gas === nothing && throw(ArgumentError("the lines of molecules need `molecules = true`"))
    _, broadening = perturbers(spec, atoms, model; kw..., molecules, gas)
    deposit!(χ, η, λ, lines, atoms, gas.model, id -> perturber(gas, id), broadening; strength, vturb)
end

# add the lines to the matrices χ and η, with what `at` gives of the gas at each depth
function deposit!(χ::AbstractMatrix, η::AbstractMatrix, λ::AbstractVector{<:Real}, lines::AbstractVector,
                  atoms::Atoms, model::Model, at, broadening; strength::Real, vturb::Real)
    nd, nλ = length(model.dm), length(λ)
    size(χ) == size(η) == (nλ, nd) || throw(DimensionMismatch("χ and η must be $nλ wavelengths by $nd depths"))
    issorted(λ) || throw(ArgumentError("the wavelengths of a spectrum with lines must be ascending"))
    b, light = behaviour(), constants().LIGHT
    ν = light ./ λ
    shortest, longest = firstindex(λ), lastindex(λ)
    threshold = [strength * (χ[shortest, id] + χ[longest, id]) / 2 for id in 1:nd]

    spread(nd) do id, _
        T, ne, n = model.temp[id], model.elec[id], at(id)
        B = [thermalemission(ν, T) for ν in ν]
        stim = [stimulated(ν, T) for ν in ν]
        popul = view(model.popul, :, id)
        for line in lines
            # a line in NLTE has its stimulated emission in its opacity, one in LTE takes that of each wavelength
            departing = departs(line)
            κ, a, Δν = center(line, b, line.ν, T, ne, broadening[id], n, vturb)
            S = 0.0
            if departing
                κ, S = depart(line, b, atoms, popul, T, ne)
                κ /= Δν
                κ > 0 || continue                                   # no masers
            end
            width = extent(departing ? κ : κ * stimulated(line.ν, T), a, threshold[id]) * Δν
            from = searchsortedfirst(λ, light / (line.ν + width))
            to = line.ν > width ? searchsortedlast(λ, light / (line.ν - width)) : nλ
            for j in from:to
                x = κ * (departing ? 1.0 : stim[j]) * convolve(b, abs(ν[j] - line.ν) / Δν, a)
                χ[j, id] += x
                η[j, id] += x * (departing ? S : B[j])
            end
        end
    end
    χ, η
end

# The point of the frequencies ν₁ > … of an interval near the center ν₀ of a line, counted from 3 as `INISET` does. It
# looks at every `pace`th point after the first step, and so with 2, as for the atomic lines, can stop short of the
# nearest one. A line on the first point of an interval is at 3, however its frequency is rounded.
function nearest(ν::AbstractVector, ν₀::Real, density::Real, pace::Integer = 2)
    n = length(ν) + 2
    at = trunc(Int, 3 + density * (ν[1] - ν₀) + POINT_ROUNDING)
    (at <= 3 || at >= n) && return at
    step = ν₀ < ν[at-2] ? 1 : ν₀ > ν[at-2] ? -1 : 0
    step == 0 && return at
    best = abs(ν[at-2] - ν₀)
    k = at + step
    while 3 <= k <= n && abs(ν[k-2] - ν₀) < best
        at, best = k, abs(ν[k-2] - ν₀)
        k += pace * step
    end
    at
end

# the lines of one interval of Synspec, whose frequencies are ν: `κ` and `η` get their opacity and emissivity at depth
# id. The stimulated emission, the Planck function and the Doppler widths are those of the middle of the interval, ν̄,
# and the points that a line reaches are counted as if they were evenly spaced.
function blend!(κ::AbstractVector, η::AbstractVector, ν::AbstractVector, ν̄::Real, lines::AbstractVector,
                members::AbstractVector{<:Integer}, atoms::Atoms, popul::AbstractVector, T::Real, ne::Real,
                broadening::Real, n, threshold::Real, vturb::Real)
    fill!(κ, 0)
    fill!(η, 0)
    deposit!(κ, η, ν, ν̄, lines, members, atoms, popul, T, ne, broadening, n, threshold, vturb)
end

# the same, added to what `κ` and `η` have
function deposit!(κ::AbstractVector, η::AbstractVector, ν::AbstractVector, ν̄::Real, lines::AbstractVector,
                  members::AbstractVector{<:Integer}, atoms::Atoms, popul::AbstractVector, T::Real, ne::Real,
                  broadening::Real, n, threshold::Real, vturb::Real)
    b = Tlusty208()
    total = length(ν) + 2
    density = (total - 3) / (ν[1] - ν[end])
    planck = thermalemission(ν̄, T)
    for il in members
        line = lines[il]
        κ₀, a, Δν, S = excite(line, b, ν̄, ν̄, atoms, popul, T, ne, broadening, n, vturb, planck)
        κ₀ > 0 || continue                                      # no masers
        half = density * extent(κ₀, a, threshold) * Δν + 1.5
        at = nearest(ν, line.ν, density, pace(line))
        from = floor(Int, max(at - half, 3.0))
        to = floor(Int, at + half)
        (from >= total || to <= 2) && continue
        for j in from-2:min(to - 2, length(ν))
            x = κ₀ * convolve(b, abs(ν[j] - line.ν) / Δν, a)
            κ[j] += x
            η[j] += x * S
        end
    end
    κ
end

"""
    synthesize(spec, atoms, model, λ, lines) -> Spectrum
    synthesize(spec, atoms, model, grid) -> Spectrum
    synthesize(spec, atoms, model, (first, last), lines) -> Spectrum

The emergent spectrum of the `model` of a star with lines. The `lines` are a [`LineList`](@ref), from which
[`select`](@ref) then takes those that matter, or a selection that it made. The spectrum is computed at the ascending
vacuum wavelengths `λ` (Å), at those of a `grid` that [`sample`](@ref) set, or, between `first` and `last`, at those of
the grid that `sample` sets for the lines. The keywords are those of [`select`](@ref), [`sample`](@ref),
[`absorb!`](@ref) and [`synthesize`](@ref) of the continuum.

The lines of the list have Voigt profiles. In a model that is not in LTE, those of the ions with explicit levels take
their populations, unless `nlte = false` (see [`select`](@ref)); the others are in local thermodynamic equilibrium.
Those of hydrogen have Stark profiles (see [`StarkLines`](@ref), whose keywords `vturb` and `hydrogenprofile` they
take), unless `hydrogen = false`. With `ionizedhelium = true` the lines of He II are computed in the same way, with the
tables of `heliumprofile`, and those of the list are left out. With [`Tlusty208`](@ref) a `grid` is computed as Synspec
computes it: the continuum and the scattered light are interpolated between the ends of each interval of the grid, and
the emission of the lines of the list is that of its middle.

In a cool star, `molecules = true` gives the spectrum the molecules of the [`Gas`](@ref), with the data of `dir`, and
`bands`, a [`MolecularLineList`](@ref) or a selection from one, their lines. The grid follows the atomic lines alone, as
Synspec's does.
"""
function synthesize(spec::Spec{T,<:Star}, atoms::Atoms, model::Model, λ::AbstractVector{<:Real},
                    lines::AbstractVector{<:SelectedLine}; nμ::Integer = 3, ionizedhelium::Bool = false,
                    bands = nothing, molecules::Bool = false, gas::Union{Nothing,Gas} = nothing, kw...) where {T}
    all(>(0), λ) || throw(ArgumentError("wavelengths must be positive"))
    ionizedhelium && (lines = filter(l -> listed(l.line, ionizedhelium), lines))
    any(l -> l.line.atom == 2, lines) && @warn "the lines of helium have Voigt profiles"
    ν = constants().LIGHT ./ λ
    gas = equilibrate(spec, model; molecules, gas, kw...)
    kw = (; kw..., molecules, gas)
    χ, η, σ = absorb(spec, atoms, adapt!(behaviour(), tabulate(atoms, ν; program = Synthesis), atoms; kw...), model; kw...)
    absorb!(χ, η, λ, lines, spec, atoms, model; kw...)
    molecular = select(bands, spec, atoms, model, λ; kw...)
    isempty(molecular) || absorb!(χ, η, λ, molecular, spec, atoms, model; kw...)
    settled = settle(gas, model)
    for h in hydrogenic(spec, atoms, settled; ionizedhelium, kw...)
        absorb!(χ, η, λ, h)
    end
    H = similar(ν)
    emerge!(H, Val(length(model.dm)), Angles(nμ), ν, settled, χ, η, σ)
    Spectrum(collect(float.(λ)), H)
end

synthesize(spec::Spec{T,<:Star}, atoms::Atoms, model::Model, grid::SpectralGrid; kw...) where {T} =
    synthesize(behaviour(), spec, atoms, model, grid; kw...)

synthesize(::Behaviour, spec::Spec, atoms::Atoms, model::Model, grid::SpectralGrid; kw...) =
    synthesize(spec, atoms, model, grid.λ, grid.lines; kw...)

function synthesize(::Tlusty, spec::Spec, atoms::Atoms, model::Model, grid::SpectralGrid; nμ::Integer = 3,
                    strength::Real = 1.0e-4, vturb::Real = 2.0, ionizedhelium::Bool = false, cutoff::Real = 10.0,
                    bands = nothing, molecules::Bool = false, gas::Union{Nothing,Gas} = nothing, kw...)
    kept = [listed(l.line, ionizedhelium) for l in grid.lines]
    any(l -> l.line.atom == 2, view(grid.lines, kept)) && @warn "the lines of helium have Voigt profiles"
    gas = equilibrate(spec, model; molecules, gas, kw...)
    kw = (; kw..., molecules, gas)
    n, broadening = perturbers(spec, atoms, model; kw...)
    molecular = select(bands, spec, atoms, model, grid.λ; strength, vturb, cutoff, kw...)
    settled = settle(gas, model)
    stark = hydrogenic(spec, atoms, settled; vturb, ionizedhelium, kw...)
    ν = constants().LIGHT ./ grid.λ
    angles = Angles(nμ)
    H = similar(ν)
    middle = (grid.λ[1] + grid.λ[end]) / 20                  # nm
    for (points, members) in zip(grid.intervals, grid.members)
        ends = [ν[first(points)], ν[last(points)]]
        χ, η, σ = absorb(spec, atoms, adapt!(Tlusty208(), tabulate(atoms, ends; program = Synthesis), atoms; kw...), model; kw...)
        χₕ, ηₕ = zeros(length(points), length(model.dm)), zeros(length(points), length(model.dm))
        for h in stark
            blend!(χₕ, ηₕ, view(grid.λ, points), h)
        end
        start = grid.λ[first(points)] / 10                   # nm
        near = isempty(molecular) ? Int[] :
               window(molecular, view(grid.λ, points), view(ν, points),
                      margin(dilate(Tlusty208(), grid.spacing, start, middle), start), cutoff)
        interval!(view(H, points), Val(length(model.dm)), angles, view(ν, points), atoms, settled, χ, η, σ, χₕ, ηₕ,
                  grid.lines, filter(i -> kept[i], members), n, broadening, molecular, near, gas, strength, vturb)
    end
    Spectrum(copy(grid.λ), H)
end

# the flux at the frequencies ν of one interval, from the continuum χ, η, σ at its two ends, the opacity and emissivity
# χₕ, ηₕ of the hydrogenic lines, and those of the lines of the list
function interval!(H::AbstractVector, ::Val{ND}, angles::Angles, ν::AbstractVector{R}, atoms::Atoms, model::Model, χ, η,
                   σ, χₕ, ηₕ, lines, members, n, broadening, molecular, near, gas, strength::Real,
                   vturb::Real) where {ND,R}
    light = constants().LIGHT
    m, T, ρ = SVector{ND,R}(model.dm), SVector{ND,R}(model.temp), SVector{ND,R}(model.dens)
    column(x, end_) = SVector(ntuple(id -> R(x[end_, id]), Val(ND)))
    ν₁, ν₂ = ν[1], ν[end]
    ν̄ = (ν₁ + ν₂) / 2

    # the scattered light of the continuum, at the two ends
    scattered = ntuple(Val(2)) do e
        κ, s = column(χ, e), column(σ, e)
        s .* hermite(angles, ν[e == 1 ? 1 : end], m, T, ρ, κ, column(η, e), s)
    end

    κline, ηline = Matrix{R}(undef, length(ν), ND), Matrix{R}(undef, length(ν), ND)
    spread(ND) do id, _
        threshold = strength * (χ[1, id] + χ[2, id]) / 2
        t, ne, popul = model.temp[id], model.elec[id], view(model.popul, :, id)
        κ, ε = view(κline, :, id), view(ηline, :, id)
        blend!(κ, ε, ν, ν̄, lines, members, atoms, popul, t, ne, broadening[id], n[id], threshold, vturb)
        isempty(near) || deposit!(κ, ε, ν, ν̄, molecular, near, atoms, popul, t, ne, broadening[id],
                                  perturber(gas, id), threshold, vturb)
    end

    spread(length(ν)) do j, _
        w = (ν[j] - ν₁) / (ν₂ - ν₁)
        between(a, b) = w .* b .+ (1 - w) .* a
        line = SVector(ntuple(id -> κline[j, id], Val(ND)))
        κ = between(column(χ, 1), column(χ, 2)) .+ line .+ SVector(ntuple(id -> R(χₕ[j, id]), Val(ND)))
        emitted = SVector(ntuple(id -> ηline[j, id], Val(ND)))
        ε = between(column(η, 1), column(η, 2)) .+ emitted .+ SVector(ntuple(id -> R(ηₕ[j, id]), Val(ND)))
        S = (ε .+ between(scattered[1], scattered[2])) ./ κ
        H[j] = solve(Discontinuous(), angles, ν[j], m, T, ρ, κ, S) * ν[j]^2 / light
    end
    H
end

function synthesize(spec::Spec{T,<:Star}, atoms::Atoms, model::Model, λ::AbstractVector{<:Real}, lines::LineList;
                    molecules::Bool = false, gas::Union{Nothing,Gas} = nothing, kw...) where {T}
    gas = equilibrate(spec, model; molecules, gas, kw...)
    kw = (; kw..., molecules, gas)
    synthesize(spec, atoms, model, λ, select(lines, spec, atoms, model, λ; kw...); kw...)
end

function synthesize(spec::Spec{T,<:Star}, atoms::Atoms, model::Model, λ::Tuple{Real,Real}, lines::LineList;
                    molecules::Bool = false, gas::Union{Nothing,Gas} = nothing, kw...) where {T}
    gas = equilibrate(spec, model; molecules, gas, kw...)
    kw = (; kw..., molecules, gas)
    chosen = select(lines, spec, atoms, model, collect(float.(λ)); kw...)
    synthesize(spec, atoms, model, sample(chosen, model, λ; kw...); kw...)
end
