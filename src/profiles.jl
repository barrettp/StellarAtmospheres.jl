# Line profiles and the line opacity of a model (subroutines LINPRO, PROFIL, VOIGT, STARK0, STARKA, DIVSTR and
# DOPGAM of TLUSTY, and the line profiles of LINSET). Literals that TLUSTY writes in single precision are kept so.

const SQRT_PI = 1.77245385090551
const PROFILE_CORE = 13.0                     # the Gaussian is neglected beyond this many Doppler widths
const OSCILLATOR_SIGMA = 0.02654              # π e²/mₑc in cm² Hz, in the profiles that stay as LINSET made them
const OSCILLATOR_SIGMA_SP = degrade(0.02654)  # the same in the profiles of LINPRO
const SAMPLING_TEMPERATURE = 0.75             # in Teff, that of the profiles of opacity sampling that do not vary
const SAMPLING_DENSITY = 1e9                  # and their electron density per unit of gravity

# damping of a Voigt profile (DOPGAM)
const CLASSICAL_DAMPING = 2.47342e-22         # natural width of a classical oscillator over ν²
const QUADRATIC_STARK = 1e-8                  # Stark width per electron, times n⁵ of the upper level
const QUADRATIC_EXPONENT = 2.5
const CLASSICAL_REACH = degrade(-1.1)         # the lowest natural width that 3.02 takes as classical
const VDW_WIDTH = degrade(4.5e-9)
const VDW_HELIUM = degrade(0.42)              # helium broadens as this many hydrogen atoms
const VDW_TEMPERATURE = degrade(1e-4)
const VDW_EXPONENT = degrade(0.3)
const VDW_RADIUS_EXPONENT = degrade(0.4)
const DAMPING_DENOMINATOR = degrade(12.566370614)       # 4π

# the approximate Stark profiles of hydrogenic lines (STARK0, STARKA, DIVSTR)
const HOLTSMARK_FIELD = (1.25e-9, 3.906e-11)  # normal field strength over ne^(2/3), for hydrogen and for He II
const HOLTSMARK_EXPONENT = degrade(2.0f0 / 3.0f0)
const TABLE_LIGHT = degrade(2.997925e18)        # speed of light (Å/s) of the tabulated profiles
const TABLE_FIELD = degrade(1.25e-9)            # HOLTSMARK_FIELD of hydrogen as INTLEM has it
const TABLE_CORE = degrade(1.0e-4)              # the least wavelength offset (Å) of a table
const TURBULENT_HEATING = degrade(6.06e-9)      # the temperature that a microturbulent velocity² adds
# the far wings of 3.02 (LUPPER)
const WING_LEVELS = 4:9
const WING_STRENGTHS = map(degrade, (2.899e-2, 1.394e-2, 7.799e-3, 4.814e-3, 3.183e3, 2.216e-3))
const WING_LIMIT = 911.7534f0                   # the wavelength of the Lyman limit (Å)
const WING_EXPONENT = degrade(0.66667)          # of ne in the field strength
const WING_LIGHT = 2.997925e18                  # speed of light (Å/s)
const DOPPLER_WAVELENGTH = (1.0e8, 1.65e8)      # of the thermal width of hydrogen (Å)
const STARK_WAVELENGTH = (degrade(911.753578), degrade(227.837832))    # the Lyman limits of H I and He II in Å
# XKIJ(j - i, i) and FIJ(j - i, i); TLUSTY writes some of the entries in double precision
const STARK_SHIFT = [3.56e-4 degrade(.0125) degrade(.124) degrade(.683)
                     5.23e-4 degrade(.0177) degrade(.171) degrade(.866)
                     1.09e-3 degrade(.028)  degrade(.223) degrade(1.02)
                     1.49e-3 degrade(.0348) degrade(.261) degrade(1.19)
                     2.25e-3 degrade(.0493) degrade(.342) degrade(1.46)]
const STARK_STRENGTH = [degrade(.1387) degrade(.3921) degrade(.6103) degrade(.8163)
                        degrade(.0791) degrade(.1193) degrade(.1506) degrade(.1788)
                        degrade(.02126) degrade(.03766) degrade(.04931) degrade(.05985)
                        degrade(.01394) degrade(.02209) degrade(.02768) degrade(.03189)
                        degrade(.00642) degrade(.01139) degrade(.01485) degrade(.01762)
                        4.814e-3 8.036e-3 degrade(.01023) degrade(.01196)
                        2.779e-3 5.007e-3 6.588e-3 7.825e-3
                        2.216e-3 3.85e-3  4.996e-3 5.882e-3
                        1.443e-3 2.658e-3 3.524e-3 4.233e-3
                        1.201e-3 2.151e-3 2.838e-3 3.375e-3]
# FIJ(m - n, n) of the series 5 to 9, which only Synspec uses
const STARK_HIGHER = degrade.([1.231 1.424 1.616 1.807 1.999
                               0.2069 0.2340 0.2609 0.2876 0.3143
                               7.448e-2 8.315e-2 9.163e-2 1.000e-1 1.083e-1
                               3.645e-2 4.038e-2 4.416e-2 4.787e-2 5.152e-2
                               2.104e-2 2.320e-2 2.525e-2 2.724e-2 2.918e-2])
const STARK_SERIES = degrade(5.5e-5)          # XKIJ of the higher members of a series
const STARK_DOPPLER = (offset = degrade(1.671), exponent = degrade(1.26), width = degrade(5.821), shift = degrade(0.28),
    tolerance = degrade(1e-4), helium = degrade(0.69314718))
const STARK_WING = (core = degrade(0.08), lower = degrade(1.14), upper = degrade(11.4), a = degrade(-0.5758228),
    b = degrade(0.4796232), c = degrade(0.07209481), factor = 1.5, exponent = -2.5)

"""
    convolve(v, a)

The Voigt function H(a, v), the convolution of a Gaussian and a Lorentzian of damping parameter `a`, at `v` Doppler widths
from the centre (`VOIGT`).
"""
function convolve(v::Real, a::Real)
    h = 0.5
    ph = π / h
    a⁻¹ = 1 / a
    x = v * a⁻¹
    t = 0.25 * a⁻¹ * a⁻¹
    x² = x * x
    s₁, s₂ = 1 + x², 1 - x²
    u₀ = 0.0
    for i in 1:12
        u = float(i)^2 * h * h
        s₀ = 4 * u * t
        q = exp(-u) / ((s₂ + s₀) * (s₂ + s₀) + 4 * x²)
        u₀ = u₀ + q * (s₁ + s₀)
    end
    u₀ = h * (1 / SQRT_PI) * (1 / s₁ + 2 * u₀)
    if t >= 0.25 / (ph * ph)
        u = x / 2 / t
        sine, cosine = sin(u), cos(u)
        width = 1 / sqrt(t)
        r₁ = ph * width
        r₂ = r₁ * x
        c = exp(-r₁) - cos(r₂)
        d = sin(r₂)
        q = exp(-x² * (0.25 / t) - r₁ + 0.25 / t) * SQRT_PI * width / (c * c + d * d)
        u₀ = u₀ + q * (cosine * c - sine * d)
    end
    u₀ * a⁻¹ * (1 / SQRT_PI)
end

# the shift and the oscillator strength of the Stark component n → m, and the wavelength of the line in Å (STARK0)
function lookup(n::Integer, m::Integer, z::Integer)
    # STARK0 divides by m² − n²
    m > n || throw(ArgumentError("the approximate Stark profile needs an upper level of higher principal quantum " *
                                 "number, not n = $n to $m"))
    k = m - n
    n², m² = n * n, m * m
    low = n <= size(STARK_SHIFT, 2)
    shift = low && k <= size(STARK_SHIFT, 1) ? STARK_SHIFT[k, n] : STARK_SERIES * (n² * m²) * (n² * m²) / (m² - n²)
    strength = if low && k <= size(STARK_STRENGTH, 1)
        STARK_STRENGTH[k, n]
    elseif low
        c = (20.0 * n + 100.0) * m / (n + 10.0) / (m² - n²)
        STARK_STRENGTH[size(STARK_STRENGTH, 1), n] * c * c * c
    elseif n <= size(STARK_SHIFT, 2) + size(STARK_HIGHER, 2)          # the series 5 to 9
        c = (10.0 * n + 25.0) * m / (n + 5.0) / (m² - n²)
        k <= size(STARK_HIGHER, 1) ? STARK_HIGHER[k, n-4] : STARK_HIGHER[end, n-4] * c * c * c
    else
        c = m / (m² - n²)
        degrade(1.96) * n * c * c * c
    end
    λ = STARK_WAVELENGTH[z == 2 ? 2 : 1] / (1.0 / n² - 1.0 / m²)
    shift, strength, λ
end

# whether the point where the profile passes from the Doppler core to the wings is left as it was: TLUSTY leaves it for
# a narrow Doppler core even when the profile then needs it, which happens for He II
keep(::Corrected, βD::Real, a::Real) = βD < STARK_DOPPLER.width && a <= STARK_DOPPLER.exponent
keep(::Tlusty, βD::Real, a::Real) = βD < STARK_DOPPLER.width

# (ADH, DIVH) of DIVSTR for the Doppler width βD in β units: the measure of the width, and the β at which the profile
# passes from the Doppler core to the Stark wings, `previous` if it is not computed
function switch(βD::Real, z::Integer, previous::Real)
    p = STARK_DOPPLER
    a = 1.5 * log(βD) - p.offset
    z == 2 && (a += p.helium)
    keep(behaviour(), βD, a) && return a, previous
    x = a >= p.exponent ? sqrt(a) * (1 + 1.25 * log(a) / (4 * a - 5)) : sqrt(p.shift + a)
    for _ in 1:5
        x² = x * x
        next = x * (1 - (x² - 2.5 * log(x) - a) / (2 * x² - 2.5))
        abs(next - x) <= p.tolerance && break
        x = next
    end
    a, x
end

# the approximate Stark profile in β (STARKA); `factor` is 2 if ions and electrons both act in the wings
function approximate(::Stark, β::Real, βD::Real, a::Real, crossover::Real, factor::Real, norm::Real = 1 / SQRT_PI)
    w = STARK_WING
    wing() = w.factor * factor * exp(w.exponent * log(β))
    if a > STARK_DOPPLER.exponent
        x = β * (1 / βD)
        return x <= crossover ? exp(-x * x) * (1 / βD) * norm : wing()
    end
    β <= w.lower && return w.core
    β < w.upper || return wing()
    l = log(β)
    w.c * exp((w.a * l + w.b) * l)
end

# The cross-sections of a line at the frequencies ν, for the Doppler width Δν. `line` has the frequency ν₀, the
# oscillator strength f, the quantum numbers n and m and the charge z of the ion; `gas` has the electron density ne, the
# damping width Γ, the strength σ of a Doppler or Voigt profile per unit f, and the running crossover of the Stark core.
shape(::Doppler, ν::AbstractVector, Δν::Real, line, gas) =
    map(ν) do ν
        v = (ν - line.ν₀) * (1 / Δν)
        abs(v) <= PROFILE_CORE ? exp(-v * v) * ((1 / SQRT_PI) * (line.f * gas.σ) * (1 / Δν)) : 0.0
    end

function shape(::Voigt, ν::AbstractVector, Δν::Real, line, gas)
    a = gas.Γ / Δν / DAMPING_DENOMINATOR
    strength = (1 / SQRT_PI) * (line.f * gas.σ) * (1 / Δν)
    [convolve((ν - line.ν₀) * (1 / Δν), a) * strength for ν in ν]
end

function shape(p::Stark, ν::AbstractVector, Δν::Real, line, gas)
    shift, strength, λ = lookup(line.n, line.m, line.z)
    shift = contract(behaviour(), shift, line.z)
    helium = line.z == 2
    field = exp(HOLTSMARK_EXPONENT * log(gas.ne)) * HOLTSMARK_FIELD[helium ? 2 : 1]
    dβ = λ * λ * (1 / constants().LIGHT) / (field * shift)
    βD = Δν * dβ
    wings = OSCILLATOR_SIGMA_SP * strength * dβ
    core = rectify(behaviour(), OSCILLATOR_SIGMA_SP * (line.f - strength) * (1 / Δν) * (1 / SQRT_PI))
    a, gas.crossover[] = switch(βD, line.z, gas.crossover[])
    factor = helium ? 1.0 : 2.0 * share(gas)
    map(ν) do ν
        β = dβ * abs(ν - line.ν₀)
        v = (ν - line.ν₀) * (1 / Δν)
        approximate(p, β, βD, a, gas.crossover[], factor) * wings + (abs(v) <= PROFILE_CORE ? exp(-v * v) * core : 0.0)
    end
end

# The shift of a component from that of STARK0. 3.02 divides it by z⁵ there and LINPRO still takes the field of He II,
# whose β then has z⁵ twice. The strength of its Doppler core is not left negative.
contract(::Behaviour, shift::Real, z::Integer) = shift
contract(::Tlusty302, shift::Real, z::Integer) = shift / z^5
rectify(::Behaviour, core::Real) = core
rectify(::Tlusty302, core::Real) = max(core, zero(core))

# the Stark wings alone, with the whole oscillator strength (PROFIL with IP = 2)
function wings(p::Stark, ν::AbstractVector, Δν::Real, line, gas)
    shift, _, λ = lookup(line.n, line.m, line.z)
    helium = line.z == 2
    field = exp(HOLTSMARK_EXPONENT * log(gas.ne)) * HOLTSMARK_FIELD[helium ? 2 : 1]
    dβ = λ * λ * (1 / constants().LIGHT) / (field * shift)
    βD = Δν * dβ
    a, gas.crossover[] = switch(βD, line.z, gas.crossover[])
    factor = helium ? 1.0 : 2.0 * share(gas)
    [approximate(p, dβ * abs(ν - line.ν₀), βD, a, gas.crossover[], factor) * (gas.σ * line.f * dβ) for ν in ν]
end
# A tabulated profile (LINPRO with IP = 3 or 4), linear in the logarithm of the wavelength offset between the values of
# the table. It needs the temperature of a depth: TLUSTY has none for a line that does not vary with depth (PROFIL)
function shape(p::Tabulated, ν::AbstractVector, Δν::Real, line, gas)
    gas.T === nothing && return zeros(length(ν))
    p.table === nothing &&
        throw(ArgumentError("the hydrogen line $(line.n)→$(line.m) needs its table in data/$(source(p)) of `dir`"))
    consult(behaviour(), p.table, ν, line, gas) .*= share(gas)
end

consult(::Behaviour, l::LymanTable, ν::AbstractVector, line, gas) = [consult(l, TABLE_LIGHT / ν, gas.T, gas) for ν in ν]

function consult(b::Behaviour, s::StarkTable, ν::AbstractVector, line, gas)
    λ₀ = TABLE_LIGHT / line.ν₀
    y = consult(b, s, λ₀, gas.T + TURBULENT_HEATING * gas.ξ^2, gas.ne, line.z, gas.crossover)
    F = HOLTSMARK_FIELD[1] * exp(HOLTSMARK_EXPONENT * log(gas.ne))
    strength = OSCILLATOR_SIGMA_SP * line.f
    map(ν) do ν
        x = log10(max(abs(λ₀ - TABLE_LIGHT / ν), TABLE_CORE) / F)
        exp(y(x) * STARK_LN10) * strength * λ₀^2 / TABLE_LIGHT / F
    end
end

# The logarithm of the profile of a table as a function of the logarithm x of the wavelength offset over the normal field
# strength, for the temperature T and the electron density ne (INTHYD): linear between the wavelengths of the table
function consult(b::Behaviour, s::StarkTable, λ₀::Real, T::Real, ne::Real, z::Integer, crossover)
    lt, le = log10(T), log10(ne)
    # the asymptotic profile beyond the table, in β of the normal field strength
    dβ = λ₀ * λ₀ / TABLE_LIGHT / (TABLE_FIELD * exp(HOLTSMARK_EXPONENT * log(ne)) * s.K)
    βD = dβ * (DOPPLER_WAVELENGTH[1] / λ₀ * sqrt(DOPPLER_WAVELENGTH[2] * T))
    # the logarithm of the profile at the wavelength i of the table
    function value(i)
        y = evaluate(b, s, i, lt, le)
        y === nothing || return y
        a, crossover[] = switch(βD, z, crossover[])
        log10(approximate(Stark(), exp(STARK_LN10 * s.Δλ[i]) / s.K, βD, a, crossover[], 2.0) * dβ)
    end
    x -> begin
        k = segment(s.Δλ, x)
        (value(k) * (s.Δλ[k+1] - x) + value(k + 1) * (x - s.Δλ[k])) / (s.Δλ[k+1] - s.Δλ[k])
    end
end

# the cross-section of a far wing as a function of the frequency, in the `gas` of a depth
consult(b::Behaviour, w::Wing, gas) = consult(b, w.table, w, gas)

consult(::Behaviour, l::LymanTable, w::Wing, gas) = ν -> consult(l, TABLE_LIGHT / ν, gas.T, gas)

# that of LUPPER, from the table of the line
function consult(b::Behaviour, s::StarkTable, w::Wing, gas)
    y = consult(b, s, w.λ₀, gas.T + w.heating, gas.ne, 1, Ref(0.0))
    F = TABLE_FIELD * exp(WING_EXPONENT * log(gas.ne))
    strength = OSCILLATOR_SIGMA_SP * w.f * w.λ₀^2 / WING_LIGHT / F
    ν -> exp10(y(log10(max(abs(w.λ₀ - TABLE_LIGHT / ν), TABLE_CORE) / F))) * strength
end

# the far wings that OPADD adds to Lyman lines of hydrogen, outside the frequencies of the lines
function flank(b::Behaviour, atoms::Atoms, freq::Frequencies; ξ::Real)
    wings = Wing[]
    ih = findfirst(i -> i.atom == 1 && i.iz == 1, atoms.ions)
    ih === nothing && return wings
    ground = atoms.ions[ih].nfirst
    for (k, t) in enumerate(atoms.transitions)
        isline(t) && t.ion == ih && t.lower == ground && !isempty(freq.range[k]) || continue
        w = fringe(b, plain(t.profile), t, t.upper - ground + 1, extrema(view(freq.ν, freq.range[k])), ξ)
        w === nothing || push!(wings, w)
        s = satellite(t.profile, t)
        s === nothing || push!(wings, s)
    end
    wings
end

# the satellites of a line, at every frequency
satellite(p, t::Transition) = nothing
satellite(p::Perturbed, t::Transition) =
    isempty(p.tables) ? nothing : Wing(t.lower, t.upper, t.ν, t.f, 0.0, Inf, -Inf, 0.0, p.tables)

# the cross-sections of the grey model, whose opacity 3.02 takes from OPACF0, which has no satellites
unperturbed(::Behaviour, x::CrossSections) = x
unperturbed(::Tlusty302, x::CrossSections) = flank(x, filter(w -> !(w.table isa Vector{SatelliteTable}), x.wings))

# TLUSTY has them between these wavelengths, and only as far as the tables go
function consult(::Behaviour, tables::Vector{SatelliteTable}, w::Wing, gas)
    ν -> sum(t -> consult(t, TABLE_LIGHT / ν, gas.nh, gas.here; tail = true), tables)
end
function consult(::Tlusty302, tables::Vector{SatelliteTable}, w::Wing, gas)
    ν -> begin
        λ = TABLE_LIGHT / ν
        first(SATELLITE_WINDOW) <= λ <= last(SATELLITE_WINDOW) || return 0.0
        sum(t -> consult(t, λ, gas.nh, gas.here), tables)
    end
end

# the far wing of the line t to the level n, whose own frequencies are from `low` to `high`, if it has one
fringe(::Behaviour, profile, args...) = nothing      # a superline has none

fringe(::Behaviour, p::Quasimolecular, t::Transition, n::Integer, (low, high), ξ::Real) =
    p.table === nothing ? nothing : Wing(t.lower, t.upper, t.ν, t.f, 0.0, low, high, 0.0, p.table)

# 3.02 adds those of Stark tables to the lines to the levels 4 to 9, with oscillator strengths of their own, of which
# that to the level 8 lacks the minus of its exponent
function fringe(::Tlusty302, p::Union{Lemke,Tremblay}, t::Transition, n::Integer, (low, high), ξ::Real)
    n in WING_LEVELS && p.table !== nothing || return nothing
    λ₀ = Float64(WING_LIMIT / (1 - 1 / Float32(n)^2))
    Wing(t.lower, t.upper, t.ν, WING_STRENGTHS[n-first(WING_LEVELS)+1], λ₀, low, high, TURBULENT_HEATING * stir(ξ)^2,
         p.table)
end

# whether the profile of a line is computed at every depth. TLUSTY has no other for a tabulated profile, which is
# empty where its line does not vary with depth
varies(::Tlusty, t::Transition) = t.sampling.varying
varies(::Corrected, t::Transition) = t.sampling.varying || plain(t.profile) isa Tabulated

shape(p::Profile, ν::AbstractVector, Δν::Real, line, gas) =
    throw(ArgumentError("$(nameof(typeof(p))) line profiles are not implemented"))

# the atom that sets the size of a level in the van der Waals width: TLUSTY takes its number among the explicit atoms
# where it means the atomic number
rank(::Corrected, atoms::Atoms, atom::Integer) = atom
rank(::Tlusty, atoms::Atoms, atom::Integer) = findfirst(==(atom), unique(i.atom for i in atoms.ions))

# the squared radius of a level of squared size `size²` for the van der Waals width, by the rank of its atom
extent(::Behaviour, i::Integer, size²::Real, z::Integer) = i < 21 ? 2.5 * (size² / z)^2 : i < 45 ? (45.0 - i) / z : 0.5
# TLUSTY 3.02 takes the atom of rank 2 for He, and gives it no width by hydrogen and helium
extent(::Tlusty302, i::Integer, size²::Real, z::Integer) = i == 2 ? 0.0 : extent(Corrected(), i, size², z)

# The natural width. A negative value asks for a routine of the user's (GAMSP), which is not ported. 3.02 has none,
# and takes values down to CLASSICAL_REACH as that of a classical oscillator
radiate(::Behaviour, Γ::Real, ν::Real) = Γ > 0 ? Γ : Γ == 0 ? CLASSICAL_DAMPING * ν * ν : 0.0
radiate(::Tlusty302, Γ::Real, ν::Real) = Γ > 0 ? Γ : Γ >= CLASSICAL_REACH ? CLASSICAL_DAMPING * ν * ν : 0.0

# The Stark width. A first parameter of zero asks for the approximation from the effective quantum number, but in
# 3.02 a negative one does, times its size, and zero for no Stark broadening
function press(::Behaviour, (s₁, s₂, s₃), size²::Real, T::Real, ne::Real)
    s₁ == 0 && return QUADRATIC_STARK * size²^QUADRATIC_EXPONENT * ne
    s₁ > 0 ? ne * (s₁ * T^s₂ + s₃) : 0.0
end
function press(::Tlusty302, (s₁, s₂, s₃), size²::Real, T::Real, ne::Real)
    s₁ > 0 && return ne * (s₁ * T^s₂ + s₃)
    s₁ < 0 && size² > 0 ? -s₁ * degrade(QUADRATIC_STARK) * size²^QUADRATIC_EXPONENT * ne : 0.0
end

# the damping width of a line to the level `upper` at temperature T and electron, H and He densities (DOPGAM)
function damp(profile::Voigt, atoms::Atoms, upper::Level, ν₀::Real, T::Real, ne::Real, nh::Real, nhe::Real)
    d = profile.damping
    d === nothing && throw(ArgumentError("a Voigt line without damping parameters is not implemented"))
    K = constants()
    z = atoms.ions[upper.ion].iz
    b = behaviour()::Union{Corrected,Tlusty302,Tlusty208}
    Γ = radiate(b, d.Γnat, ν₀)
    size² = z * z * K.EH / upper.E
    Γ += press(b, d.stark, size², T, ne)
    collisions = (T * VDW_TEMPERATURE)^VDW_EXPONENT * (nh + VDW_HELIUM * nhe)
    if d.ΓvdW >= 0
        i = rank(behaviour(), atoms, upper.atom)
        radius² = extent(behaviour(), i, size², z)
        Γ + collisions * VDW_WIDTH * radius²^VDW_RADIUS_EXPONENT
    else
        Γ + collisions * exp(K.LN10 * d.ΓvdW)
    end
end

damp(::Profile, atoms::Atoms, upper::Level, ν₀::Real, T::Real, ne::Real, nh::Real, nhe::Real) = 0.0

"""
    LineProfiles{T}

The cross-sections of the explicit lines of a model, per atom in the lower level: `σ[e, id]` in cm² at depth `id` for the
entry `e`. The entries of the grid point `ij` are `start[ij]:start[ij+1]-1`, one for each line that acts there, its own and
those that overlap it, and `line[e]` is the line, an index into `transitions`. [`tabulate`](@ref) computes them. `iron` has
the cross-sections, occupation probabilities and collision strengths of the iron lines of opacity sampling that the entries
of their lines were made from, if any.
"""
struct LineProfiles{T<:Real}
    transitions::Vector{Int}
    start::Vector{Int}
    line::Vector{Int}
    σ::Matrix{T}
    iron::Union{Nothing,IronSections}
end

LineProfiles(transitions, start, line, σ) = LineProfiles(transitions, start, line, σ, nothing)

Base.show(io::IO, p::LineProfiles) = print(io, "LineProfiles(", length(p.transitions), " lines, ", length(p.line),
    " entries at ", size(p.σ, 2), " depths)")

# the line profiles at one depth
struct LineView{T<:Real}
    profiles::LineProfiles{T}
    depth::Int
end

Base.view(p::LineProfiles, id::Integer) = LineView(p, Int(id))

# 208's LINPRO leaves out the two ends of a line. 3.02's computes every point
clips(::Behaviour) = true
clips(::Tlusty302) = false

# 3.02 has no other fixed profile than the Doppler one. On an explicit grid LINSET fills only that, and returns at once
# when called again with the model, which leaves a line of another profile with none; LINSPL gives it that one
fills(::Behaviour, ::Profile) = true
fills(::Tlusty302, ::Profile) = false
fills(::Tlusty302, ::Doppler) = true
recast(::Behaviour, p::Profile) = p
recast(::Tlusty302, ::Profile) = Doppler()

# The profile of the line k at its own points `ν`, matrix (point, depth): depth by depth with LINPRO if the data file
# makes the profile depend on depth, otherwise the profile that LINSET set up for the standard temperature. `run` has
# the abundances, the model, the standard electron density, Teff, ξ, the running crossover and bergfc.
function shape(::Nothing, atoms::Atoms, k::Integer, ν::AbstractVector, run)
    t = atoms.transitions[k]
    lower, upper = atoms.levels[t.lower], atoms.levels[t.upper]
    ion = atoms.ions[t.ion]
    line = (; ν₀ = t.ν, f = t.f, n = lower.n, m = upper.n, z = ion.iz)
    mass = ELEMENTS[ion.atom].weight * constants().HMASS
    (; abund, model, ξ, crossover) = run
    nd = length(model.dm)
    φ = zeros(length(ν), nd)
    if varies(behaviour(), t)
        ih = findfirst(i -> i.atom == 1 && i.iz == 1, atoms.ions)
        for id in 1:nd
            T, ne = model.temp[id], model.elec[id]
            nh = ih === nothing ? model.dens[id] / abund.wmm[id] / abund.ytot[id] : model.popul[atoms.ions[ih].nfirst, id]
            nhe = length(abund) > 1 ? nh * abund.abundance[2, id] : zero(nh)
            Γ = damp(t.profile, atoms, upper, t.ν, T, ne, nh, nhe)
            np = ih === nothing ? 0.0 : model.popul[atoms.ions[ih].nlast+1, id]
            nh2 = run.h2 === nothing ? 0.0 : run.h2[id]
            gas = (; ne, T, ξ, Γ, σ = OSCILLATOR_SIGMA_SP, crossover, nh, np, nh2, share = share(t.profile))
            φ[:, id] .= shape(plain(t.profile), ν, broaden(t.ν, T, mass, ξ), line, gas)
        end
    elseif fills(behaviour(), plain(t.profile))
        T_std = t.sampling.T_std
        Γ = damp(t.profile, atoms, upper, t.ν, T_std, 0.0, 0.0, 0.0)     # before there is a model
        gas = (; run.ne, T = nothing, ξ, Γ, σ = OSCILLATOR_SIGMA, crossover, share = share(t.profile))
        # the Stark profiles are computed again with the model, at Teff
        temp = plain(t.profile) isa Stark ? run.teff : T_std
        φ .= shape(plain(t.profile), ν, broaden(t.ν, temp, mass, ξ), line, gas)
    end
    # the ends of a line are zero unless the data file asks for the exact values
    !clips(behaviour()) || t.exact || (plain(t.profile) isa Stark && !t.sampling.varying) || (φ[[1, end], :] .= 0)
    φ
end

# the value of the profile φ (point, depth) of a line with points `own` at the grid point ij, interpolated in frequency
# between the two points that bracket it
function interpolate!(σ::AbstractVector, freq::Frequencies, own::AbstractUnitRange, φ::AbstractMatrix, ij::Integer)
    ij in own && return σ .= view(φ, ij - first(own) + 1, :)
    ν = view(freq.ν, own)                           # in decreasing order
    i = max(searchsortedfirst(ν, freq.ν[ij], Base.Order.Reverse), 2)
    a = (freq.ν[ij] - ν[i]) / (ν[i-1] - ν[i])
    σ .= a .* view(φ, i - 1, :) .+ (1 - a) .* view(φ, i, :)
end

# the entry of the j-th line at the grid point ij
locate(p::LineProfiles, ij::Integer, j::Integer) = p.start[ij] - 1 + findfirst(==(j), view(p.line, p.start[ij]:p.start[ij+1]-1))

# the entries at all the points of the grid, of the lines with profiles φ at their own points
function overlap(freq::Frequencies, lines::AbstractVector{<:Integer}, φ::AbstractVector{<:AbstractMatrix}, nd::Integer,
                 iron::Union{Nothing,IronSections} = nothing)
    n = length(freq)
    count = zeros(Int, n)
    for k in lines, ij in view(freq.order, freq.span[k])
        count[ij] += 1
    end
    start = cumsum([1; count])
    next = start[1:n]
    line = zeros(Int, start[end] - 1)
    σ = zeros(length(line), nd)
    for (j, k) in enumerate(lines), ij in view(freq.order, freq.span[k])
        e = next[ij]
        next[ij] += 1
        line[e] = j
        interpolate!(view(σ, e, :), freq, freq.range[k], φ[j], ij)
    end
    LineProfiles(collect(Int, lines), start, line, σ, iron)
end

# the profiles at some of the points of the grid
function Base.getindex(p::LineProfiles, points::AbstractVector{<:Integer})
    entries = [e for ij in points for e in p.start[ij]:p.start[ij+1]-1]
    start = cumsum([1; [p.start[ij+1] - p.start[ij] for ij in points]])
    LineProfiles(p.transitions, start, p.line[entries], p.σ[entries, :], p.iron)
end

# what the profiles of the lines of a model are computed from
function prepare(spec::Spec, abund::Abundances, model::Model; ξ::Real, bergfc::Real)
    teff = emit(spec.object)
    id = findlast(<(teff), model.temp)                  # the standard depth, the last one cooler than Teff (IDSTD)
    (; abund, model, teff, ne = id === nothing ? 1e14 : model.elec[id], ξ = stir(ξ), crossover = Ref(0.0), bergfc,
     grav = weigh(spec.object))
end

# the density of H₂ at each depth, which broadens Lyα in the tables of Koester, or nothing where no line takes it
function dissociate(atoms::Atoms, abund::Abundances, model::Model)
    abund.molecules && any(t -> plain(t.profile) isa Quasimolecular, atoms.transitions) || return nothing
    [n.h2 for n in react!(Composition(abund), atoms, model).neutrals]
end

# compute again, at the depths `depths` of the model, the profiles of the merged superlines (ODFMER)
function renew!(p::LineProfiles, spec::Spec, atoms::Atoms, abund::Abundances, model::Model, freq::Frequencies,
                depths::AbstractVector{<:Integer}; ξ::Real = 0.0, bergfc::Real = 1.0, kw...)
    isempty(depths) && return p
    run = prepare(spec, abund, model; ξ, bergfc)
    b = behaviour()
    for (j, k) in enumerate(p.transitions)
        superline = atoms.transitions[k].data.superline
        superline === nothing && continue
        own = freq.range[k]
        φ = store.(Ref(b), shape(freq.treatment, superline, atoms, k, view(freq.ν, own), run))
        for ij in view(freq.order, freq.span[k])
            interpolate!(view(p.σ, locate(p, ij, j), depths), freq, own, view(φ, :, depths), ij)
        end
    end
    p
end

"""
    tabulate(spec, atoms, abund, model, freq; ξ = 0, bergfc = 1) -> LineProfiles

The profiles of the explicit lines of `model` at the points of `freq`, each at its own points and, interpolated in
frequency, at the points of others within it. TLUSTY computes those of the classical lines once, from the model that the
iterations start with, and those of the merged superlines again as the temperature changes. `ξ` is the microturbulent
velocity, as in [`sample`](@ref), and `bergfc` that of the occupation probabilities. The classical profiles are those of
Doppler, Voigt, the approximate Stark broadening and, for hydrogen, the tables of Lemke and of Tremblay & Bergeron
([`StarkTable`](@ref)); the quasi-molecular satellites of
[`assemble`](@ref) come with the continuum. The merged superlines of
hydrogen have opacity distribution functions, which are zero
under `Tlusty208()`. On the grid of opacity sampling the classical lines are those of 0.75 `Teff` with their ends zeroed
(`LINSPL`), and the superlines are sums at the points of the grid; `renew!` recomputes the latter where the
temperature has changed. Under `Tlusty302()` a line of a fixed profile other than the Doppler one has none on an explicit
grid, and the Doppler one on a sampled grid. The lines of the iron-peak ions are those of `iron`, as
[`blanket`](@ref) makes them, and with `iron = missing` there are none.
"""
function tabulate(spec::Spec, atoms::Atoms, abund::Abundances, model::Model, freq::Frequencies; ξ::Real = 0.0,
                  bergfc::Real = 1.0, iron = nothing, kw...)
    run = (; prepare(spec, abund, model; ξ, bergfc)..., h2 = dissociate(atoms, abund, model))
    iron === nothing && (iron = blanket(spec, atoms, model, freq; ξ, kw...))       # the cross-sections of this model
    lines = [k for (k, t) in enumerate(atoms.transitions)
             if isline(t) && !isempty(freq.span[k]) && !(ismissing(iron) && isiron(t))]
    superline(k) = atoms.transitions[k].data.superline
    φ = Vector{Matrix{Float64}}(undef, length(lines))
    b = behaviour()
    # the superlines first, as in TLUSTY: the crossover of one Stark profile can pass to the next
    for j in sortperm(lines; by = k -> superline(k) === nothing)
        k = lines[j]
        ν = view(freq.ν, freq.range[k])
        φ[j] = if isiron(atoms.transitions[k])
            iron === nothing && throw(ArgumentError("transition $k has the cross-sections of iron, which `blanket` makes"))
            shape(iron, searchsortedfirst(iron.transitions, k), length(model.dm))
        else
            store.(Ref(b), shape(freq.treatment, superline(k), atoms, k, ν, run))   # PRFLIN is single precision
        end
    end
    overlap(freq, lines, φ, length(model.dm), coalesce(iron, nothing))
end

"""
    tabulate(atoms, freq; bfinterp = true, ξ = 0) -> CrossSections

The cross-sections of the continua at the points of a frequency grid. At the points of lines TLUSTY does not evaluate them
but interpolates linearly in frequency between the two neighbouring continuum points (`bfinterp = true`, the keyword
`IBFINT`).
"""
function tabulate(atoms::Atoms, freq::Frequencies; bfinterp::Bool = true, ξ::Real = 0.0)
    table = flank(shroud(tabulate(atoms, freq.ν), background(freq)), flank(behaviour(), atoms, freq; ξ))
    bfinterp || return table
    at = nodes(freq)
    ν = view(freq.ν, at)
    for ij in 1:length(freq)
        direct(freq.treatment, freq, ij) && continue
        i = searchsortedfirst(ν, freq.ν[ij], Base.Order.Reverse)
        i <= length(at) && at[i] == ij && continue
        i = clamp(i, 2, length(at))
        a = (freq.ν[ij] - ν[i]) / (ν[i-1] - ν[i])
        for x in (table.σ, table.rayleigh), j in axes(x, 2)
            x[ij, j] = a * x[at[i-1], j] + (1 - a) * x[at[i], j]
        end
    end
    table
end

# the absorbing and emitting populations of the lines at one depth (ABTRA and EMTRA), stimulated emission aside
function emitters(atoms::Atoms, lines::LineView, T::Real, pop::AbstractVector, wop::AbstractVector, g::AbstractVector)
    hkt1 = constants().HK * (1 / T)
    ks = lines.profiles.transitions
    R = promote_type(typeof(hkt1), eltype(pop), eltype(wop), eltype(g))
    abtra, emtra = zeros(R, length(ks)), zeros(R, length(ks))
    for (j, k) in enumerate(ks)
        t = atoms.transitions[k]
        i, u = t.lower, t.upper
        merged = atoms.levels[u].mode isa MergedLevel
        down = g[i] / g[u] * pop[u] * wop[i]
        abtra[j] = merged ? pop[i] : pop[i] * wop[u]
        emtra[j] = down * exp(t.ν * hkt1)
    end
    abtra, emtra
end

emitters(atoms::Atoms, ::Nothing, T::Real, pop::AbstractVector, wop::AbstractVector, g::AbstractVector) = nothing

# The absorption that a line counts, given that of its lower level and the stimulated emission of its upper one, which
# is larger where the populations are inverted. TLUSTY then has a negative opacity, and where the total passes through
# zero the source function η/χ and with it the radiation field are meaningless: the iterations jump. Its own remedy
# (LASER, which drops the line) starts after 100 iterations by default. Here such a line neither absorbs nor amplifies;
# it keeps its spontaneous emission, and the opacity is continuous in the populations.
quench(::Corrected, absorption::Real, stimulated::Real) = max(absorption, stimulated)
quench(::Tlusty, absorption::Real, stimulated::Real) = absorption

# add the lines that act at the point ij, of frequency ν and Boltzmann factor x, to the absorption a and the emission e,
# and report each one to the tally, which knows the point as i
emit(tally, atoms::Atoms, ::Nothing, ::Nothing, ij::Integer, i::Integer, a, e, ν::Real, x::Real, b::Behaviour) = a, e

function emit(tally, atoms::Atoms, lines::LineView, populations, ij::Integer, i::Integer, a, e, ν::Real, x::Real,
              b::Behaviour)
    p, id = lines.profiles, lines.depth
    abtra, emtra = populations
    for entry in p.start[ij]:p.start[ij+1]-1
        j = p.line[entry]
        absorption, emission = p.σ[entry, id] * abtra[j], p.σ[entry, id] * emtra[j]
        counted = quench(b, absorption, emission * x)
        a += counted
        e += emission
        t = atoms.transitions[p.transitions[j]]
        counted == absorption ? tally!(tally, i, lines, t, absorption, emission) :
                                quench!(tally, i, t, emission, ν, x)
    end
    a, e
end

# The profiles of a grid with explicit lines
shape(::Explicit, superline, atoms::Atoms, k::Integer, ν::AbstractVector, run) = shape(superline, atoms, k, ν, run)

# Opacity sampling: a line whose profile does not vary with depth has it at 0.75 Teff, from before there is a model,
# and with the plain Stark profile of the whole oscillator strength (LINSPL of 208; `recast` for that of 3.02)
function shape(::Sampled, ::Nothing, atoms::Atoms, k::Integer, ν::AbstractVector, run)
    t = atoms.transitions[k]
    varies(behaviour(), t) && return shape(nothing, atoms, k, ν, run)
    lower, upper = atoms.levels[t.lower], atoms.levels[t.upper]
    ion = atoms.ions[t.ion]
    line = (; ν₀ = t.ν, f = t.f, n = lower.n, m = upper.n, z = ion.iz)
    T = SAMPLING_TEMPERATURE * run.teff
    Δν = broaden(t.ν, T, ELEMENTS[ion.atom].weight * constants().HMASS, run.ξ)
    Γ = damp(t.profile, atoms, upper, t.ν, T, 0.0, 0.0, 0.0)
    ne = run.grav > 0 ? SAMPLING_DENSITY * run.grav : 1e14
    gas = (; ne, T = nothing, run.ξ, Γ, σ = OSCILLATOR_SIGMA_SP, run.crossover, share = share(t.profile))
    profile = recast(behaviour(), plain(t.profile))
    φ = profile isa Stark ? wings(profile, ν, Δν, line, gas) : shape(profile, ν, Δν, line, gas)
    t.exact || (φ[[begin, end]] .= 0)
    repeat(φ, 1, length(run.model.dm))
end

# the merged superlines are summed at the points of the grid themselves, with no distribution function
function shape(::Sampled, ::Superline, atoms::Atoms, k::Integer, ν::AbstractVector, run)
    t = atoms.transitions[k]
    lower, upper = atoms.levels[t.lower], atoms.levels[t.upper]
    atoms.ions[t.ion].atom == 1 || throw(ArgumentError("merged superlines of other elements than H are not implemented"))
    t.data.profile isa Doppler ||
        throw(ArgumentError("superlines that start above the last explicit level (IPROF ≠ 0) are not implemented"))
    φ = zeros(length(ν), length(run.model.dm))
    for id in axes(φ, 2)
        T, ne = run.model.temp[id], run.model.elec[id]
        wn, _ = occupy(ne, T; run.bergfc, perturbers = perturb(Structure, atoms, run.model, id))
        φ[:, id] .= superpose(lower, upper, ν, T, ne, run.ξ, wn, run.crossover)
    end
    φ
end
