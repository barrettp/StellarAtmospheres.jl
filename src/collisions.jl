# Collisional rates between the explicit levels: subroutine COLIS, with COLH, COLHE, COLLHE, CHEAV and IRC for the
# ions of hydrogen and helium, and its general formulas for those of heavier elements.

const COLLISION_RATE = 5.465e-11                 # the factor of √T in the rate coefficients, cm³/s
const ANION_RATE = 5.59e-15                      # H⁻ + e → H: the factor of T^(3/2)

# hydrogen excitation
const HYDROGEN_ALPHA = (degrade(1.8), degrade(0.4))          # α = α₀ - α₁/n²
const HYDROGEN_BETA = (degrade(3.0), degrade(1.2))           # β = β₀ - β₁/n
const HYDROGEN_EXCHANGE = degrade(0.148)                     # the weight of the E₅ term
const HYDROGEN_FIT = (degrade(-30.20581), degrade(3.8608704), degrade(305.63574))   # collision code 1, in log₁₀T
const HYDROGEN_HOT = 1e6                                     # TLUSTY changes its ionization formula above this, K
const LYMAN_ALPHA = (2.579997e-10, -1.629166e-10, 7.713069e-11, -2.668768e-11, 6.642513e-12, -9.422885e-13)
const LYMAN_ALPHA_TEMPERATURE = degrade(-118353.41)          # -hν/k of Lyman α, K

# neutral helium
const HELIUM_SLOW_RATE = degrade(5.4499487)                  # the factor of T^(-3/2) in excitation
const HELIUM_IONIZATION_FIT = (degrade(0.27), degrade(3.43), degrade(1.43), degrade(0.728), degrade(0.189))
const HELIUM_SHIFT = degrade(0.2)
const HELIUM_DAMPING = degrade(0.81873)
const BERRINGTON_CENTER = 3.849485                           # of the Chebyshev variable, in log₁₀T
const BERRINGTON_WIDTH = 8.49485002e-1
const BERRINGTON_BOLTZMANN = 8.62e-5                         # eV/K

# ionized helium
const HELIUM2_SLOW_RATE = degrade(3.7036489)
const HELIUM2_HOT = 1e5                                      # above this temperature, the Bethe-type formula, K
const HELIUM2_RESONANCE = degrade(0.693)

# the Bethe-type formula (SZIRC) has its own single-precision constants
const BETHE_BOLTZMANN = degrade(1.38066e-16)
const BETHE_IONIZATION = degrade(2.179874e-11)
const BETHE_RATE = degrade(4.6513e-3)
const BETHE_LOGARITHM = degrade(3.36)
const BETHE_NMAX = 16
const EXPINX_CONSTANT = degrade(0.2677737343)

# the general formulas of the ions of heavier elements
const SEATON_RATE = 1.55e13
const REGEMORTER_RATE = degrade(19.7363)
const REGEMORTER_GAUNT = 0.25                    # the least Gaunt factor of collision code 0
const GAUNT_RATE = degrade(0.276)                # ḡ = 0.276 eᵘ E₁(u)
const GAUNT_FIT_LIMIT = 14.0                     # above this u the fitted factor is GAUNT_FIT (1 + GAUNT_SLOPE / u) / √u
const GAUNT_FIT = degrade(0.066)
const GAUNT_SLOPE = 1.5
const EISSNER_RATE = 8.631e-6
const EXPONENT_CUT = 35.0                        # excitation to upper levels with a larger hν/kT is neglected
const TABULATED = 20                             # the largest quantum number of the hydrogenic oscillator strengths

"""
    Rates(up, down)

Rates of the transitions of the explicit atoms at one depth, in s⁻¹: `up[k]` from the lower to the upper level of
`atoms.transitions[k]`, per particle in the lower level, and `down[k]` of the inverse process, per particle in the
upper level.
"""
struct Rates{A<:AbstractArray{<:Real}}
    up::A
    down::A
end

"An ion with rate formulas of its own."
abstract type Species end

struct NegativeHydrogen <: Species end
struct NeutralHydrogen <: Species end
struct NeutralHelium <: Species end
struct IonizedHelium <: Species end
struct Heavy <: Species end               # any ion of an element beyond helium

# (atomic number, ionic charge + 1)
const SPECIES = Dict{Tuple{Int,Int},Species}((1, 0) => NegativeHydrogen(), (1, 1) => NeutralHydrogen(),
                                             (2, 1) => NeutralHelium(), (2, 2) => IonizedHelium())

"A collisional excitation or ionization formula."
struct LymanAlpha end      # CEH12
struct Berrington end      # COLLHE: He I between the states with n ≤ 4
struct Bethe end           # IRC, SZIRC: ionization of a hydrogenic level at high temperature

"A general formula for the collisional excitation or ionization of an ion of a heavier element."
abstract type Formula end
struct Seaton <: Formula end                     # ionization, from the cross-section at threshold
struct Allen <: Formula end                      # ionization
struct Regemorter{T<:Real} <: Formula; ḡ::T end  # excitation (Van Regemorter), with the least Gaunt factor ḡ
struct Simple{N} <: Formula end                  # SIMPLE1 and SIMPLE2
struct EissnerSeaton <: Formula end              # excitation, from a collision strength
struct Fitted <: Formula end                     # excitation, Van Regemorter with a fitted Gaunt factor (CSPEC, code -1)
struct Scaled{T<:Real} <: Formula; teff::T end   # excitation between superlevels of iron, from strengths at Teff (code 9)

# the formula of a transition from `level` and the strength it takes, by the collision code of the data file
# The function f is called with the formula and the strength in the branch that knows the formula, so that the
# choice allocates nothing.
decode(::Type{Formula}, t::Transition, level::Level) = decode(tuple, Formula, t, level)

function decode(f::F, ::Type{Formula}, t::Transition, level::Level, iron = nothing, k::Integer = 0) where {F}
    c = t.collision
    if isline(t)
        c == 0 && return f(Regemorter(admit(behaviour(), REGEMORTER_GAUNT)), t.f)
        c == 1 && return f(Regemorter(t.c₀), t.f)
        c == 2 && return f(Simple{1}(), t.f * t.c₀)
        c == 3 && return f(Simple{2}(), t.c₀)
        c == 4 && return f(EissnerSeaton(), t.c₀ / level.g)
        c == 9 && iron !== nothing && return f(Scaled(iron.teff), get(iron.omega, k, 0.0))
        c == -1 && return f(Fitted(), t.f)
        c == -2 && return f(Regemorter(t.c₀), t.f)           # CSPEC: the fitted factor has this least value
    else
        c == 0 && return f(Seaton(), t.data.σ₀)
        c == 1 && return f(Allen(), t.data.σ₀)
        c == 2 && return f(Simple{1}(), t.data.σ₀)
        c == 3 && return f(Simple{2}(), t.data.σ₀)
    end
    throw(ArgumentError("collision code $c of the transition $(t.lower)→$(t.upper) is not ported: special \\
                         formulas, charge transfer, tabulated rates and the iron-peak collision strengths"))
end

"""
    collide(formula, T, u, a)

Rate coefficient (cm³/s) by a general formula at temperature `T`, with `u` = hν/kT and `a` the strength of the
transition: the threshold cross-section of an ionization, or the oscillator strength or collision strength (over the
statistical weight) of a line.
"""
collide(::Seaton, T::Real, u::Real, a::Real) = SEATON_RATE / sqrt(T) / abs(u) * exp(-u) * a
collide(::Allen, T::Real, u::Real, a::Real) = a * exp(-u) / (T * sqrt(T)) / u / u
collide(f::Regemorter, T::Real, u::Real, a::Real) =
    REGEMORTER_RATE / (T * sqrt(T)) * exp(-u) / u * max(f.ḡ, GAUNT_RATE * exp(u) * integrate(u)) * a
function collide(::Fitted, T::Real, u::Real, a::Real)
    ḡ = u <= GAUNT_FIT_LIMIT ? GAUNT_RATE * exp(u) * integrate(u) : GAUNT_FIT * (1 + GAUNT_SLOPE / u) / sqrt(u)
    REGEMORTER_RATE / (T * sqrt(T)) * exp(-u) / u * ḡ * a
end
collide(::Simple{1}, T::Real, u::Real, a::Real) = COLLISION_RATE * sqrt(T) * exp(-u) * a
collide(::Simple{2}, T::Real, u::Real, a::Real) = collide(Simple{1}(), T, u, a) * (1 + u)
collide(::EissnerSeaton, T::Real, u::Real, a::Real) = EISSNER_RATE / sqrt(T) * exp(-u) * a
collide(f::Scaled, T::Real, u::Real, a::Real) = a * sqrt(f.teff) / sqrt(T) * exp(-u * (1 - T / f.teff))

# the collision code of a transition, if it is one of those ported
function screen(t::Transition)
    0 <= t.collision < 1000 && return t.collision
    throw(ArgumentError("collision code $(t.collision) of the transition $(t.lower)→$(t.upper) is not ported: \
                         special formulas (CSPEC) and tabulated rates"))
end

# Clenshaw's recurrence for a Chebyshev series in y/2: (b₁ - b₃), twice the sum with the first term halved
function recur(y::Real, a)
    p = q = r = 0.0
    for k in reverse(eachindex(a))
        p, q, r = y * p - q + a[k], p, q
    end
    p - r
end

"""
    collide(LymanAlpha(), T)

Rate coefficient (cm³/s) of the excitation of hydrogen from n = 1 to 2.
"""
collide(::LymanAlpha, T::Real) =
    2.4 * sqrt(T) * recur(2 * (log10(T) - 4), LYMAN_ALPHA) * exp(LYMAN_ALPHA_TEMPERATURE / T)

"""
    collide(Berrington(), T) -> Matrix

Rate coefficients (cm³/s) between the 19 states of He I with n ≤ 4: element `[i, j]` for the transition from state
`i` to state `j`, the states in the order of increasing energy.
"""
function collide(::Berrington, T::Real)
    n = length(HELIUM_WEIGHTS)
    q = zeros(n, n)
    y = 2 * (log10(T) - BERRINGTON_CENTER) / BERRINGTON_WIDTH
    scale = 1 / sqrt(T)
    for l in 1:n-1, u in l+1:n
        pair = (u * u - 3u + 4) ÷ 2 + l - 1
        a = view(HELIUM_CHEBYSHEV, HELIUM_FIRST[pair]:HELIUM_FIRST[pair+1]-1)
        q[u, l] = recur(y, a) * scale
        x = (HELIUM_ENERGIES[l] - HELIUM_ENERGIES[u]) / BERRINGTON_BOLTZMANN / T
        q[l, u] = q[u, l] * HELIUM_WEIGHTS[u] / HELIUM_WEIGHTS[l] * exp(x)
    end
    q
end

# 3.02 inlines the routine for the exponential integrals into SZIRC and divides E₁ by the temperature, `t`, where the
# argument of the integral, `yy`, is meant
substitute(::Behaviour, e1::Real, y::Real, T::Real) = e1
substitute(::Tlusty302, e1::Real, y::Real, T::Real) = e1 * y / T

"""
    collide(Bethe(), n, T, z)

Rate coefficient (cm³/s) of the ionization of level `n` of a hydrogenic ion of nuclear charge `z`.
"""
function collide(::Bethe, n::Integer, T::Real, z::Real)
    last = length(BETHE_A)
    a, h, r = n < last ? (Float64(BETHE_A[n]), Float64(BETHE_H[n]), Float64(BETHE_R[n])) :
              (Float64(BETHE_A[last] / Float32(n)), Float64(BETHE_H[last] * Float32(n)), Float64(BETHE_R[last]))
    rc = Float64(BETHE_NMAX)
    kT = T * BETHE_BOLTZMANN
    y = z * z * BETHE_IONIZATION / kT * (1 / n / n - 1 / rc / rc - 0.25 * (1 / (rc - 1)^2 - 1 / rc / rc))
    e1 = substitute(behaviour(), integrate(y; constant = EXPINX_CONSTANT), y, T)    # TLUSTY's EXPINX, not EXPINT
    e2 = exp(-y) - y * e1
    e3 = 0.5 * (exp(-y) - y * e2)
    BETHE_RATE * sqrt(kT) * Float64(n)^5 / Float64(z)^4 * a * y *
    (e1 / n - (exp(-y) - y * e3) / (3.0 * n) + (y * e2 - 2 * y * e1 + exp(-y)) * 3 * h / n / (3 - r) +
     (e1 - e2) * BETHE_LOGARITHM * y)
end

# excitation n = i → j of hydrogen (collision code 0): oscillator strength `f`, energy `e` in Rydberg, `u` = hν/kT
function excite(rate, f, e, u, i, j)
    α = HYDROGEN_ALPHA[1] - HYDROGEN_ALPHA[2] / i^2
    β = HYDROGEN_BETA[1] - HYDROGEN_BETA[2] / i
    e1 = integrate(u)
    e5 = e1
    x = exp(-u)
    for n in 1:4
        e5 = (x - u * e5) / n
    end
    q = 4 * rate * f / e / e * u * (e1 + HYDROGEN_EXCHANGE * u * e5)
    j - i == 1 ? q : q * (β + 2 * (α - β) / (j - i))
end

# ionization factor n³ averaged over the states n ≥ `lowest` of a merged level, weighted by their populations,
# which are proportional to n² wₙ exp(χ/n²)
function blend(wnhint, lowest, χ)
    top = bottom = 0.0
    for n in lowest:MAXLEVEL
        x = Float64(n)
        top += x^5 * wnhint[n]
        bottom += x^2 * wnhint[n] * exp(χ / x^2)
    end
    top / bottom
end

"""
    expand(level)

The states (numbers of [`Berrington`](@ref) states) of an averaged level of He I.
"""
function expand(l::Level)
    states = get(HELIUM_GROUPS, (l.n, floor(Int, l.g + 0.01)), nothing)
    states === nothing &&
        throw(ArgumentError("He I level $(l.label) (n = $(l.n), g = $(l.g)) is not an average of known states"))
    states
end

# rate coefficient from the states `from` (weighted by their statistical weights) to all the states `to`
average(q, from, to) =
    sum(HELIUM_WEIGHTS[s] * sum(q[s, t] for t in to) for s in from) / sum(HELIUM_WEIGHTS[s] for s in from)

"""
    collide!(q, species, atoms, ion, T, table; wnhint, hcollisions)

Set in `q` the rate coefficients (cm³/s) of the upward transitions of one ion. `table` maps a pair of levels to its
transition.
"""
function collide!(q, ::NegativeHydrogen, atoms::Atoms, ion::IonLevels, T, table; kw...)
    k = get(table, (ion.nfirst, ion.nnext), 0)
    k == 0 && return q
    screen(atoms.transitions[k])
    q[k] = ANION_RATE * T * sqrt(T)
    q
end

function collide!(q, ::NeutralHydrogen, atoms::Atoms, ion::IonLevels, T, table; wnhint, hcollisions, kw...)
    hcollisions === nothing ||
        throw(ArgumentError("hydrogen collision option $hcollisions is not ported: only 0, by the data file's codes"))
    T > HYDROGEN_HOT && throw(ArgumentError("hydrogen collisions above $HYDROGEN_HOT K are not ported"))
    K = constants()
    β = K.HK / T                                        # h/kT
    b = β / K.PLANCK                                    # 1/kT
    x = log10(T)
    rate = COLLISION_RATE * sqrt(T)
    levels = atoms.levels
    count = ion.nlast - ion.nfirst + 1
    merged = levels[ion.nlast].mode isa MergedLevel
    explicit = merged ? count - 1 : count               # levels that are single states
    top = climb(behaviour(), ion)
    highest = merged ? MAXLEVEL : top > 0 ? top : count
    for i in 1:count
        lower = ion.nfirst + i - 1
        continuum = get(table, (lower, ion.nnext), 0)
        if continuum != 0
            screen(atoms.transitions[continuum])
            if levels[lower].mode isa MergedLevel
                χ = reckon(behaviour(), K.EH, b)
                q[continuum] = rate * blend(wnhint, levels[lower-1].n + 1, χ)
                continue
            end
            u = atoms.transitions[continuum].ν * β
            γ = i <= size(HYDROGEN_IONIZATION, 2) ? evalpoly(x, view(HYDROGEN_IONIZATION, :, i)) : Float64(i)^3
            q[continuum] = rate * exp(-u) * γ
        end
        above = 0.0                                     # excitation to the states above the single ones
        for j in i+1:highest
            if j <= explicit
                k = get(table, (lower, ion.nfirst + j - 1), 0)
                k == 0 && continue
                t = atoms.transitions[k]
                code = screen(t)
                u = t.ν * β
                q[k] = code == 0 ? excite(rate, t.f, u / K.EH / b, u, i, j) :
                       code == 1 ? rate * exp(-u) * (HYDROGEN_FIT[1] + HYDROGEN_FIT[2] * x + HYDROGEN_FIT[3] / x / x) :
                       collide(LymanAlpha(), T)
            else
                e = 1 / i^2 - 1 / j^2
                f = j <= 20 ? HYDROGENIC_OSCILLATOR[i, j] :
                    HYDROGENIC_OSCILLATOR[i, 20] * ((400 - i^2) / 20 * j / (j^2 - i^2))^3
                above += excite(rate, f, e, K.EH * e * b, i, j)
            end
        end
        fused = merged && i < count ? get(table, (lower, ion.nlast), 0) : 0
        fused != 0 && (q[fused] = above)
        if continuum != 0 && ion.icup > 0
            q[continuum] += fused != 0 ? recount(behaviour(), above) : above
        end
    end
    q
end

function collide!(q, ::NeutralHelium, atoms::Atoms, ion::IonLevels, T, table; kw...)
    K = constants()
    β = K.HK / T
    b = β / K.PLANCK
    rate = COLLISION_RATE * sqrt(T)
    slow = HELIUM_SLOW_RATE / T / sqrt(T)
    shift, c₁, c₂, c₃, c₄ = HELIUM_IONIZATION_FIT
    levels = atoms.levels
    count = ion.nlast - ion.nfirst + 1
    fits = nothing                                      # the Berrington rates, when a transition needs them
    for i in 1:count
        lower = ion.nfirst + i - 1
        continuum = get(table, (lower, ion.nnext), 0)
        if continuum != 0
            t = atoms.transitions[continuum]
            screen(t)
            u = levels[lower].E * b
            u₁ = u + shift
            w = (u + c₁) / (u + c₂)^3
            q[continuum] = rate * t.data.σ₀ * u * (integrate(u) - u * (c₃ * integrate(u₁) / u₁ + c₄ * exp(-u) * w))
        end
        for j in i+1:count
            upper = ion.nfirst + j - 1
            k = get(table, (lower, upper), 0)
            k == 0 && continue
            t = atoms.transitions[k]
            code = screen(t)
            if code == 0
                u = t.ν * β
                u₁ = u + HELIUM_SHIFT
                q[k] = i == 1 ? slow * integrate(u) / u * t.f :
                       slow / u * (integrate(u) - u / u₁ * HELIUM_DAMPING * integrate(u₁)) * t.f
            elseif code <= 3
                fits === nothing && (fits = collide(Berrington(), T))
                if code == 1
                    q[k] = fits[i, j]
                else
                    from = code == 2 ? (i,) : expand(levels[lower])
                    q[k] = average(fits, redirect(behaviour(), from, levels[upper].n), expand(levels[upper]))
                end
            end                                         # TLUSTY has no rate for other codes
        end
        continuum != 0 && ion.icup > 0 || continue
        n = levels[lower].n
        for m in levels[ion.nlast].n+1:ion.icup          # ionization through the upper levels
            u = (levels[lower].E - K.EH / m^2) * b
            f, γ = HELIUM_OSCILLATOR[min(m, end)], 0.0
            if n != 1
                f = HYDROGENIC_OSCILLATOR[n, m] * (levels[lower].g / 2 / n / n)
                u₁ = u + HELIUM_SHIFT
                γ = u / u₁ * HELIUM_DAMPING * integrate(u₁)
            end
            q[continuum] += slow / u * f * (integrate(u) - γ)
        end
    end
    q
end

# Γ of the ionization of level i of He II for collision code 0
function ground(i, T)
    i <= 3 && return HELIUM2_GROUND[1][i] - HELIUM2_GROUND[2][i] * T + (HELIUM2_GROUND[3][i] / T - HELIUM2_GROUND[4][i]) / T
    i - 3 > length(HELIUM2_EXCITED) && return Float64(i)^3
    x = log10(T)
    c = HELIUM2_EXCITED[i-3]
    c[1] + c[2] * x + c[3] * x^2 + c[4] / x^2
end

function collide!(q, ::IonizedHelium, atoms::Atoms, ion::IonLevels, T, table; kw...)
    K = constants()
    β = K.HK / T
    b = β / K.PLANCK
    x = log10(T)
    rate = COLLISION_RATE * sqrt(T)
    slow = HELIUM2_SLOW_RATE / T / sqrt(T)
    levels = atoms.levels
    count = ion.nlast - ion.nfirst + 1
    highest = ion.icup > 0 ? ion.icup : count
    χ = levels[ion.nfirst].E
    for i in 1:count
        lower = ion.nfirst + i - 1
        continuum = get(table, (lower, ion.nnext), 0)
        if continuum != 0
            if T > HELIUM2_HOT
                q[continuum] = collide(Bethe(), i, T, 2)
            else
                t = atoms.transitions[continuum]
                γ = screen(t) == 0 ? ground(i, T) :
                    i <= size(HELIUM2_IONIZATION, 2) ? evalpoly(x, view(HELIUM2_IONIZATION, :, i)) : Float64(i)^3
                q[continuum] = rate * exp(-t.ν * β) * γ
            end
        end
        for j in i+1:highest
            k = 0
            if j <= count
                k = get(table, (lower, ion.nfirst + j - 1), 0)
                k == 0 && continue
                screen(atoms.transitions[k])
            end
            u = χ * (1 / i^2 - 1 / j^2) * b
            f = j <= 20 ? HYDROGENIC_OSCILLATOR[i, j] : HYDROGENIC_OSCILLATOR[i, 20] * (20 / j)^3
            γ = min(i - (i - 1) / (j - i), j - i)
            i > 1 && (γ *= degrade(1.1))
            s = slow / u * f * (HELIUM2_RESONANCE * exp(-u) + integrate(u)) * γ
            if j <= count
                q[k] = s
            elseif continuum != 0
                q[continuum] += s                       # excitation above the explicit levels ionizes
            end
        end
    end
    q
end

# The quantum number up to which excitation above the explicit levels counts as ionization (ICUP). 3.02 counts none:
# COLH no longer takes it for hydrogen, and COLIS leaves out the loop for the heavier elements
climb(::Behaviour, ion::IonLevels) = ion.icup
climb(::Tlusty302, ::IonLevels) = 0

# excitation of `level` to the hydrogen-like levels above the last explicit one of its ion, up to ICUP, which is
# counted as ionization; `b` = 1/kT
function excite(level::Level, atoms::Atoms, ion::IonLevels, T::Real, b::Real)
    K = constants()
    n = level.n
    total = 0.0
    for m in atoms.levels[ion.nlast].n+1:climb(behaviour(), ion)
        u = (level.E - K.EH * attract(behaviour(), ion.iz) / m^2) * b
        0 < u <= EXPONENT_CUT || continue
        f = m <= TABULATED ? HYDROGENIC_OSCILLATOR[n, m] : HYDROGENIC_OSCILLATOR[n, TABULATED] * (TABULATED / m)^3
        total += collide(Regemorter(REGEMORTER_GAUNT), T, u, f * (level.g / 2 / n^2))
    end
    total
end

function collide!(q, ::Heavy, atoms::Atoms, ion::IonLevels, T, table; iron = nothing, kw...)
    K = constants()
    β = K.HK / T
    b = β / K.PLANCK
    for (k, t) in enumerate(atoms.transitions)
        ion.nfirst <= t.lower <= ion.nlast || continue
        t.collision == 99 && continue                   # a second record of the same pair of levels
        !isline(t) && t.data.xsection isa InnerShell && continue
        level = atoms.levels[t.lower]
        u = t.ν * β
        q[k] = decode((formula, a) -> collide(formula, T, u, a), Formula, t, level, iron, k)
        isline(t) || (q[k] += excite(level, atoms, ion, T, b))
    end
    q
end

# the rate formulas of an ion
function classify(ion::IonLevels)
    ion.atom > 2 && return Heavy()
    get(SPECIES, (ion.atom, ion.iz)) do
        throw(ArgumentError("collisional rates of $(ion.label) are not ported"))
    end
end

"""
    collide(atoms, ne, T; bergfc = 1.0, hcollisions = nothing, wnhint) -> Rates

Collisional rates of all transitions of the explicit atoms at electron density `ne` and temperature `T`: subroutine
`COLIS`. H⁻, H I, He I and He II have formulas of their own. The ions of heavier elements take the general formula
of the collision code of each transition: Seaton (0), Allen (1) or SIMPLE1 and SIMPLE2 (2, 3) for ionization, and
Van Regemorter (0, 1), SIMPLE1 and SIMPLE2 (2, 3) or Eissner-Seaton (4) for excitation; their ionization includes
excitation to the levels above the explicit ones. Special formulas of negative codes, charge transfer, tabulated
rates and the hydrogen options `hcollisions` = 1 and 2 throw an `ArgumentError`. The collision strengths between the
superlevels of the iron-peak ions (code 9) are those of the `iron` sections that [`blanket`](@ref) makes.
`wnhint` are the occupation probabilities ([`occupy`](@ref)) of the merged levels.
"""
function collide(atoms::Atoms, ne::Real, T::Real; bergfc::Real = 1.0, hcollisions::Union{Nothing,Symbol} = nothing,
                 wnhint::AbstractVector = first(occupy(ne, T; bergfc)), iron = nothing)
    table = Dict((t.lower, t.upper) => k for (k, t) in enumerate(atoms.transitions))
    q = zeros(length(atoms.transitions))
    for ion in atoms.ions
        collide!(q, classify(ion), atoms, ion, T, table; wnhint, hcollisions, iron)
    end
    sbf, _, g = balance(atoms, ne, T, wnhint)
    up = q .* ne
    Rates(up, [up[k] * invert(atoms, t, T, ne, sbf, g) for (k, t) in enumerate(atoms.transitions)])
end

# the ratio of the downward rate of a transition to its upward coefficient: detailed balance for a line, and for a
# continuum the Saha-Boltzmann factor of the lower level times the electron density
function invert(atoms::Atoms, t::Transition, T::Real, ne::Real, sbf::AbstractVector, g::AbstractVector)
    K = constants()
    β = K.HK / T
    isline(t) && return exp(t.ν * β) * g[t.lower] / g[t.upper]
    next = atoms.ions[atoms.levels[t.lower].ion].nnext
    corr = next == t.upper ? 1.0 :                    # ionization to an excited level of the next ion
           g[next] / g[t.upper] * exp((atoms.levels[next].E - atoms.levels[t.upper].E) * (β / K.PLANCK))
    ne * sbf[t.lower] * corr
end
