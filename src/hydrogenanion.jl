# The H⁻ continuum opacity (SBFHMI, SFFHMI and the H⁻ part of OPADD).

"""
    interpolate(x, xs, ys) -> y

Linear interpolation in the monotonic table `ys(xs)`, found by bisection, with linear extrapolation beyond the
ends (`YLINTP`). The table may be increasing or decreasing.
"""
function interpolate(x::Real, xs::AbstractVector{<:Real}, ys::AbstractVector{<:Real})
    n = length(xs)
    jl, ju = 0, n + 1
    up = xs[n] > xs[1]
    while ju - jl > 1
        jm = (ju + jl) ÷ 2
        if up == (x > xs[jm])
            jl = jm
        else
            ju = jm
        end
    end
    j = jl == n ? n - 1 : jl == 0 ? 1 : jl
    (ys[j+1] - ys[j]) / (xs[j+1] - xs[j]) * (x - xs[j]) + ys[j]
end

"""
    AnionBoundFree

The bound-free absorption of H⁻, which [`absorb`](@ref) evaluates.
"""
struct AnionBoundFree end

"""
    AnionFreeFree

The free-free absorption of H⁻, which [`absorb`](@ref) evaluates.
"""
struct AnionFreeFree end

"""
    Anion

The bound-free and free-free absorption of H⁻ together, which [`absorb`](@ref) evaluates.
"""
struct Anion end

"""
    MolecularIon

The bound-free and free-free absorption of H₂⁺, which [`absorb`](@ref) evaluates.
"""
struct MolecularIon end

"""
    absorb(::AnionBoundFree, ν) -> σ

The bound-free cross-section of H⁻ in cm² at the frequency `ν` (Hz), from the tables of Mathisen after Wishart and
Broad and Reinhardt; zero below the threshold at 1642 nm (`SBFHMI`).
"""
function absorb(::AnionBoundFree, ν::Real)
    ν > HMINUS_NU_MIN || return 0.0
    interpolate(constants().LIGHT_NM / ν, HMINUS_BF_WAVELENGTH, HMINUS_BF_CROSS) * HMINUS_BF_UNIT
end

const HMINUS_NU_MIN = degrade(1.82365e14)     # threshold of the bound-free absorption, Hz
const HMINUS_BF_UNIT = degrade(1e-18)         # cm² of the tabulated bound-free cross-sections
const HMINUS_FF_UNIT = degrade(1e-26)         # cm⁴ dyn⁻¹ of the tabulated free-free absorption
const HMINUS_FF_EDGE = 91.134                # nm: the wavelength scale of the free-free table
const HMINUS_THETA = 5040.0                  # θ = 5040 / T of the free-free table
const HMINUS_OPACITY_K = 8.7629e3            # electron affinity of hydrogen in K (OPADD)
const H2PLUS_NU_MAX = degrade(3.28e15)        # the H₂⁺ absorption vanishes above this frequency
const H2PLUS_T_MAX = 9000.0                  # and above this temperature
const H2PLUS_CS1 = (-7.342e-3, degrade(-2.409), degrade(1.028), -4.23e-1, 1.224e-1, -1.351e-2)   # fit of the energy (Bates 1951, after Kurucz)
const H2PLUS_CS0 = (-3.0233e3, 3.7797e2, -1.82496e1, 3.9207e-1, -3.1672e-3)                   # fit of the logarithm of the constant

const HMINUS_FF_LOGWAVE = log.(HMINUS_FF_EDGE ./ HMINUS_FF_WAVELENGTH)
const HMINUS_FF_LOGCROSS = log.(HMINUS_FF_CROSS .* HMINUS_FF_UNIT)

"""
    absorb(::AnionFreeFree, popi, ν, T) -> κ

The free-free absorption coefficient of H⁻ per unit electron density, corrected for stimulated emission, for
`popi` neutral hydrogen atoms per cm³ at frequency `ν` and temperature `T` (Bell and Berrington 1987, after
Kurucz; `SFFHMI`).
"""
function absorb(::AnionFreeFree, popi::Real, ν::Real, T::Real)
    K = constants()
    conff = K.CONFF
    wavelog = log(K.LIGHT_NM / ν)
    fftt = map(1:length(HMINUS_FF_THETA)) do k
        conff * exp(interpolate(wavelog, HMINUS_FF_LOGWAVE, view(HMINUS_FF_LOGCROSS, k, :))) / HMINUS_FF_THETA[k]
    end
    ffth = interpolate(HMINUS_THETA / T, HMINUS_FF_THETA, fftt)
    ffth * popi / (1 - exp(-K.HK * ν / T))
end

"""
    absorb(::Anion, ν, T, ne, ah) -> κ

The H⁻ bound-free and free-free absorption coefficient (OPADD with `iophmi > 0`) for `ah` neutral hydrogen atoms
per cm³, electron density `ne` and temperature `T` below 20000 K: the bound-free part follows from the
Saha equation of the ion, `ne ah 1.0353e-16 T^-3/2 exp(8762.9 / T) σ`.
"""
function absorb(::Anion, ν::Real, T::Real, ne::Real, ah::Real)
    sb00 = constants().SAHA / 2 * (1 / T / sqrt(T)) * exp(HMINUS_OPACITY_K / T) * ah * ne
    sb00 * Float64(Float32(absorb(AnionBoundFree(), ν))) + absorb(AnionFreeFree(), ah, ν, T) * ne
end

"""
    absorb(::MolecularIon, ν, T, ah, ahp) -> κ

The H₂⁺ bound-free and free-free absorption coefficient (`ioph2p > 0` in OPADD) for `ah` hydrogen atoms and `ahp`
protons per cm³, with the fits of Bates (1951) after Kurucz. It only acts below 9000 K and 3.28e15 Hz.
"""
function absorb(::MolecularIon, ν::Real, T::Real, ah::Real, ahp::Real)
    x = ν * FREQUENCY_UNIT
    K = constants()
    cs1 = Float64(Float32(evaluate(H2PLUS_CS1, x) * K.EV_H2PLUS / K.BOLTZMANN))
    cs0 = Float64(Float32(evaluate(H2PLUS_CS0, log(ν))))
    x2 = -cs1 / T + cs0
    x2 > -150 && ν < H2PLUS_NU_MAX && T <= H2PLUS_T_MAX ? ah * exp(x2) * ahp : 0.0
end
