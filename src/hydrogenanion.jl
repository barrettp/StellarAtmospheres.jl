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

const HMINUS_FF_TEMPERATURES = length(HMINUS_FF_THETA)
const HMINUS_FF_STATIC_THETA = SVector{HMINUS_FF_TEMPERATURES}(HMINUS_FF_THETA)
const HMINUS_FF_LOGWAVE = SVector{length(HMINUS_FF_WAVELENGTH)}(log.(HMINUS_FF_EDGE ./ HMINUS_FF_WAVELENGTH))
const HMINUS_FF_LOGCROSS = SMatrix{size(HMINUS_FF_CROSS)...}(log.(HMINUS_FF_CROSS .* HMINUS_FF_UNIT))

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
    fftt = SVector(ntuple(Val(HMINUS_FF_TEMPERATURES)) do k
        cross = view(HMINUS_FF_LOGCROSS, k, :)
        conff * exp(interpolate(wavelog, HMINUS_FF_LOGWAVE, cross)) / HMINUS_FF_STATIC_THETA[k]
    end)
    ffth = interpolate(HMINUS_THETA / T, HMINUS_FF_STATIC_THETA, fftt)
    ffth * popi / (1 - exp(-K.HK * ν / T))
end

"""
    absorb(::Anion, ν, T, ne, ah) -> κ

The H⁻ bound-free and free-free absorption coefficient (OPADD with `iophmi`) for `ah` neutral hydrogen atoms
per cm³, electron density `ne` and temperature `T` below 20000 K: the bound-free part follows from the
Saha equation of the ion, `ne ah 1.0353e-16 T^-3/2 exp(8762.9 / T) σ`.
"""
function absorb(::Anion, ν::Real, T::Real, ne::Real, ah::Real)
    sb00 = constants().SAHA / 2 * (1 / T / sqrt(T)) * exp(HMINUS_OPACITY_K / T) * ah * ne
    sb00 * store(behaviour(), absorb(AnionBoundFree(), ν)) + absorb(AnionFreeFree(), ah, ν, T) * ne
end

"""
    absorb(::MolecularIon, ν, T, ah, ahp) -> κ

The H₂⁺ bound-free and free-free absorption coefficient (`ioph2p` in OPADD) for `ah` hydrogen atoms and `ahp`
protons per cm³, with the fits of Bates (1951) after Kurucz. It acts below 3.28e15 Hz and up to 9000 K, where TLUSTY
cuts it off; [`Corrected`](@ref) fades it out linearly from there to 9100 K, as a model needs an opacity that is
continuous in temperature.
"""
function absorb(::MolecularIon, ν::Real, T::Real, ah::Real, ahp::Real)
    x = ν * FREQUENCY_UNIT
    K = constants()
    b = behaviour()
    cs1 = store(b, evaluate(H2PLUS_CS1, x) * K.EV_H2PLUS / K.BOLTZMANN)
    cs0 = store(b, evaluate(H2PLUS_CS0, log(ν)))
    x2 = -cs1 / T + cs0
    share = fade(b, T)
    x2 > -150 && ν < H2PLUS_NU_MAX && share > 0 ? share * ah * exp(x2) * ahp : 0.0
end

# The share of the H₂⁺ absorption that is left at the temperature `T`. Cut off at once, as by TLUSTY, a model with a
# depth at that temperature may have no solution
const H2PLUS_T_WIDTH = 100.0
fade(::Behaviour, T::Real) = clamp(1 - (T - H2PLUS_T_MAX) / H2PLUS_T_WIDTH, 0, 1)
fade(::Tlusty, T::Real) = T <= H2PLUS_T_MAX ? 1.0 : 0.0
