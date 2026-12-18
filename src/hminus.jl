# The H⁻ continuum opacity (SBFHMI, SFFHMI and the H⁻ part of OPADD).

"""
    ylintp(x, xs, ys) -> y

Linear interpolation in the monotonic table `ys(xs)`, found by bisection, with linear extrapolation beyond the
ends (`YLINTP`). The table may be increasing or decreasing.
"""
function ylintp(x::Real, xs::AbstractVector{<:Real}, ys::AbstractVector{<:Real})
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
    sbfhmi(ν) -> σ

The bound-free cross-section of H⁻ in cm² at the frequency `ν` (Hz), from the tables of Mathisen after Wishart and
Broad and Reinhardt; zero below the threshold at 1642 nm (`SBFHMI`).
"""
function sbfhmi(ν::Real)
    ν > single(1.82365e14) || return 0.0
    ylintp(single(2.99792458e17) / ν, HMINUS_BF_WAVELENGTH, HMINUS_BF_CROSS) * single(1e-18)
end

const HMINUS_FF_LOGWAVE = log.(91.134 ./ HMINUS_FF_WAVELENGTH)
const HMINUS_FF_LOGCROSS = log.(HMINUS_FF_CROSS .* single(1e-26))

"""
    sffhmi(popi, ν, T) -> κ

The free-free absorption coefficient of H⁻ per unit electron density, corrected for stimulated emission, for
`popi` neutral hydrogen atoms per cm³ at frequency `ν` and temperature `T` (Bell and Berrington 1987, after
Kurucz; `SFFHMI`).
"""
function sffhmi(popi::Real, ν::Real, T::Real)
    conff = Float64(Float32(5040) * Float32(1.380658e-16))
    wavelog = log(single(2.99792458e17) / ν)
    fftt = map(1:length(HMINUS_FF_THETA)) do k
        conff * exp(ylintp(wavelog, HMINUS_FF_LOGWAVE, view(HMINUS_FF_LOGCROSS, k, :))) / HMINUS_FF_THETA[k]
    end
    ffth = ylintp(5040.0 / T, HMINUS_FF_THETA, fftt)
    ffth * popi / (1 - exp(-Constants.HK * ν / T))
end

"""
    hminus(ν, T, ne, ah) -> κ

The H⁻ bound-free and free-free absorption coefficient (OPADD with `iophmi > 0`) for `ah` neutral hydrogen atoms
per cm³, electron density `ne` and temperature `T` below 20000 K: the bound-free part follows from the
Saha equation of the ion, `ne ah 1.0353e-16 T^-3/2 exp(8762.9 / T) σ`.
"""
function hminus(ν::Real, T::Real, ne::Real, ah::Real)
    sb00 = 1.0353e-16 * (1 / T / sqrt(T)) * exp(8.7629e3 / T) * ah * ne
    sb00 * Float64(Float32(sbfhmi(ν))) + sffhmi(ah, ν, T) * ne
end
