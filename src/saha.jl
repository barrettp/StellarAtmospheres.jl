# LTE ionization balance and electron density, after `STATE` (MODE = 1) and `ELDENS` of TLUSTY.

"""
    saha(chemistry, id, T, ne) -> (q, qref, pfhyd)

Solve the Saha equations of all elements that are considered, at depth `id`, for temperature `T` and electron
density `ne`. Returns the total charge `q` per reference atom of all elements except the reference atom,
the charge `qref` of the reference atom, and the partition function `pfhyd` of neutral hydrogen (at least 2).
This is `STATE` with `MODE = 1`.

Pressure ionization lowers the highest level that is counted in the partition functions; the cutoff
quantum number is `2.154e4 (T / ne)^(1/4)`.
"""
function saha(c::Chemistry, id::Integer, T::Real, ne::Real)
    q, qref, pfhyd, _ = ionization(c, id, T, ne)
    (q, qref, pfhyd)
end

"""
    ionization(chemistry, id, T, ne) -> (q, qref, pfhyd, rr)

[`saha`](@ref) that also returns `rr[i, j]`, the number of atoms of element `i` in the neutral (`j = 1`) and
once ionized (`j = 2`) stage per atom of the reference element (`RR` of `STATE`). Stages that `STATE` does
not set at this temperature, because they are more than four stages below the dominant one, are `NaN`.
"""
function ionization(c::Chemistry, id::Integer, T::Real, ne::Real)
    th0, xmx0, fi0, trha = 5.0404e3, 2.154e4, 3.6113e1, 1.5
    thl0 = single(2.3025851)
    tln = log(T) * trha
    thet = th0 / T
    thl = thl0 * thet
    xmx = xmx0 * sqrt(sqrt(T / ne))
    q = qref = 0.0
    pfhyd = 2.0
    rr = zeros(length(c), 2)
    for i in 1:length(c)
        c.mode[i] == 0 && continue
        ion = c.stage[i]
        um = partition(i, 1, T, ne, xmx; irwin = c.irwin, table = c.irwintable)[1]
        i == 1 && (pfhyd = max(um, 2.0))
        ffi = zeros(ion)
        jmax = 1
        for j in 2:ion
            te = IONIZATION_ENERGY[i, j-1] * thl
            fi = fi0 + tln - te
            u = partition(i, j, T, ne, xmx * sqrt(Float64(j)); irwin = c.irwin, table = c.irwintable)[1]
            fi > -20 && (ffi[j] = exp(fi) * u / um / ne)
            ffi[j] > 1 && (jmax = j)
            um = u
        end
        rstage = fill(NaN, ion)
        rq = Float64(jmax - 1)
        rs = 1.0
        if jmax < ion
            r = 1.0
            for j in jmax+1:ion
                r *= ffi[j]
                rstage[j] = r
                rs += r
                rq += (j - 1) * r
            end
        end
        if jmax > 1
            r = 1.0
            for jj in 1:min(4, jmax - 1)
                j = jmax - jj
                r /= ffi[j+1]
                rstage[j] = r
                rs += r
                rq += (j - 1) * r
            end
        end
        x1 = c.abundance[i, id] / rs
        rstage[jmax] = 1.0
        rstage .*= x1
        for j in 1:min(ion, 2)
            rr[i, j] = rstage[j]
        end
        charge = rq / rs * c.abundance[i, id]
        i == c.reference ? (qref = charge) : (q += charge)
    end
    (q, qref, pfhyd, rr)
end

"""
    electrons(chemistry, id, T, N, anerel = 0) -> (ne, anerel, hydrogen, neutral, protons)

Electron density `ne` at depth `id` for temperature `T` and total particle density `N`, from the Saha
equations, charge conservation and particle conservation, by Newton-Raphson iteration (`ELDENS`). `anerel` is
the starting guess of `ne / N`, as TLUSTY carries it from one call to the next; 0 chooses a guess from `T`.
Returns the electron density, the converged `ne / N` to pass to the next call, the total hydrogen density,
the neutral hydrogen density and the proton density.

Valid for `T > 9000 K` without molecules; the H⁻, H₂ and H₂⁺ terms of the cool-atmosphere branch need the
Irwin partition functions and are not implemented yet.
"""
function electrons(c::Chemistry, id::Integer, T::Real, N::Real, anerel::Real = 0.0)
    equilibrium(c, id, T, N, anerel)[1:5]
end

# `electrons` with the stage fractions `rr` of the last Saha iteration as sixth value
function equilibrium(c::Chemistry, id::Integer, T::Real, N::Real, anerel::Real = 0.0)
    T > 9000 || throw(ArgumentError("electron density below 9000 K needs H⁻ and H₂, which are not implemented yet"))
    c.molecules > 0 && T < c.tmolim && throw(ArgumentError("molecular equilibrium is not implemented yet"))
    anerel <= 0 && (anerel = 0.5)
    thet = 5.0404e3 / T
    ln10 = single(2.30258509299405)
    qh0 = exp((single(15.38287) + 1.5 * log10(T) - single(13.595) * thet) * ln10) * 2
    ytot = c.ytot[id]
    ne = N * anerel
    ah = anh = qh = 0.0
    rr = zeros(length(c), 2)
    it = 0
    delne = 0.0
    while true
        it += 1
        q, _, pfhyd, rr = ionization(c, id, T, ne)
        qh = qh0 / pfhyd
        g2 = qh / ne
        a = 1 + g2
        d = g2
        if it == 1
            f1 = 1 / a
            fe = d / a + q
            ah = ne / fe
            anh = ah * f1
        end
        ae = anh / ne
        r = [ytot 0.0 1.0
             -q -d 1+ae*g2
             -1.0 a -ae*g2]
        s = [N - ne - ytot * ah, anh * d + q * ah - ne, ah - anh * a]
        p = r \ s
        ah += p[1]
        anh += p[2]
        delne = p[3]
        ne += delne
        ne <= 0 && (ne = 1e-6 * N)
        (abs(delne / ne) > 1e-3 && it <= 10) || break
    end
    (ne, ne / N, ah, anh, anh / ne * qh, rr)
end
