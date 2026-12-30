# LTE ionization balance and electron density, after `STATE` (MODE = 1) and `ELDENS` of TLUSTY.

"""
    balance(abundances, id, T, ne) -> (q, qref, pfhyd)

Solve the Saha equations of all elements that are considered, at depth `id`, for temperature `T` and electron
density `ne`. Returns the total charge `q` per reference atom of all elements except the reference atom,
the charge `qref` of the reference atom, and the partition function `pfhyd` of neutral hydrogen (at least 2).
This is `STATE` with `MODE = 1`.

Pressure ionization lowers the highest level that is counted in the partition functions; the cutoff
quantum number is `2.154e4 (T / ne)^(1/4)`.
"""
function balance(c::Abundances, id::Integer, T::Real, ne::Real)
    q, qref, pfhyd, _ = ionize(c, id, T, ne)
    (q, qref, pfhyd)
end

const ELECTRON_FLOOR = 1e-6                                      # ne / N after an iteration that gives a negative electron density
# the relative change of ne that ends the iteration of the equation of state, and the iterations after which it ends
# anyway. TLUSTY 208 stops while ne can still be 3e-4 off, which the finite differences of convection magnify
persist(::Behaviour) = (1e-6, 50)
persist(::Tlusty208) = (1e-3, 10)

"""
    ionize(abundances, id, T, ne; explicit = true, extrapolate = false) -> (q, qref, pfhyd, rr)

[`balance`](@ref) that also returns `rr[i, j]`, the number of atoms of element `i` in the neutral (`j = 1`) and
once ionized (`j = 2`) stage per atom of the reference element (`RR` of `STATE`). Stages that `STATE` does
not set at this temperature, because they are more than four stages below the dominant one, are `NaN`. With
`explicit = false` the elements with explicit levels are left out, as in the linearized charge conservation, and
`extrapolate` is that of [`partition`](@ref).
"""
function ionize(c::Abundances, id::Integer, T::Real, ne::Real; explicit::Bool = true, extrapolate::Bool = false)
    K = constants()
    th0, xmx0, fi0, trha = K.THETA, HM_XMAX, 3.6113e1, 1.5
    thl0 = K.LN10
    tln = log(T) * trha
    thet = th0 / T
    thl = thl0 * thet
    xmx = xmx0 * sqrt(sqrt(T / ne))
    q = qref = 0.0
    pfhyd = 2.0
    rr = zeros(length(c), 2)
    for i in 1:length(c)
        (c.mode[i] == 0 || (!explicit && c.mode[i] == 2)) && continue
        ion = c.stage[i]
        um = partition(i, 1, T, ne, xmx; irwin = c.irwin, table = c.irwintable, extrapolate)[1]
        i == 1 && (pfhyd = max(um, 2.0))
        ffi = zeros(ion)
        jmax = 1
        for j in 2:ion
            te = ELEMENTS[i].χ[j-1] * thl
            fi = fi0 + tln - te
            u = partition(i, j, T, ne, xmx * sqrt(Float64(j)); irwin = c.irwin, table = c.irwintable, extrapolate)[1]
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
        x1 = c.nominal[i, id] / rs
        rstage[jmax] = 1.0
        rstage .*= x1
        for j in 1:min(ion, 2)
            rr[i, j] = rstage[j]
        end
        charge = rq / rs * c.nominal[i, id]
        i == c.reference ? (qref = charge) : (q += charge)
    end
    (q, qref, pfhyd, rr)
end

const SYNSPEC_XMAX = 2.145e4                                     # STATE of Synspec has this where TLUSTY has 2.154e4
const BOLTZMANN_INVERSE = 11605.0                                # K per eV, as STATE of Synspec has it

# the cutoff quantum number over (T / ne)^(1/4)
delimit(::Behaviour) = HM_XMAX
delimit(::Tlusty) = SYNSPEC_XMAX

const SPECTRAL_STAGES = 9                                        # that Synspec counts for an element (MION0)

"""
    ionize(atom, stages, T, ne; table = nothing) -> SVector

The number of atoms in each of the first `stages` ionization stages of the element `atom`, over the partition function
of the stage, per atom of the element (`RR` of `STATE` of Synspec), for temperature `T` and electron density `ne`.
Unlike `STATE` of TLUSTY, this takes every stage and lowers the ionization potentials. With the `table` of Irwin it
takes the partition functions of Irwin of the neutral and once ionized atoms below 16000 K, as Synspec does.
"""
function ionize(atom::Integer, stages::Integer, T::Real, ne::Real; table::Union{Nothing,IrwinTable} = nothing)
    1 <= stages <= SPECTRAL_STAGES || throw(ArgumentError("an element has from 1 to $SPECTRAL_STAGES stages here"))
    K = constants()
    xmx = delimit(behaviour()) * sqrt(sqrt(T / ne))
    tln = log(T) * 1.5
    lowering = K.EH / (xmx * xmx) / (K.BOLTZMANN * T)
    u = MVector{SPECTRAL_STAGES,Float64}(undef)
    irwin = table !== nothing
    u[1] = partition(atom, 1, T, ne, xmx; irwin, table)[1]
    ffi = zeros(MVector{SPECTRAL_STAGES,Float64})               # the ratio of the atoms of a stage and the one below
    dominant = 1
    for j in 2:stages
        u[j] = partition(atom, j, T, ne, xmx * sqrt(Float64(j)); irwin, table)[1]
        fi = 3.6113e1 + tln - BOLTZMANN_INVERSE / T * ELEMENTS[atom].χ[j-1] + lowering * (j - 1)
        ffi[j] = exp(fi) * u[j] / u[j-1] / ne
        ffi[j] > 1 && (dominant = j)
    end
    r = zeros(MVector{SPECTRAL_STAGES,Float64})                 # atoms over those of the dominant stage
    r[dominant] = 1.0
    for j in dominant+1:stages
        r[j] = r[j-1] * ffi[j]
    end
    for j in dominant-1:-1:1
        r[j] = r[j+1] / ffi[j+1]
    end
    total = sum(r)
    SVector(ntuple(j -> j <= stages ? r[j] / total / u[j] : 0.0, Val(SPECTRAL_STAGES)))
end

"""
    neutralize(abundances, id, T, N, anerel = 0) -> (ne, anerel, hydrogen, neutral, protons)

Electron density `ne` at depth `id` for temperature `T` and total particle density `N`, from the Saha
equations, charge conservation and particle conservation, by Newton-Raphson iteration (`ELDENS`). `anerel` is
the starting guess of `ne / N`, as TLUSTY carries it from one call to the next; 0 chooses a guess from `T`.
Returns the electron density, the converged `ne / N` to pass to the next call, the total hydrogen density,
the neutral hydrogen density and the proton density.

Below 9000 K the negative hydrogen ion, the hydrogen molecule and its ion take part in the balance of hydrogen
(this needs the Irwin partition functions of H and H₂).

With `molecules = true` and below `Tmolecules` the equilibrium is that of [`associate`](@ref), to which the guess of the
pressures `pressures` is passed; the total hydrogen density is then that of hydrogen with the mass of the gas.
"""
function neutralize(c::Abundances, id::Integer, T::Real, N::Real, anerel::Real = 0.0; pressures = nothing)
    molecular(c, T) || return equilibrate(c, id, T, N, anerel)[1:5]
    gas = react(c, id, T, N, anerel; pressures)
    (gas.elec, gas.elec / N, gas.dens / (c.wmy[id] * constants().HMASS), gas.atoms[1], gas.ions[1])
end

# the equilibrium with molecules from the starting guess `anerel` of ne / N
react(c::Abundances, id::Integer, T::Real, N::Real, anerel::Real; pressures = nothing) =
    associate(c, id, T, N, N * (anerel <= 0 ? presume(T) : anerel); pressures)

# the first guess of ne / N at the temperature T (ELDENS)
presume(T::Real) = T < 4000 ? 1e-6 : T < 5000 ? 1e-5 : T < 5500 ? 1e-4 : T < 6000 ? 1e-3 : T < 7000 ? 1e-2 :
                   T < 8000 ? 0.1 : T < 9000 ? 0.4 : 0.5

"A mass density (g cm⁻³), to solve for the electron density at fixed density instead of fixed particle number."
struct Density{T<:Real}
    ρ::T
end

const DENSITY_TOLERANCE = 1e-5
const DENSITY_ITERATIONS = 30

"""
    neutralize(c::Abundances, id, T, Density(ρ), anerel) -> (N, ne, anerel)

The particle density `N`, electron density and `ne / N` of a gas of mass density `ρ` at temperature `T` (`RHONEN`):
the mean mass per particle is iterated together with the electron density.
"""
function neutralize(c::Abundances, id::Integer, T::Real, d::Density, anerel::Real; pressures = nothing)
    hmass = constants().HMASS
    μ = c.wmm[id] * (1 - anerel) / hmass          # mass per particle in units of that of hydrogen
    N = ne = 0.0
    for it in 1:DENSITY_ITERATIONS
        N = d.ρ / μ / hmass
        guess, previous = anerel * N, μ
        ne, anerel, ah = neutralize(c, id, T, N, anerel; pressures)
        μ = c.wmy[id] * ah / N
        abs((ne - guess) / guess) < DENSITY_TOLERANCE && abs((μ - previous) / previous) < DENSITY_TOLERANCE && break
    end
    N, ne, anerel
end

# `neutralize` with the stage fractions `rr` of the last Saha iteration as sixth value, and the number density,
# partition function and logarithmic derivative of H₂ as seventh
function equilibrate(c::Abundances, id::Integer, T::Real, N::Real, anerel::Real = 0.0; extrapolate::Bool = false)
    anerel <= 0 && (anerel = presume(T))
    K = constants()
    thet = K.THETA / T
    ln10 = K.LN10
    qh0 = exp((HYDROGEN_SAHA[1] + 1.5 * log10(T) - HYDROGEN_SAHA[2] * thet) * ln10) * 2
    ytot = c.ytot[id]
    cool = T <= 9000
    qmi = qp = q2 = uh2 = duh2 = 0.0
    if cool
        table = c.irwintable
        table === nothing && throw(ArgumentError("the electron density below 9000 K needs the Irwin partition functions: give `dir` with data/irwin_bc.dat to `compose`"))
        qmi = K.SAHA / 2 / T / sqrt(T) * exp(HMINUS_EOS_K / T)
        qp = K.BOLTZMANN * T * exp((H2PLUS_SAHA[1] + thet * (H2PLUS_SAHA[2] + thet * (H2PLUS_SAHA[3] -
             H2PLUS_SAHA[4] * thet))) * ln10)
        uh = max(partition(table, 1, 1, T)[1], 2.0)
        uh2, duh2 = partition(table, 2, T)
        q2 = H2_SAHA / (T * sqrt(T)) * uh2 / uh / uh * exp(H2_DISSOCIATION_K / T)
    end
    ne = N * anerel
    ah = anh = qh = 0.0
    rr = zeros(length(c), 2)
    it = 0
    delne = 0.0
    tolerance, iterations = persist(behaviour())
    while true
        it += 1
        q, _, pfhyd, rr = ionize(c, id, T, ne; extrapolate)
        qh = qh0 / pfhyd
        g2 = qh / ne
        g3 = qmi * ne
        a = 1 + g2 + g3
        d = g2 - g3
        if it == 1
            if T > 9000
                f1 = 1 / a
                fe = d / a + q
                ah = ne / fe
                anh = ah * f1
            elseif T > 4000
                e = g2 * qp / q2
                b = 2 * (1 + e)
                gg = ne * q2
                c1 = b * (gg * b + a * d) - e * a * a
                c2 = a * (2 * e + b * q) - d * b
                c3 = -e - b * q
                f1 = (sqrt(c2 * c2 - 4 * c1 * c3) - c2) * 0.5 / c1
                fe = f1 * d + e * (1 - a * f1) / b + q
                ah = ne / fe
                anh = ah * f1
            else
                c1 = q2 * (2 * ytot - 1)
                c2 = ytot
                c3 = -N
                anh = (sqrt(c2 * c2 - 4 * c1 * c3) - c2) * 0.5 / c1
                ah = anh * (1 + 2 * anh * q2)
                c1 = 1 + qmi * anh
                c2 = -q * ah
                c3 = -qh * anh
                ne = (sqrt(c2 * c2 - 4 * c1 * c3) - c2) * 0.5 / c1
            end
        end
        ae = anh / ne
        gg = ae * qp
        e = anh * q2
        b = anh * qmi
        r = [ytot 0.0 1.0
             -q -d-2*gg 1+b+ae*(g2+gg)
             -1.0 a+4*(e+gg) b-ae*(g2+2*gg)]
        s = [N - ne - ytot * ah, anh * (d + gg) + q * ah - ne, ah - anh * (a + 2 * (e + gg))]
        p = r \ s
        ah += p[1]
        anh += p[2]
        delne = p[3]
        ne += delne
        ne <= 0 && (ne = ELECTRON_FLOOR * N)
        (abs(delne / ne) > tolerance && it <= iterations) || break
    end
    (ne, ne / N, ah, anh, anh / ne * qh, rr, (anh * anh * q2, uh2, duh2))
end
