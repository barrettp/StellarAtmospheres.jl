# Hummer and Mihalas (1988) occupation probability: the coefficients P1 to P5, the constants of Q(β), the field
# constant and the coefficient of the maximum principal quantum number
const HM_P = (degrade(0.1402), degrade(0.1285), 1.0, degrade(3.15), 4.0)
const HM_TKN = degrade(3.01)
const HM_CKN = degrade(5.33333333)
const HM_CB0 = 8.59e14
const HM_F23 = degrade(-2 / 3)
const HM_A = degrade(0.09)
const HM_XMAX = 2.154e4
const HM_SPHERE = 4.189           # 4π/3, the volume of the sphere of a perturbing neutral
const HM_RADIUS = 5.29e-9         # the Bohr radius of TLUSTY, in cm
const HM_SYNTHESIS = 5.29177e-9   # that of SYNSPEC, which is also the right one

# The probability that the neutrals, of density `perturbers`, leave a level n of an ion of charge z: the radius of the
# level and that of a neutral in its ground level fill the volume that no perturber may enter (Hummer and Mihalas 1988).
# TLUSTY 3.02 and SYNSPEC 2.01 take for every ion the radius of hydrogen's level; 208 and Synspec 54 have no such term
survive(::Behaviour, ::Type{<:Program}, n::Real, z::Real, perturbers::Real) =
    exp(-4π / 3 * perturbers * (HM_SYNTHESIS * (1 + n * n / z))^3)
survive(::Tlusty208, ::Type{<:Program}, n::Real, z::Real, perturbers::Real) = 1.0
# WNSTOR writes the volume in double precision for hydrogen, the function WN in single for the other ions
survive(b::Tlusty302, ::Type{Structure}, n::Real, z::Real, perturbers::Real) =
    exp(-(z == 1 ? HM_SPHERE : spell(b, HM_SPHERE)) * perturbers * (HM_RADIUS * (1 + n * n))^3)
survive(b::Tlusty302, ::Type{<:Synthesis}, n::Real, z::Real, perturbers::Real) =
    exp(-spell(b, HM_SPHERE) * perturbers * (spell(b, HM_SYNTHESIS) * (1 + n * n))^3)

# the elements whose neutrals perturb: H and He, of which TLUSTY 3.02 takes H alone
perturbing(::Behaviour, ::Type{<:Program}) = (1, 2)
perturbing(::Tlusty302, ::Type{Structure}) = (1,)

"""
    perturb(program, atoms, populations) -> density
    perturb(program, atoms, model, id) -> density

The number density of the neutral atoms that dissolve the levels of others, for [`weigh`](@ref): that of the ground
levels of H I and He I among the explicit levels, for `program` [`Structure`](@ref) (TLUSTY) or [`Synthesis`](@ref)
(SYNSPEC). TLUSTY 3.02 counts H I only. 0 without such levels, or for a model without populations.
"""
function perturb(program::Type{<:Program}, atoms::Atoms, populations::AbstractVector)
    elements = perturbing(behaviour(), program)
    sum(ion -> ion.iz == 1 && ion.atom in elements ? populations[ion.nfirst] : 0.0, atoms.ions; init = 0.0)
end

# Occupation probabilities, Saha-Boltzmann factors and LTE populations of the explicit levels,
# after WNSTOR, SABOLF and STEQEQ (with LTE = .TRUE.) of TLUSTY.

"""
    occupy(ne, T; bergfc = 1.0, perturbers = 0.0, program = Structure) -> (wnhint, a)

Occupation probabilities `wnhint[n]` of the hydrogenic levels `n = 1:MAXLEVEL` (Hummer and Mihalas 1988, eqs. 4.26
and 4.39, with an approximate `Q(β)` by Hummer), for electron density `ne` and temperature `T`, together with
the correlation parameter `a`. `bergfc` scales the microfield parameter. `perturbers` is the density of the neutrals of
[`perturb`](@ref), which dissolve levels too, as `program` takes them. This is the first part of `WNSTOR`.
"""
function occupy(ne::Real, T::Real; bergfc::Real = 1.0, perturbers::Real = 0.0, program::Type{<:Program} = Structure)
    b = behaviour()::Union{Corrected,Tlusty302,Tlusty208}
    p1, p2, p3, p4, p5 = HM_P
    tkn, ckn, cb0, f23 = HM_TKN, HM_CKN, HM_CB0, HM_F23
    cb = cb0 * bergfc
    a = HM_A * exp((1 / 6) * log(ne)) / sqrt(T)
    x = exp(p4 * log(1 + p3 * a))
    c1 = p1 * x                                   # z = 1: the term with (z - 1) vanishes
    c2 = p2 * x
    beta0 = cb * exp(f23 * log(ne))
    wnhint = zeros(MAXLEVEL)
    for n in 1:MAXLEVEL
        xn = Float64(n)
        xkn = xn <= tkn ? 1.0 : (xn1 = 1 / (xn + 1); ckn * xn * xn1 * xn1)
        xi2 = 1 / (xn * xn)
        beta = beta0 * xkn * xi2 * xi2
        f = (c1 * beta * beta * beta) / (1 + c2 * beta * sqrt(beta))
        wnhint[n] = f / (1 + f) * survive(b, program, xn, 1, perturbers)
    end
    wnhint, a
end

"""
    occupy(xn, a, ne, z; bergfc = 1.0, perturbers = 0.0, program = Structure) -> w

Occupation probability of the hydrogenic level with real quantum number `xn` of an ion of charge `z` (function
`WN`), for correlation parameter `a`.
"""
function occupy(xn::Real, a::Real, ne::Real, z::Real; bergfc::Real = 1.0, perturbers::Real = 0.0,
                  program::Type{<:Program} = Structure)
    p1, p2, p3, p4, p5 = HM_P
    tkn, ckn, cb0, f23 = HM_TKN, HM_CKN, HM_CB0, HM_F23
    cb = cb0 * bergfc
    xkn = xn <= tkn ? 1.0 : (xn1 = 1 / (xn + 1); ckn * xn * xn1 * xn1)
    beta = cb * z * z * z * xkn / (xn * xn * xn * xn) * exp(f23 * log(ne))
    x = exp(p4 * log(1 + p3 * a))
    c1 = p1 * (x + p5 * (z - 1) * a * a * a)
    c2 = p2 * x
    f = (c1 * beta * beta * beta) / (1 + c2 * beta * sqrt(beta))
    f / (1 + f) * survive(behaviour()::Union{Corrected,Tlusty302,Tlusty208}, program, xn, z, perturbers)
end

"""
    weigh(atoms, ne, T; bergfc = 1.0, iron = nothing, depth = 0, perturbers = 0.0, program = Structure) -> (wop, wnhint)

Occupation probabilities `wop` of the explicit levels (the rest of `WNSTOR`): hydrogenic levels (`Occupation`)
get the occupation probability of their quantum number, merged and other levels get 1. The superlevels of the
iron-peak ions get 1 too, as in LTE, unless the `iron` sections of the lines (see [`blanket`](@ref)) are given: then they
get those that `blanket` made for the model, at `depth`. Levels of those ions that the data file leaves without the
code of superlevels (`IFWOP = 2`) keep 1. `perturbers` and `program` are those of [`occupy`](@ref).
"""
function weigh(atoms::Atoms, ne::Real, T::Real; bergfc::Real = 1.0, iron::Union{Nothing,IronSections} = nothing,
               depth::Integer = 0, perturbers::Real = 0.0, program::Type{<:Program} = Structure)
    wnhint, a = occupy(ne, T; bergfc, perturbers, program)
    wop = ones(length(atoms.levels))
    for (i, l) in enumerate(atoms.levels)
        l.mode isa Occupation || continue
        z = atoms.ions[l.ion].iz
        wop[i] = z == 1 ? wnhint[l.n] : occupy(Float64(l.n), a, ne, Float64(z); bergfc, perturbers, program)
    end
    if iron !== nothing && depth > 0
        for (k, w) in iron.wop
            ion = atoms.ions[k]
            for (i, level) in enumerate(ion.nfirst:ion.nlast)
                atoms.levels[level].mode isa Superlevel && (wop[level] = w[i, depth])   # the others have 1
            end
        end
    end
    wop, wnhint
end

# TLUSTY 3.02 leaves every upper sum zero: `SABOLF` skips them for each ion, by a test that always holds
completes(::Behaviour) = true
completes(::Tlusty302) = false

"""
    balance(atoms, ne, T, wnhint) -> (sbf, usum, g, dusumdT, dusumdne)

Saha-Boltzmann factors `sbf` of the explicit levels, the upper sums `usum` of each explicit ion (the Saha-Boltzmann
sum over the levels above the last explicit one), and the statistical weights `g`, which differ from the
input ones for merged levels (`MergedLevel`), and the derivatives of the upper sums with respect to the temperature
and the electron density: subroutine `SABOLF`.
"""
function balance(atoms::Atoms, ne::Real, T::Real, wnhint::AbstractVector)
    K = constants()
    uh, cmax, ccon = 1.5, HM_XMAX, K.SAHA
    tk = K.BOLTZMANN * T
    sqt = sqrt(T)
    xmax = cmax * sqrt(sqrt(T / ne))
    con = ccon / T / sqt
    levels = atoms.levels
    R = promote_type(typeof(float(ne)), typeof(float(T)), eltype(wnhint))
    g = R[l.g for l in levels]
    sbf = zeros(R, length(levels))
    usum = zeros(R, length(atoms.ions))
    dusumdT, dusumdne = zeros(R, length(atoms.ions)), zeros(R, length(atoms.ions))
    for (k, ion) in enumerate(atoms.ions)
        qz = Float64(ion.iz)
        cfn = con / g[ion.nnext]
        ssbf = dssbf = 0.0                          # the sum of the factors and its temperature derivative
        nlst = ion.nlast
        nl1up = !(levels[nlst].mode isa MergedLevel) ? levels[nlst].n + 1 : levels[nlst].n
        for i in ion.nfirst:ion.nlast
            if levels[i].mode isa MergedLevel
                e = K.EH * qz * qz / tk
                sum = 0.0
                for j in nl1up:MAXLEVEL
                    xi = Float64(j * j)
                    sum += xi * exp(e / xi) * wnhint[j]
                end
                g[i] = sum * 2
            end
            x = min(levels[i].E / tk, 110.0)
            sbf[i] = cfn * g[i] * exp(x)
            ssbf += sbf[i]
            dssbf -= sbf[i] * (uh + levels[i].E / tk) / T
        end
        levels[nlst].mode isa MergedLevel && continue
        completes(behaviour())::Bool || continue
        if ion.iz == 0
            continue                                # explicit H⁻ has no upper sum
        elseif ion.iupsum == 0                      # exact: partition function of the ion
            xmx = xmax * sqrt(qz)
            u, du, dun = partition(ion.atom, ion.iz, T, ne, xmx; irwin = atoms.irwin, table = atoms.irwintable)
            ee = min(levels[ion.nfirst].E / tk, 110.0)
            cfe = cfn * exp(ee)
            us = cfe * u - ssbf
            xx = (ssbf - sbf[ion.nfirst]) / sbf[ion.nfirst]
            if us < 0 || ee >= 109 || xx < 1e-7
                us = 0.0
            else
                dusumdT[k] = cfe * (du - u / T * (uh + ee)) - dssbf
                dusumdne[k] = cfe * dun
            end
            usum[k] = us
        elseif ion.iupsum > 0                       # a fixed number of hydrogenic upper levels
            e = K.EH * qz * qz / tk
            sum = dsum = 0.0
            for j in levels[nlst].n+1:ion.iupsum
                xi = Float64(j * j)
                f = xi * exp(e / xi)
                sum += f
                dsum -= f * (uh + e / xi) / T
            end
            usum[k] = sum * con * 2
            dusumdT[k] = dsum * con * 2
        else                                        # occupation probability form
            e = K.EH * qz * qz / tk
            sum = dsum = 0.0
            for j in levels[nlst].n+1:MAXLEVEL
                xi = Float64(j * j)
                f = xi * exp(e / xi) * wnhint[j]
                sum += f
                dsum -= f * (uh + e / xi) / T
            end
            usum[k] = sum * con * 2
            dusumdT[k] = dsum * con * 2
        end
    end
    sbf, usum, g, dusumdT, dusumdne
end

# the perturbers of new populations: TLUSTY takes those of the populations before them; a first pass without any gives
# the ground levels of the new ones closely enough
presume(::Tlusty, before::Real, atoms::Atoms, abund::Abundances, id, ne, T, heavy; bergfc::Real) = before
presume(::Behaviour, before::Real, atoms::Atoms, abund::Abundances, id, ne, T, heavy; bergfc::Real) =
    perturb(Structure, atoms, populate(atoms, abund, id, ne, T, heavy; bergfc, occupation = weigh(atoms, ne, T; bergfc)))

"""
    populate(atoms, abundances, id, ne, T, heavy; bergfc = 1.0, popzer = 1e-20, perturbers = 0.0) -> Vector

LTE populations of the explicit levels at depth `id`, for electron density `ne`, temperature `T` and density
`heavy` of the particles other than electrons. Within an atom the populations follow from the Saha-Boltzmann
factors, and are normalized so that all levels, including the upper sums, add up to the abundance of the atom.
`occupation` is that of [`weigh`](@ref), which TLUSTY can have at an earlier electron density. `perturbers` is the
neutral density of the populations that the depth had before, which TLUSTY takes; `Corrected()` takes that of these.
Populations below `popzer` of the atom's total are set to zero, together with the levels of an ion below a
zero one, as `STEQEQ` does at the start of a model (`ITER = 0`).
"""
function populate(atoms::Atoms, abund::Abundances, id::Integer, ne::Real, T::Real, heavy::Real;
                     bergfc::Real = 1.0, popzer::Real = 1e-20, perturbers::Real = 0.0,
                     occupation = weigh(atoms, ne, T; bergfc, perturbers = presume(behaviour(), perturbers, atoms,
                                                                                  abund, id, ne, T, heavy; bergfc)))
    wop, wnhint = occupation
    sbf, usum, _ = balance(atoms, ne, T, wnhint)
    pop = zeros(length(atoms.levels))
    for atom in unique(i.atom for i in atoms.ions)
        ions = [(k, i) for (k, i) in enumerate(atoms.ions) if i.atom == atom]
        top = last(ions)[2].nnext
        rel = zeros(length(atoms.levels))
        rel[top] = 1.0
        for (_, ion) in Iterators.reverse(ions), i in ion.nfirst:ion.nlast
            rel[i] = ne * sbf[i] * wop[i] * rel[ion.nnext]
        end
        first = ions[1][2].nfirst
        total = sum(rel[first:top]) + sum(ne * usum[k] * rel[i.nnext] for (k, i) in ions)
        popm = heavy / abund.ytot[id] * abund.abundance[atom, id]
        pop[first:top] .= popm .* rel[first:top] ./ total
        small = pop[first:top] ./ popm .< popzer
        view(pop, first:top)[small] .= 0.0
        # a zero level also empties the ion below it
        ref = first - 1 + argmax(pop[first:top])
        for i in ref:-1:first
            if pop[i] == 0
                k = findfirst(((_, ion),) -> ion.nnext == i, ions)
                k === nothing || (ion = ions[k][2]; pop[ion.nfirst:ion.nlast] .= 0.0)
            end
        end
    end
    pop
end
