# The equilibrium of atoms, ions and molecules of a cool gas (MOLEQ and RUSSEL of TLUSTY, after the programs of Tsuji):
# the fictitious pressures of the elements and the pressure of the electrons satisfy the equations of dissociation and
# ionization, the conservation of each element relative to hydrogen, and charge conservation.

const EQUILIBRIUM_ELEMENTS = 92                     # hydrogen to uranium (NMETAL)
const ELECTRON = 99                                 # the element number of the electron in the molecule data
const ELECTRON_MASS = degrade(5.486e-4)             # in units of the hydrogen mass, as the other atomic weights
const HMINUS_MOLECULE, H2_MOLECULE = 1, 2           # their places in the molecule data

# RUSSEL
const RUSSELL_THETA = degrade(5040.4)               # θ = 5040.4 / T
const RUSSELL_BOLTZMANN = degrade(1.38054e-16)
const RUSSELL_LN10 = degrade(4.3426e-1)             # log10(e) as RUSSEL has it
const RUSSELL_HMINUS = degrade(1.0353e-16)          # Saha constant of H⁻
const PARTITION_FACTOR = degrade(6.667343e-1)
const H2_CONSTANT = (degrade(0.1196952e-2), degrade(-0.2125713e-1), degrade(0.1545253), degrade(-0.5161452e1),
                     degrade(0.1277356e2))          # log10 of the dissociation constant of H₂, a polynomial in θ
const HOT_THETA = 0.6                               # below this θ hydrogen is taken as atoms and ions only
const WEAK_DISSOCIATION = 0.1
const HYDROGEN_TOLERANCE = degrade(5.0e-5)
const HYDROGEN_ITERATIONS = 50
const FICTITIOUS_FLOOR = 1e-70                        # dyn cm⁻², the smallest fictitious pressure
const EQUILIBRIUM_ITERATIONS = 3000                 # NIMAX

# MOLEQ
const MOLEQ_LN10 = degrade(4.342945e-1)             # log10(e) as MOLEQ has it
const MOLEQ_THETA = 5040.0
const MOLEQ_SAHA = degrade(1.87840e20)
const ENTROPY_CONSTANT = degrade(103.973)
const EV_ERG = degrade(1.6018e-12)
const H2_BINDING = degrade(4.476)                   # eV
const DENSEST_UNCOUNTED = -20.0                     # log10 of the pressure below which a molecule is left out

"""
    Program

Whose molecular equilibrium [`associate`](@ref) finds: that of the structure of a model ([`Structure`](@ref), TLUSTY) or
that of a spectrum ([`Synthesis`](@ref), Synspec).
"""
abstract type Program end

"""
    Structure()

The equilibrium of the structure of a model, TLUSTY's: elements that the input does not name have a trace of their solar
abundance.
"""
struct Structure <: Program end

"""
    Synthesis(abundances)

The equilibrium of a spectrum, Synspec's, with the `abundances` of all 92 elements relative to hydrogen.
"""
struct Synthesis{V<:AbstractVector{<:Real}} <: Program
    abundances::V
    function Synthesis(abundances::V) where {V<:AbstractVector{<:Real}}
        length(abundances) == EQUILIBRIUM_ELEMENTS ||
            throw(DimensionMismatch("a spectrum needs the abundances of $EQUILIBRIUM_ELEMENTS elements"))
        new{V}(abundances)
    end
end

# the relative change of all pressures, summed, that ends the iterations; TLUSTY stops far from the solution, as each
# step is only half of the Newton step
tolerance(::Tlusty208, ::Structure) = degrade(0.001)
tolerance(::Tlusty208, ::Synthesis) = degrade(1.0e-5)
tolerance(::Corrected, ::Program) = 1e-10

# the helium atoms per hydrogen atom in the first guess of the pressure of hydrogen, which stands for all other elements.
# Synspec takes helium alone, but its gas has the others too
helium(::Behaviour, ::Structure, c::Abundances, k::Integer) = c.ytot[k] - 1
helium(::Behaviour, p::Synthesis, c::Abundances, k::Integer) = sum(view(p.abundances, 2:EQUILIBRIUM_ELEMENTS))
helium(::Tlusty208, p::Synthesis, c::Abundances, k::Integer) = p.abundances[2] / p.abundances[1]

"""
    Mixture

A gas in the equilibrium of [`associate`](@ref): the electron density `elec` (cm⁻³), the mass density `dens` of the
nuclei (g cm⁻³), the mean mass per particle `mass` in hydrogen masses, the number densities of the neutral `atoms`, of
the once and twice ionized `ions` and `doubles` (all by atomic number) and of the `molecules` (in the order of the
table) with their partition functions `partitions` (Irwin's, or those from their dissociation constants), and the
internal `energy` and `entropy` per unit volume. Under `Tlusty208()` the doubly ionized atoms are not
part of `dens`, `mass`, `energy` and `entropy`, and molecules of negligible pressure are zero where TLUSTY keeps the
densities of an earlier call.
"""
struct Mixture
    elec::Float64
    dens::Float64
    mass::Float64
    atoms::MVector{EQUILIBRIUM_ELEMENTS,Float64}
    ions::MVector{EQUILIBRIUM_ELEMENTS,Float64}
    doubles::MVector{EQUILIBRIUM_ELEMENTS,Float64}
    molecules::Vector{Float64}
    partitions::Vector{Float64}
    energy::Float64
    entropy::Float64
end

Base.show(io::IO, m::Mixture) = print(io, "Mixture(elec = ", m.elec, ", dens = ", m.dens, ")")

# TLUSTY takes the abundances and the helium of one depth for all, those of its first call, which is at the surface
composition(::Tlusty208, id::Integer) = 1
composition(::Corrected, id::Integer) = id

# TLUSTY starts from the pressures of its last call, which are those of `pressures`; without them it starts from nothing
initialize!(::Tlusty208, P, fictitious) = fill!(P, FICTITIOUS_FLOOR)
initialize!(::Corrected, P, fictitious) = P .= max.(fictitious, FICTITIOUS_FLOOR)

# the mass in the translational partition function of the electron; TLUSTY leaves the mass of the last element there,
# which is uranium
electronmass(::Tlusty208) = ELEMENTS[EQUILIBRIUM_ELEMENTS].weight
electronmass(::Corrected) = ELECTRON_MASS

# TLUSTY counts a doubly ionized atom as one charge, and so does Synspec
multiplicity(::Tlusty208) = 1
multiplicity(::Corrected) = 2

# What the positive molecular ions, of the pressure p, add to the square of the electron pressure. TLUSTY drops them (it
# sums their pressure, SPNPLU, and does not use it); Synspec adds the pressure without the electron pressure
cationic(::Tlusty208, ::Structure, p::Real, pe::Real) = 0.0
cationic(::Tlusty208, ::Synthesis, p::Real, pe::Real) = p
cationic(::Corrected, ::Program, p::Real, pe::Real) = p * pe

# TLUSTY leaves the doubly ionized atoms out of the particles, the mass, the energy and the entropy (ANION2, which
# nothing reads)
counts(::Tlusty208) = false
counts(::Corrected) = true

# the term of the internal degrees of freedom in the entropy of one particle; TLUSTY multiplies d ln u / d ln T by k T²
internal(::Tlusty208, dulog::Real, T::Real) = constants().BOLTZMANN * T * T * dulog
internal(::Corrected, dulog::Real, T::Real) = dulog

# the fictitious pressure of hydrogen (atoms, molecules and protons together) from the gas pressure, with helium `heh`
function hydrogenpressure(θ::Real, pg::Real, heh::Real, hkp::Real, dhh::Real)
    ph = if θ < HOT_THETA
        pph = sqrt(hkp * (pg / (1 + heh) + hkp)) - hkp
        pph^2 / hkp
    elseif pg / dhh <= WEAK_DISSOCIATION
        pg / (1 + heh)
    else
        0.5 * (sqrt(dhh * (dhh + 4 * pg / (1 + heh))) - dhh)
    end
    u = (1 + 2 * heh) / dhh
    q = 1 + heh
    r = (2 + heh) * sqrt(hkp)
    x = sqrt(ph)
    xr = x
    for it in 1:HYDROGEN_ITERATIONS+1
        f = ((u * x^2 + q) * x + r) * x - pg
        df = 2 * (2 * u * x^2 + q) * x + r
        xr = x - f / df
        abs((x - xr) / xr) > HYDROGEN_TOLERANCE || break
        x = xr
    end
    ph = xr^2
    ph + 2 * ph^2 / dhh + sqrt(hkp * ph)
end

# Solve for the fictitious pressures `P` of the elements and the electron pressure `pe` (RUSSEL), at the gas pressure
# `pg`, from the guesses in `P` and `pe`; `partial` receives the pressures of the molecules
function russell!(P, partial::AbstractVector, table::MoleculeTable, c::Abundances, irwin::IrwinTable, xkp, xk2,
                  program::Program, k::Integer, T::Real, pg::Real, pe::Real, fresh::Bool)
    b = behaviour()::Union{Corrected,Tlusty208}
    θ = RUSSELL_THETA / T
    tk = 1 / (T * RUSSELL_BOLTZMANN)
    logk = [evalpoly(θ, m.coef) for m in table.molecules]
    logk[HMINUS_MOLECULE] = -log10(RUSSELL_HMINUS / T / sqrt(T) * tk * exp(HMINUS_EOS_K / T))
    dhh = exp(evalpoly(θ, reverse(H2_CONSTANT)) / RUSSELL_LN10)
    t25 = T^2 * sqrt(T)
    fictitious = zero(MVector{EQUILIBRIUM_ELEMENTS,Float64})
    for i in 1:EQUILIBRIUM_ELEMENTS
        g0, g1, g2 = ntuple(j -> partition(irwin, i, j, T)[1], 3)
        χ = ELEMENTS[i].χ
        xkp[i] = g1 / g0 * PARTITION_FACTOR * t25 * exp(-χ[1] * θ / RUSSELL_LN10)
        xk2[i] = i == 1 ? 0.0 : max(g2 / g1 * PARTITION_FACTOR * t25 * exp(-χ[2] * θ / RUSSELL_LN10), FICTITIOUS_FLOOR)
    end
    fph = hydrogenpressure(θ, pg, helium(b, program, c, k), xkp[1], dhh)
    for i in 1:EQUILIBRIUM_ELEMENTS
        fictitious[i] = concentration(program, c, i, k) * fph
    end
    fresh && initialize!(b, P, fictitious)
    fx = zero(MVector{EQUILIBRIUM_ELEMENTS,Float64})
    dfx = zero(MVector{EQUILIBRIUM_ELEMENTS,Float64})
    ε = tolerance(b, program)
    for _ in 1:EQUILIBRIUM_ITERATIONS+1
        for i in 1:EQUILIBRIUM_ELEMENTS
            dfx[i] = 1 + xkp[i] / pe * (1 + xk2[i] / pe)
            fx[i] = -fictitious[i] + P[i] * dfx[i]
        end
        anions = cations = 0.0           # the pressures of the negative and positive molecular ions
        for (j, m) in enumerate(table.molecules)
            logp = -logk[j]
            for (e, n) in m.parts
                logp += n * log10(e == ELECTRON ? pe : P[e])
            end
            p = exp(logp / RUSSELL_LN10)
            for (e, n) in m.parts
                if e == ELECTRON
                    n >= 0 ? (anions += p * n) : (cations -= p * n)
                else
                    fx[e] += n * p
                    dfx[e] += n^2 * p / P[e]
                end
            end
            partial[j] = p
        end
        change = 0.0
        charge = 0.0
        for i in 1:EQUILIBRIUM_ELEMENTS
            new = max(abs(P[i] - fx[i] / dfx[i]), FICTITIOUS_FLOOR)
            change += abs(new / P[i] - 1)
            P[i] = (new + P[i]) * 0.5
        end
        for i in 1:EQUILIBRIUM_ELEMENTS
            charge += xkp[i] * P[i] * (1 + multiplicity(b) * xk2[i] / pe)
        end
        charge = sqrt((charge + cationic(b, program, cations, pe)) / (1 + anions / pe))
        change += abs((pe - charge) / pe)
        pe = (charge + pe) * 0.5
        change > ε || break
    end
    pe
end

# the number of nuclei of element `i` per hydrogen nucleus at depth `k`: elements that the input does not name, or leaves
# out, have a trace of their solar abundance
concentration(::Structure, c::Abundances, i::Integer, k::Integer) =
    i <= length(c) ? c.nominal[i, k] : c.solar[i] * TRACE_ABUNDANCE
concentration(p::Synthesis, c::Abundances, i::Integer, k::Integer) = p.abundances[i]

# the sums over the species: particles per nucleus, entropy over k, and mass in hydrogen masses; `n` is the number
# density of a species of mass `m` in hydrogen masses, `u` its partition function and `dulog` d ln u / d ln T
function accrue(sums::NTuple{3,Float64}, nuclei::Real, lnkT::Real, n::Real, m::Real, u::Real, dulog::Real, T::Real)
    particles, entropy, mass = sums
    s = lnkT - log(n) + log(u) + 1.5 * log(m) + ENTROPY_CONSTANT + internal(behaviour()::Union{Corrected,Tlusty208}, dulog, T)
    (particles + n / nuclei, entropy + s * n, mass + n * m)
end

"""
    associate(abundances, id, T, N, ne; pressures = nothing, program = Structure()) -> Mixture

The equilibrium of atoms, ions and molecules (`MOLEQ`) at depth `id`, for temperature `T` and total particle density
`N`, from the guess `ne` of the electron density, as the `program` finds it. It needs the Irwin partition functions and the molecule data: give
`dir` and `molecules = true` to [`compose`](@ref).

`pressures`, a vector of the fictitious pressures of the 92 elements, is the starting guess and receives the solution;
zeros ask for a fresh start. The solution depends on the guess under `Tlusty208()`, which stops the iterations early, as
TLUSTY starts each call from the last.
"""
function associate(c::Abundances, id::Integer, T::Real, N::Real, ne::Real;
                   pressures::Union{Nothing,AbstractVector{Float64}} = nothing, program::Program = Structure())
    table, irwin = c.moleculetable, c.irwintable
    table === nothing && throw(ArgumentError("the molecular equilibrium needs `molecules = true` and `dir` in `compose`"))
    irwin === nothing &&
        throw(ArgumentError("the molecular equilibrium needs the Irwin partition functions, data/irwin_bc.dat"))
    pressures === nothing || length(pressures) == EQUILIBRIUM_ELEMENTS ||
        throw(DimensionMismatch("pressures must have $EQUILIBRIUM_ELEMENTS elements"))
    K = constants()
    b = behaviour()::Union{Corrected,Tlusty208}
    tk = 1 / (T * K.BOLTZMANN)
    P = zero(MVector{EQUILIBRIUM_ELEMENTS,Float64})
    fresh = pressures === nothing || iszero(pressures)
    fresh || (P .= pressures)
    partial = zeros(length(table))
    xkp = zero(MVector{EQUILIBRIUM_ELEMENTS,Float64})
    xk2 = zero(MVector{EQUILIBRIUM_ELEMENTS,Float64})
    pe = russell!(P, partial, table, c, irwin, xkp, xk2, program, composition(b, id), T, N / tk, ne / tk, fresh)
    pressures === nothing || (pressures .= P)

    elec = pe * tk
    saha = MOLEQ_SAHA * T * sqrt(T)
    ull = zero(MVector{EQUILIBRIUM_ELEMENTS,Float64})         # log10 of the number density over the translational
    ullₑ = log10(elec / (2 * saha * electronmass(b)^1.5))     # partition function
    lnkT = log(K.BOLTZMANN * T) * 1.5
    nuclei = N - elec
    sums = (0.0, 0.0, 0.0)
    energy = 0.0
    atoms = zero(MVector{EQUILIBRIUM_ELEMENTS,Float64})
    for i in 1:EQUILIBRIUM_ELEMENTS
        n = (P[i] + FICTITIOUS_FLOOR) * tk
        m = ELEMENTS[i].weight
        u, dulog = partition(irwin, i, 1, T)
        dulog = max(dulog, 0.0)
        atoms[i] = n
        ull[i] = log10(n / (u * saha * m^1.5))
        sums = accrue(sums, nuclei, lnkT, n, m, u, dulog, T)
        energy += dulog / tk * n
    end
    ions = zero(MVector{EQUILIBRIUM_ELEMENTS,Float64})
    for i in 1:EQUILIBRIUM_ELEMENTS
        logp = log10(P[i] + FICTITIOUS_FLOOR) + log10(xkp[i] + FICTITIOUS_FLOOR) - log10(pe)
        n = exp(logp / MOLEQ_LN10) * tk
        u, dulog = partition(irwin, i, 2, T)
        dulog = max(dulog, 0.0)
        ions[i] = n
        sums = accrue(sums, nuclei, lnkT, n, ELEMENTS[i].weight, u, dulog, T)
        energy += (ELEMENTS[i].χ[1] * EV_ERG + dulog / tk) * n
    end
    doubles = zero(MVector{EQUILIBRIUM_ELEMENTS,Float64})
    for i in 2:EQUILIBRIUM_ELEMENTS
        logp = log10(P[i] + FICTITIOUS_FLOOR) + log10(xkp[i] + FICTITIOUS_FLOOR) - log10(pe) +
               log10(xk2[i] + FICTITIOUS_FLOOR) - log10(pe)
        n = exp(logp / MOLEQ_LN10) * tk
        doubles[i] = n
        counts(b) || continue
        u, dulog = partition(irwin, i, 3, T)
        dulog = max(dulog, 0.0)
        sums = accrue(sums, nuclei, lnkT, n, ELEMENTS[i].weight, u, dulog, T)
        energy += ((ELEMENTS[i].χ[1] + ELEMENTS[i].χ[2]) * EV_ERG + dulog / tk) * n
    end
    molecules = zeros(length(table))
    partitions = ones(length(table))
    θ = MOLEQ_THETA / T
    for (j, molecule) in enumerate(table.molecules)
        logp = log10(partial[j] + FICTITIOUS_FLOOR)
        logp < DENSEST_UNCOUNTED && continue
        n = exp(logp / MOLEQ_LN10) * tk
        logu = log10(n) + molecule.coef[2] * θ
        m = 0.0
        for (e, number) in molecule.parts
            m += number * (e == ELECTRON ? ELECTRON_MASS : ELEMENTS[e].weight)
            logu -= number * (e == ELECTRON ? ullₑ : ull[e])
        end
        u = exp(logu / MOLEQ_LN10) / (saha * m^1.5)
        um, dulog = partition(irwin, j, T)
        um > 0 && (u = um)
        u = max(u, 1.0)
        dulog = max(dulog, 0.0)
        molecules[j] = n
        partitions[j] = u
        sums = accrue(sums, nuclei, lnkT, n, m, u, dulog, T)
        energy += dulog / tk * n
        j == H2_MOLECULE && (energy -= H2_BINDING * EV_ERG * n)
    end
    particles, entropy, mass = sums
    entropy += (lnkT - log(elec) + 1.5 * log(ELECTRON_MASS) + ENTROPY_CONSTANT) * elec
    particles += elec / nuclei
    Mixture(elec, mass * K.HMASS, mass / particles / nuclei, atoms, ions, doubles, molecules, partitions, energy,
            entropy * K.BOLTZMANN)
end

# Set the mean mass per heavy particle and the abundances of the explicit atoms at depth `id` from the equilibrium `m`
# of the total particle density N (MOLEQ). The explicit levels hold the atoms and ions, not what is bound in molecules.
function update!(c::Abundances, id::Integer, m::Mixture, N::Real)
    heavy = N - m.elec
    c.wmm[id] = m.dens / heavy
    twice = counts(behaviour())
    for i in 1:length(c)
        c.mode[i] == 2 || continue
        atoms = m.atoms[i] + m.ions[i]
        twice && (atoms += m.doubles[i])
        c.abundance[i, id] = atoms * c.wmm[id] / m.dens * c.ytot[id]
    end
    c
end

# The atomic values again at a depth that has no molecules. TLUSTY keeps the abundances of an earlier equilibrium.
function restore!(c::Abundances, id::Integer)
    c.molecules || return c
    c.wmm[id] = c.wmy[id] * constants().HMASS / c.ytot[id]
    revert!(behaviour(), c, id)
end
revert!(::Tlusty208, c::Abundances, id::Integer) = c
function revert!(::Corrected, c::Abundances, id::Integer)
    c.abundance[:, id] .= view(c.nominal, :, id)
    c
end
