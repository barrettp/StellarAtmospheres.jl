# The composition of the gas at each depth of a model with molecules, which the equilibrium changes: ELDENS with what it
# leaves behind for the opacity and the populations.

"""
    Composition(abundances; conserve = true)

The abundances of a model, whose mean mass and abundances of the explicit atoms the equilibrium with molecules sets depth
by depth (`abund`, a copy of `abundances` if `molecules = true`), the [`Neutrals`](@ref) that the opacity takes at each
depth, and the pressures that the equilibrium starts from. With `conserve = false` the mean mass stays that of the atoms,
as TLUSTY has it where particle conservation is not solved (`INPC = 0`, the Rybicki scheme).
[`react!`](@ref) brings one depth, or all depths of a model, into equilibrium.
"""
struct Composition{A<:Abundances}
    abund::A
    neutrals::Vector{Neutrals}
    pressures::Vector{Float64}
    conserve::Bool
end

Composition(abund::Abundances; conserve::Bool = true) =
    Composition(abund.molecules ? copy(abund) : abund, fill(Neutrals(), length(abund.wmm)),
                zeros(EQUILIBRIUM_ELEMENTS), conserve)

Base.copy(s::Composition) =
    Composition(s.abund.molecules ? copy(s.abund) : s.abund, copy(s.neutrals), copy(s.pressures), s.conserve)

# whether the mean mass follows the molecules: TLUSTY leaves that of the atoms with the Rybicki scheme (`ifryb > 0`)
conserves(::Corrected, rybicki) = true
conserves(::Tlusty, rybicki) = rybicki === nothing

# the neutrals that the opacity of the iterations takes: without molecules it takes none
scatterers(s::Composition) = s.abund.molecules ? s.neutrals : nothing

"""
    react!(composition, atoms, id, T, N, anerel = 0) -> (; ne, anerel, ρ)

The electron density, `ne / N` and the mass density of the gas at depth `id` with temperature `T` and total particle
density `N`, from the starting guess `anerel`, and the composition that goes with them (`ELDENS`).
"""
function react!(s::Composition, atoms::Atoms, id::Integer, T::Real, N::Real, anerel::Real = 0.0)
    abund = s.abund
    if molecular(abund, T)
        mixture = react(abund, id, T, N, anerel; pressures = s.pressures)
        ne = mixture.elec
        atomic = abund.wmm[id]
        update!(abund, id, mixture, N)
        s.conserve || (abund.wmm[id] = atomic)
        s.neutrals[id] = Neutrals(mixture)
        (; ne, anerel = ne / N, ρ = abund.wmm[id] * (N - ne))
    else
        ne, anerel, = neutralize(abund, id, T, N, anerel)
        restore!(abund, id)
        ρ = abund.wmm[id] * (N - ne)
        s.neutrals[id] = spectators(atoms, abund, id, T, ne, ρ / abund.wmm[id])
        (; ne, anerel, ρ)
    end
end

"""
    react!(composition, atoms, model) -> composition

The composition of the temperatures and densities of a `model`.
"""
function react!(s::Composition, atoms::Atoms, model::Model)
    for id in eachindex(model.dm)
        T, ne, ρ = model.temp[id], model.elec[id], model.dens[id]
        N = ρ / s.abund.wmm[id] + ne
        # where the mean mass follows the molecules, the particle density of this mass density
        s.conserve && molecular(s.abund, T) &&
            (N = first(neutralize(s.abund, id, T, Density(ρ), ne / N; pressures = s.pressures)))
        react!(s, atoms, id, T, N, ne / N)
    end
    s
end

# the electron density of the equilibrium at the mass density ρ, from the guess ne (the call of MOLEQ in STEQEQ)
refine(c::Abundances, id::Integer, T::Real, ρ::Real, ne::Real; pressures) =
    associate(c, id, T, ρ / c.wmm[id] + ne, ne; pressures).elec

# The hydrogen and helium of the elements without explicit levels at a depth without molecules, of the density `heavy`
# of the particles other than electrons. TLUSTY 208 takes all their nuclei, ionized ones too, for the atoms.
function spectators(atoms::Atoms, c::Abundances, id::Integer, T::Real, ne::Real, heavy::Real)
    explicit(z) = any(i -> i.atom == z, atoms.ions)
    explicit(1) && explicit(2) && return Neutrals()
    n = heavy / c.ytot[id]
    hydrogen, helium = unbound(behaviour(), c, id, T, ne)
    Neutrals(; hydrogen = n * hydrogen, helium = n * helium)
end

# the neutral hydrogen and helium per reference atom
unbound(::Tlusty208, c::Abundances, id::Integer, T::Real, ne::Real) =
    (c.nominal[1, id], length(c) > 1 ? c.nominal[2, id] : 0.0)
# 3.02 has none: STATE leaves a number of the order of the abundance in ANATO, where OPADD takes a density per cm³
unbound(::Tlusty302, c::Abundances, id::Integer, T::Real, ne::Real) = (0.0, 0.0)
function unbound(::Corrected, c::Abundances, id::Integer, T::Real, ne::Real)
    rr = last(ionize(c, id, T, ne))
    (rr[1, 1], length(c) > 1 && c.mode[2] > 0 ? rr[2, 1] : 0.0)
end
