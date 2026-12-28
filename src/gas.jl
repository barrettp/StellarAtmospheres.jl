# The gas of a spectrum with molecules. Synspec finds the equilibrium of atoms, ions and molecules again (`MOLEQ`), from
# the temperatures and the particle densities of the model, and takes its electron and mass densities and the particles
# of every element from it. The level populations stay those of the model.

"""
    Gas(spec, model; dir, molecules = true, kw...) -> Gas

The gas of the `model` of a star for a spectrum with molecules, in the equilibrium of [`Synthesis`](@ref) at each depth
below `Tmolecules` (9000 K). The keywords are those of [`compose`](@ref), which needs the data of `dir`.

- `model`: the model, with the electron and mass densities of the equilibrium
- `molecular`: whether each depth has molecules
- `nuclei`: the particles but the electrons over those of all elements per hydrogen nucleus, which Synspec takes for
  the hydrogen
- `hydrogen`, `helium`, `h2`, `ch`, `oh`: number densities of the neutral atoms and of the molecules, cm⁻³
- `atoms`: at each depth, the atoms of each stage over their partition functions of the elements up to zinc
- `molecules`: the molecules over their partition functions (molecule, depth)

`synthesize` and `select` make the gas where `molecules = true`; give them the keyword `gas` to make it once.
"""
struct Gas{M<:Model}
    model::M
    molecular::Vector{Bool}
    nuclei::Vector{Float64}
    hydrogen::Vector{Float64}
    helium::Vector{Float64}
    h2::Vector{Float64}
    ch::Vector{Float64}
    oh::Vector{Float64}
    atoms::Vector{Vector{Vector{Float64}}}
    molecules::Matrix{Float64}
    weights::Vector{Float64}              # of the molecules, in hydrogen masses
    induced::Union{Nothing,Collisions}
end

Base.show(io::IO, g::Gas) =
    print(io, "Gas(", count(g.molecular), " of ", length(g.molecular), " depths with molecules)")

const COOL_GUESS = (4000.0, 0.01, 0.1)     # the first electron density over the particle density, below and above 4000 K

function Gas(spec::Spec{<:Real,<:Star}, model::Model; kw...)
    nd = length(model.dm)
    composed = compose(spec; kw..., nd, irwin = false)      # the atoms of the hot depths as without molecules
    table, irwin = composed.moleculetable, composed.irwintable
    (composed.molecules && table !== nothing && irwin !== nothing) ||
        throw(ArgumentError("a spectrum with molecules needs `molecules = true` and the data of `dir`"))
    ne, ρ = copy(model.elec), copy(model.dens)
    mixed = [molecular(composed, T) for T in model.temp]
    nuclei = [hydrogen(spec, composed, model, id) for id in 1:nd]
    H, He, h2, ch, oh = (zeros(nd) for _ in 1:5)
    atoms = Vector{Vector{Vector{Float64}}}(undef, nd)
    for id in 1:nd
        atoms[id] = mixed[id] ? Vector{Vector{Float64}}(undef, HYPERION - 1) : inventory(spec, composed, model, id)
    end
    molecules = zeros(length(table), nd)
    weights = [sum(((e, n),) -> n * (e == ELECTRON ? ELECTRON_MASS : ELEMENTS[e].weight), m.parts)
               for m in table.molecules]
    partitions = exomol(get(kw, :dir, root()))
    molecular_irwin = remap(irwin, IRWIN_ROWS)
    teff = emit(spec.object)
    b = behaviour()::Union{Corrected,Tlusty302,Tlusty208}

    spread(nd) do id, _
        mixed[id] || return
        T = model.temp[id]
        total = sum(i -> relative(spec, composed, i, id), 1:EQUILIBRIUM_ELEMENTS)
        N = hasmolecules(model) ? model.totn[id] : nuclei[id] * total + model.elec[id]
        guess = T < COOL_GUESS[1] ? COOL_GUESS[2] : COOL_GUESS[3]
        m, _ = react(spec, composed, id, T, N, guess * N)
        ne[id], ρ[id] = m.elec, m.dens
        nuclei[id] = (N - m.elec) / total
        H[id], He[id] = m.atoms[1], m.atoms[2]
        h2[id], oh[id], ch[id] = m.molecules[H2_MOLECULE], m.molecules[OH_MOLECULE], m.molecules[CH_MOLECULE]
        for i in 1:HYPERION-1
            atoms[id][i] = stages(b, m, irwin, i, ceiling(i, teff), T)
        end
        for j in eachindex(table.molecules)
            m.molecules[j] > 0 || continue
            molecules[j, id] = m.molecules[j] / statistics(partitions, molecular_irwin, m, j, T)
        end
    end
    settled = Model(model.dm, model.temp, ne, ρ; totn = model.totn, zd = model.zd, popul = model.popul)
    Gas(settled, mixed, nuclei, H, He, h2, ch, oh, atoms, molecules, weights, composed.induced)
end

# The abundance of element i relative to hydrogen in the equilibrium of depth id: Synspec takes the abundances of the
# first depth it solves for every depth
relative(spec::Spec, c::Abundances, i::Integer, id::Integer) =
    i == 1 ? 1.0 : abundance(spec, c, i, composition(behaviour(), id))

# the equilibrium of Synspec (`MOLEQ`) at depth id with the total particle density N, from the guess ne of the electron
# density, and the abundances that it takes
function react(spec::Spec, c::Abundances, id::Integer, T::Real, N::Real, ne::Real)
    x = [relative(spec, c, i, id) for i in 1:EQUILIBRIUM_ELEMENTS]
    associate(c, id, T, N, ne; program = Synthesis(x)), x
end

# the partition function of molecule j in a spectrum: ExoMol's, or else Irwin's, or else that of its dissociation
# constant
function statistics(exomol::ExomolTable, irwin::IrwinTable, m::Mixture, j::Integer, T::Real)
    j == HMINUS_MOLECULE && return 1.0
    u = partition(exomol, irwin, j, T)
    u > 0 && return u
    haskey(irwin.molecule, j) ? first(partition(irwin, j, T)) : m.partitions[j]
end

# the atoms of the stages of element i over their partition functions. Synspec has none beyond the second
function stages(b::Behaviour, m::Mixture, irwin::IrwinTable, i::Integer, n::Integer, T::Real)
    x = zeros(n)
    for s in 1:min(n, third(b))
        x[s] = (s == 1 ? m.atoms[i] : s == 2 ? m.ions[i] : m.doubles[i]) / partition(irwin, i, s, T)[1]
    end
    x
end
third(::Tlusty) = 2
third(::Corrected) = 3

# the gas of a spectrum, if it has molecules, and the model that goes with it
equilibrate(spec::Spec, model::Model; molecules::Bool = false, gas::Union{Nothing,Gas} = nothing, kw...) =
    gas !== nothing ? gas : molecules ? Gas(spec, model; molecules, kw...) : nothing
settle(::Nothing, model::Model) = model
settle(gas::Gas, ::Model) = gas.model
