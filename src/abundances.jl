# The abundances of a model, and the sums over elements that the equation of state uses (STATE).

"""
    evaluate(c, x) -> c[1] + x (c[2] + x (c[3] + …))

The polynomial with coefficients `c` in increasing order, by Horner's rule, without fused multiply-adds, in the order of operations of the Fortran fits.
"""
function evaluate(c::NTuple{N,<:Real}, x::Real) where {N}
    r = c[N]
    for i in N-1:-1:1
        r = c[i] + r * x
    end
    r
end

"""
    Abundances

The chemical elements of a model, as set up by `STATE` with `MODE = 0`: which elements are considered
(`mode`: 0 not at all, 1 non-explicitly, with LTE ionization only, 2 explicitly), their highest ionization
stage, atomic weights, abundances normalized to the reference atom, and the derived particle sums
`ytot` (number of nuclei per reference atom), `wmy` (their mass in units of the hydrogen mass) and `wmm`
(mean mass per particle in g).

Create with `compose(spec)`.
"""
struct Abundances{T<:Real}
    mode::Vector{Int}
    stage::Vector{Int}
    weight::Vector{T}
    abundance::Matrix{T}           # (element, depth), relative to the reference atom; of the explicit atoms, ABUND
    nominal::Matrix{T}             # the same as given, ABNDD, which the Saha equations take; they differ with molecules
    ytot::Vector{T}
    wmy::Vector{T}
    wmm::Vector{T}
    reference::Int                 # atomic number of the reference atom
    irwin::Bool                    # IIRWIN: Irwin partition functions below 16000 K
    molecules::Bool                 # IFMOL
    tmolim::T                      # TMOLIM
    irwintable::Union{Nothing,IrwinTable}   # Irwin partition functions, if their data file was found
    solar::Vector{T}                        # solar abundances of all elements (IABSET), relative to hydrogen
    moleculetable::Union{Nothing,MoleculeTable}   # the molecules of the equilibrium, if `molecules = true`
    induced::Union{Nothing,Collisions}             # the collision-induced absorption, if `molecules = true` and its files exist
end

# the equilibrium with molecules changes the mean mass and the abundances of the explicit atoms, depth by depth
Base.copy(c::Abundances{T}) where {T} =
    Abundances{T}(c.mode, c.stage, c.weight, copy(c.abundance), c.nominal, c.ytot, c.wmy, copy(c.wmm), c.reference,
                  c.irwin, c.molecules, c.tmolim, c.irwintable, c.solar, c.moleculetable, c.induced)

# room for the composition of one depth, which `isolate!` fills
function isolate(c::Abundances{T}) where {T}
    one = x -> x[:, 1:1]
    Abundances{T}(c.mode, c.stage, c.weight, one(c.abundance), one(c.nominal), c.ytot[1:1], c.wmy[1:1], c.wmm[1:1],
                  c.reference, c.irwin, c.molecules, c.tmolim, c.irwintable, c.solar, c.moleculetable, c.induced)
end

function isolate!(single::Abundances, c::Abundances, id::Integer)
    copyto!(single.abundance, view(c.abundance, :, id))
    copyto!(single.nominal, view(c.nominal, :, id))
    single.ytot[1], single.wmy[1], single.wmm[1] = c.ytot[id], c.wmy[id], c.wmm[id]
    single
end

# whether the molecules take part at the temperature T
molecular(c::Abundances, T::Real) = c.molecules && T < c.tmolim

# molecules are in the grey model and the Rybicki scheme of a star only
function admit(c::Abundances, T::AbstractVector)
    any(t -> molecular(c, t), T) &&
        throw(ArgumentError("molecules are implemented in the LTE-grey model and the Rybicki scheme of a star only"))
    nothing
end


Base.length(c::Abundances) = length(c.mode)
Base.count(c::Abundances) = length(c.ytot)

function Base.show(io::IO, c::Abundances)
    n = count(>(0), c.mode)
    print(io, "Abundances(", n, " elements, ", count(==(2), c.mode), " explicit, ", count(c), " depths)")
end

const TRACE_ABUNDANCE = degrade(1.0e-10)      # of an element that the input does not name, or leaves out

# The abundance of an element relative to hydrogen in the default table. TLUSTY 208 has 9.99 where it means -9.99 for
# actinium, a lost minus sign; Synspec 54 has -9.99.
cite(e::Element, ::Behaviour) = 10.0^(e.asplund2005 - 12)
cite(e::Element, ::Tlusty) = 10.0^((e.Z == ACTINIUM ? -e.asplund2005 : e.asplund2005) - 12)

const ACTINIUM = 89

"""
    compose(spec) -> Abundances

Set up the chemical elements of `spec` as `STATE` does for `MODE = 0`: abundances (the solar table, or the
`abn` of the input file: positive absolute, negative relative to solar, above `1e6` depth dependent), the highest
ionization stages, and the sums over elements.
"""
function compose(spec::Spec{T}; dir::AbstractString = root(), nd::Integer = 70, refatom::Integer = 1,
                   table::Union{Nothing,Symbol} = nothing,
                   irwin::Bool = true, irwintable::Symbol = :improved, molecules::Bool = false,
                   Tmolecules::Real = 9000.0,
                   moltable::Symbol = :improved, kw...) where {T}
    admit(:table, table); admit(:moltable, moltable)
    !molecules || moltable === :improved ||
        throw(ArgumentError("the original molecule table (moltable = :original) is not supported"))
    ab = spec.abundances
    natoms = length(ab)
    natoms <= 30 || throw(ArgumentError("more than 30 elements are not supported yet"))
    spec.pfmode == 0 || throw(ArgumentError("Opacity Project partition functions (NATOMS < 0) are not supported yet"))
    teff = emit(spec.object)
    solar = spec.iabset == 1 ? [10.0^(e.asplund2009 - 12) for e in ELEMENTS] :
            spec.iabset == 2 ? [e.grevesse1998 for e in ELEMENTS] :
            [cite(e, behaviour()) for e in ELEMENTS]

    mode = zeros(Int, natoms)
    stage = zeros(Int, natoms)
    weight = T[ELEMENTS[i].weight for i in 1:natoms]
    abund = zeros(T, natoms, nd)
    explicit = 0
    refatom = 0
    refabund = ones(T, nd)
    for i in 1:natoms
        a = ab[i]
        a.modpf == 0 || throw(ArgumentError("partition-function mode $(a.modpf) of element $i is not supported yet"))
        if a.mode == 0
            abund[i, :] .= solar[i] * TRACE_ABUNDANCE
            continue
        end
        mode[i] = a.mode == 1 ? 1 : 2
        stage[i] = ELEMENTS[i].stage
        if teff > 5e4
            i == 7 && (stage[i] = 6)
            i == 8 && (stage[i] = 7)
            i == 10 && (stage[i] = 9)
            i == 26 && (stage[i] = 9)
        end
        x = a.abundance > 0 ? a.abundance : a.abundance < 0 ? abs(a.abundance) * solar[i] : solar[i]
        if a.abundance > DEPTH_DEPENDENT
            abund[i, :] .= a.profile
        else
            abund[i, :] .= x
        end
        if mode[i] == 2
            explicit += 1
            if explicit == refatom
                refatom = i
                refabund = abund[i, :]
            end
        end
    end
    if table === :hybrid || refabund[1] == 0
        refabund = ones(T, nd)
    end
    ytot = zeros(T, nd)
    wmy = zeros(T, nd)
    for i in 1:natoms
        mode[i] == 0 && continue
        abund[i, :] ./= refabund
        ytot .+= abund[i, :]
        wmy .+= abund[i, :] .* weight[i]
    end
    wmm = wmy .* constants().HMASS ./ ytot
    Abundances{T}(mode, stage, weight, abund, copy(abund), ytot, wmy, wmm, refatom == 0 ? 1 : refatom,
                 irwin, molecules, T(Tmolecules), irwin || molecules ? select(dir, irwintable) : nothing, T.(solar),
                 molecules ? select(MoleculeTable, dir) : nothing, molecules ? select(Induced, dir) : nothing)
end
