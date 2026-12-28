# The merged superlines of hydrogen: the opacity distribution function of the Stark components from a level to all the
# levels above the last explicit one (subroutines ODFFR, ODFHYD and ODFHST of TLUSTY).

const SERIES_FREQUENCY = 3.28805e15           # the Rydberg frequency of hydrogen in Hz (FRH)
const SERIES_WAVELENGTH = degrade(911.764)    # its wavelength in Å (RYDEL)
const MESH_DOPPLER = 2.84511e-7               # Doppler width over frequency and the root of the temperature
const MESH_CORE = 14.0                        # gaps between components wider than this many Doppler widths are meshed coarsely
const MESH_CLOSE = 7                          # points at steps of one Doppler width on each side of a component
const MESH_SPACING = 6.0                      # the largest step between them, in Doppler widths
const SERIES_END = 0.999999999                # puts the last point of the mesh just below the series limit
const SERIES_CORE = degrade(0.5641895)        # 1/√π of the Doppler core
const SERIES_FLOOR = degrade(1e-35)           # the cross-section at the last point of a superline

# the frequencies on which the components of the superline from `lower` to `upper` are summed, in decreasing order (ODFFR)
function space(lower::Level, upper::Level, teff::Real)
    n, m = lower.n, upper.n
    limit = lower.E / constants().PLANCK
    start = SERIES_FREQUENCY * (1 / (n * n) - 1 / (m * m))
    previous = 0.5 * (start + SERIES_FREQUENCY * (1 / (n * n) - 1 / ((m - 1) * (m - 1))))
    Δ = MESH_DOPPLER * sqrt(teff) * start
    ν = [previous]
    for i in m:MAXLEVEL
        next = limit - SERIES_FREQUENCY / (i * i)
        gap = next - previous
        if gap > MESH_CORE * Δ
            append!(ν, (previous + j * Δ for j in 1:MESH_CLOSE))
            gap = next - MESH_CLOSE * Δ - ν[end]
            count = trunc(Int, gap / MESH_SPACING / Δ)
            step = gap / (count + 1)
            append!(ν, (previous + MESH_CLOSE * Δ + j * step for j in 1:count))
            append!(ν, (next - j * Δ for j in MESH_CLOSE:-1:0))
        else
            count = trunc(Int, gap / Δ)
            step = gap / (count + 1)
            append!(ν, (previous + j * step for j in 1:count))
            push!(ν, next)
        end
        previous = next
    end
    push!(ν, limit * SERIES_END)
    reverse!(ν)
end

# the sum of the Stark profiles of the components at the frequencies ν, for the occupation probabilities wn (ODFHST)
function superpose(lower::Level, upper::Level, ν::AbstractVector, T::Real, ne::Real, ξ::Real, wn::AbstractVector,
                   crossover::Base.RefValue)
    n, m = lower.n, upper.n
    K = constants()
    field = exp(HOLTSMARK_EXPONENT * log(ne)) * HOLTSMARK_FIELD[1]
    Δ = broaden(SERIES_FREQUENCY * (1 / (n * n) - 1 / (m * m)), T, K.HMASS, ξ)
    σ = zeros(length(ν))
    for j in m:MAXLEVEL
        shift, strength, _ = lookup(n, j, 1)
        λ = SERIES_WAVELENGTH / (1 / (n * n) - 1 / (j * j))
        width = field * shift
        dβ = λ * λ * (1 / K.LIGHT) / width
        βD = Δ * dβ
        a, crossover[] = switch(βD, 1, crossover[])
        scale = OSCILLATOR_SIGMA_SP * strength * dβ * wn[j]
        for i in eachindex(ν)
            β = abs(K.LIGHT / ν[i] - λ) * (1 / width)
            σ[i] += approximate(Stark(), β, βD, a, crossover[], 2.0, SERIES_CORE) * scale
        end
    end
    σ
end

# The opacity distribution function at the points ν of the superline: the cross-sections σ of the mesh in increasing
# order, each over the width of its point, from the highest frequency of the line down.
function distribute(::Behaviour, ν::AbstractVector, mesh::AbstractVector, σ::AbstractVector)
    N = length(mesh)
    width(i) = (mesh[max(i - 1, 1)] - mesh[min(i + 1, N)]) / 2
    order = sortperm(σ)
    x = zeros(N)
    x[1] = first(ν)
    for i in 2:N
        a, b = width(order[i-1]), width(order[i])
        x[i] = x[i-1] - (i == 2 ? 2a + b : i == N ? a + 2b : a + b) / 2
    end
    φ = map(ν) do ν
        i = clamp(searchsortedfirst(x, ν; rev = true), 2, N)
        low, high = σ[order[i-1]], σ[order[i]]
        low + (high - low) * (ν - x[i-1]) / (x[i] - x[i-1])
    end
    φ[end] = SERIES_FLOOR
    φ
end

# TLUSTY stores the distribution with an index that it never sets, so that its superlines do not absorb
distribute(::Tlusty208, ν::AbstractVector, mesh::AbstractVector, σ::AbstractVector) =
    [zeros(length(ν) - 1); SERIES_FLOOR]

# the profile of the merged superline k at its points `ν`, matrix (point, depth) (ODFHYD)
function shape(::Superline, atoms::Atoms, k::Integer, ν::AbstractVector, run)
    t = atoms.transitions[k]
    lower, upper = atoms.levels[t.lower], atoms.levels[t.upper]
    atoms.ions[t.ion].atom == 1 || throw(ArgumentError("merged superlines of other elements than H are not implemented"))
    t.data.profile isa Doppler ||
        throw(ArgumentError("superlines that start above the last explicit level (IPROF ≠ 0) are not implemented"))
    mesh = space(lower, upper, run.teff)
    φ = zeros(length(ν), length(run.model.dm))
    for id in axes(φ, 2)
        T, ne = run.model.temp[id], run.model.elec[id]
        wn, _ = occupy(ne, T; run.bergfc, perturbers = perturb(Structure, atoms, run.model, id))
        σ = superpose(lower, upper, mesh, T, ne, run.ξ, wn, run.crossover)
        φ[:, id] .= distribute(behaviour(), ν, mesh, σ)
    end
    φ
end
