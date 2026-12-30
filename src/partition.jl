# Partition functions of the chemical elements, after `PARTF` and `PFCNO` of TLUSTY. The tables of each element, and
# the routines that are for one element only, are in the file of partition/ named after it.
#
# The standard evaluation is for hydrogen through zinc, for the neutral and the first four ionization stages,
# basically after Traving, Baschek and Holweger (Abhandlungen Hamburger Sternwarte, Band VIII, Nr. 1, 1966).
# Not implemented yet: the Irwin partition functions (`iirwin > 0` below 16000 K), the Opacity Project
# fractions, user-supplied functions and the functions
# of elements heavier than zinc.

const PARTITION_COULOMB = degrade(31.321)    # the coefficient of the lowering of the ionization potential in θ = 5040 / T
const PF_TEMPERATURE_UNIT = degrade(0.001)   # the O VI table is in units of 1000 K

"""
    Series{I,R}

One series of excited levels of an ion in the partition functions of `PARTF`: statistical weight `g`, the principal
quantum number `n` at which it starts, its excitation energy `χ` in eV, and the coefficients `α` and energies `γ` (eV)
of its exponential terms.
"""
struct Series{I<:Integer,R<:Real}
    g::I
    n::R
    χ::R
    α::Vector{R}
    γ::Vector{R}
end

"""
    PartitionData{I,R}

The partition function of one ion for `PARTF`: the statistical weight `g₀` of its ground level and its `series` of
excited levels. Without series the partition function is the constant `g₀`.
"""
struct PartitionData{I<:Integer,R<:Real}
    g₀::I
    series::Vector{Series{I,R}}
end
PartitionData(g₀::Integer) = PartitionData(Int(g₀), Series{Int,Float64}[])

"""
    Partitions

The partition-function data of one element for `PARTF`: the statistical weight `ground` of the ground level of an ion
with `Z` electrons, `Z` being the atomic number of the element (0 where `PARTF` has none), and the
[`PartitionData`](@ref) of its `stages` I to V.
"""
struct Partitions{I<:Integer,R<:Real}
    ground::I
    stages::Vector{PartitionData{I,R}}
end

"The partition-function data of hydrogen through zinc, `PARTITIONS[Z]` being that of the element with atomic number `Z`."
const PARTITIONS = [include("partition/$(e.name).jl") for e in ELEMENTS[1:30]]

const SCANDIUM, CALCIUM = 21, 20

# the table that the standard evaluation reads for an ion; `PARTF` of TLUSTY reads that of Ca III for Sc II
select(::Corrected, atom::Integer, stage::Integer) = PARTITIONS[atom].stages[stage]
select(::Tlusty, atom::Integer, stage::Integer) =
    atom == SCANDIUM && stage == 2 ? PARTITIONS[CALCIUM].stages[3] : PARTITIONS[atom].stages[stage]

# the temperature derivative of an Irwin partition function `u`, from `dulog` = d ln u / d ln T; `PARTF` of TLUSTY
# leaves it zero, since it tests `dut`, which it has just set to zero, in place of `du0`
differentiate(::Corrected, u::Real, dulog::Real, T::Real) = u * dulog / T
differentiate(::Tlusty, u::Real, dulog::Real, T::Real) = zero(u * dulog / T)

"""
    partition(atom, stage, T, ne, xmax; irwin = false, extrapolate = false) -> (u, dudT, dudne)

The partition function `u` of an ion, with its derivatives with respect to temperature and electron density.
`atom` is the atomic number, `stage` the ionization stage (1 for the neutral), and `xmax` the principal
quantum number of the last bound level that is counted. With the behaviour [`Tlusty208`](@ref), Sc II has the
partition function that TLUSTY computes for it, from the table of Ca III, and `dudT` of an Irwin partition
function is zero. `irwin = true` takes Irwin's for the neutral and once ionized atoms below 16000 K, and
`extrapolate = true` at any temperature.
"""
function partition(atom::Integer, stage::Integer, T::Real, ne::Real, xmax::Real; irwin::Bool = false,
                   table::Union{Nothing,IrwinTable} = nothing, extrapolate::Bool = false)
    (atom <= 0 || stage <= 0) && throw(ArgumentError("user-supplied partition functions are not supported yet"))
    atom == 26 && 4 <= stage <= 9 && return partition(Iron(), stage, T, ne)
    atom == 28 && 4 <= stage <= 9 && return partition(Nickel(), stage, T)
    if stage > 5
        atom < stage && return (1.0, 0.0, 0.0)
        if atom > 8
            n = atom - stage + 1                  # the element with as many electrons as the ion
            g = n <= length(PARTITIONS) ? PARTITIONS[n].ground : 0
            g > 0 || throw(ArgumentError("no ground-level weight for stage $stage of element $atom"))
            return (Float64(g), 0.0, 0.0)
        end
        return (partition(CNO(), atom, stage, T, ne), 0.0, 0.0)
    end
    if (extrapolate || irwin && T < IRWIN_LIMIT) && stage <= 2
        table === nothing && throw(ArgumentError("Irwin partition functions (irwin = true,
            T < 16000 K) need the data file irwin_orig.dat; give its directory with `dir`"))
        u, dulog = partition(table, atom, stage, T; extrapolate)
        return (u, differentiate(behaviour(), u, dulog, T), 0.0)
    end
    atom <= 30 || throw(ArgumentError("partition functions of elements above zinc are not supported yet"))
    K = constants()
    data = select(behaviour(), atom, stage)
    g₀ = Float64(data.g₀)
    isempty(data.series) && return (g₀, 0.0, 0.0)

    qz = Float64(stage)
    thet = K.THETA / T
    a = PARTITION_COULOMB * qz * qz * thet
    xmax2 = xmax * xmax
    qq = xmax / 4 * (xmax2 + xmax + 1 / 6 + a + a * a * 0.5 / xmax2)
    qas1 = xmax * (1 / 3) * (xmax2 + 1.5 * xmax + 0.5)
    su1 = su2 = sqa = sqq = sqt = sq2 = 0.0
    for series in data.series
        xxl, gpr, chi = series.n, series.g, series.χ
        x = chi * thet
        ex = x < 30 ? exp(-x * K.LN10_PF) : 0.0
        sqq += gpr * ex
        qas = (qas1 - xxl * (1 / 3) * (xxl * xxl + 1.5 * xxl + 0.5) + (xmax - xxl) * (1 + a * 0.5 / xxl / xmax) * a) * gpr * ex
        sqa += qas
        sq2 += qas * chi
        sqt += gpr * (xmax - xxl) * (1 + a / xmax / xxl) * ex
        al1 = al2 = 0.0
        for (α, gam) in zip(series.α, series.γ)
            xg = gam * thet
            if xg <= 20
                xm = exp(-xg * K.LN10_PF) * α
                al1 += xm
                al2 += gam * xm
            end
        end
        su1 += al1
        su2 += al2
    end
    u = g₀ + su1 + sqa
    u < 0 && (u = g₀)
    dut = (K.LN10_PF * thet * (su2 + sq2) + qq * sqq - a * sqt) / T
    dun = -qq * sqq / ne
    (u, dut, dun)
end

"""
    CNO

The tag of the partition functions of the high ions of carbon, nitrogen and oxygen, which [`partition`](@ref)
evaluates.
"""
struct CNO end

"""
    partition(::CNO, atom, stage, T, ne) -> u

Partition functions of the high ions of carbon, nitrogen and oxygen (`PFCNO`): H-like C VI, N VII and
O VIII with a pressure-ionization cutoff, He-like N VI and O VII (constant 1), and O VI after
Sparks and Fischel (1971).
"""
function partition(::CNO, atom::Integer, stage::Integer, T::Real, ne::Real)
    (6 <= atom <= 8 && stage > 5) || throw(ArgumentError("PFCNO gives no partition function for atom $atom, stage $stage"))
    stage > atom && return 1.0
    K = constants()
    tk = K.BOLTZMANN * T
    izit = atom - stage
    pf = 0.0
    if izit == 0                                  # H-like
        anel = log(ne)
        aa = HM_A * exp(anel / 6) / sqrt(T)
        anel23 = exp(HM_F23 * anel)
        z = Float64(stage)
        z2 = z * z
        cbz = 2 * HM_CB0 * z * z * z
        e0kt = K.EH * z2 / tk
        p1, p2, p3, p4, p5 = HM_P
        for n in 1:MAXLEVEL
            xn = Float64(n)
            xn2 = xn * xn
            if xn <= HM_TKN
                xkn = 1.0
            else
                xn1 = 1 / (xn + 1)
                xkn = HM_CKN * xn * xn1 * xn1
            end
            beta = cbz * xkn / xn2 / xn2 * anel23
            x = exp(p4 * log(1 + p3 * aa))
            c1 = p1 * (x + p5 * (z - 1) * aa * aa * aa)
            c2 = p2 * x
            f = (c1 * beta * beta * beta) / (1 + c2 * beta * sqrt(beta))
            wi = f / (1 + f)
            pf += xn2 * wi * exp(-e0kt / xn2)
        end
        pf *= 2
    elseif izit == 1                              # He-like
        pf = 1.0
    elseif izit == 2                              # O VI
        pf = T < 18000 ? 2.0 : partition(OVI(), T, ne, tk)
    end
    pf
end
