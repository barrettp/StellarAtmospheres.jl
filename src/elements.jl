# The chemical elements and their data. The files in data/, one per element and named after it, hold what TLUSTY
# tabulates for that element: an `Element` record and, for some elements, tables and fit coefficients of their own.

"""
    VernerFit{R}

The parameters of the fit of Verner et al. (1996) or Verner and Yakovlev (1995) to the photoionization cross-section of
the ground state of one ion (functions `VERNER` and `VERN16` to `VERN26`).
"""
struct VernerFit{R<:Real}
    s0::R
    e0::R
    emx::R
    y0::R
    y1::R
    yw::R
    ya::R
    pv::R
    s95::R
    e95::R
    y95::R
    yw95::R
    p95::R
end

"""
    Element{R}

The data of one chemical element: atomic number `Z`, `name`, `symbol`, atomic `weight`, the highest ionization `stage`
considered in the LTE ionization balance (the neutral is stage 1), three sets of abundances, and the ionization
energies `χ` in eV, `χ[j]` removing an electron from stage `j`. The abundances are `gs98` (the default) and `alternate` (`iabset = 1`),
as log10 of the number relative to hydrogen plus 12, and `standard` (`iabset = 2`), the number relative to hydrogen.
`verner[j]` is the [`VernerFit`](@ref) of stage `j` (hydrogen to silicon, sulfur, argon, calcium and iron; empty
otherwise). The partition functions are in `src/partition/`.
"""
Base.@kwdef struct Element{R<:Real}
    Z::Int
    name::String
    symbol::String
    weight::R
    stage::Int
    standard::R
    gs98::R
    alternate::R
    χ::Vector{R}
    verner::Vector{VernerFit{Float64}} = VernerFit{Float64}[]
end

include("../data/elements.jl")
