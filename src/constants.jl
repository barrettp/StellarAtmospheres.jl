"""
    Constants

Physical and mathematical constants exactly as hard-wired in TLUSTY 208 (`BASICS.FOR`), in CGS units.
The values are the old ones TLUSTY uses, not current CODATA values, so that results can be compared
with the Fortran code.
"""
module Constants

const PLANCK    = 6.6256e-27       # Planck constant h
const BOLTZMANN = 1.38054e-16      # Boltzmann constant k
const HK        = 4.79928144e-11   # h/k
const LIGHT     = 2.997925e18      # light speed c (Angstrom/s)
const EH        = 2.17853041e-11   # ionization energy of hydrogen
const BN        = 1.4743e-2        # 2h/c^3
const THOMSON   = 6.6516e-25       # Thomson scattering cross section
const SIG4P     = 4.5114062e-6     # Stefan-Boltzmann constant / 4pi
const PI4H      = 1.8966e27        # 4pi/h
const PCK       = 4.19168946e-10   # 4pi/c
const HMASS     = 1.67333e-24      # mass of the hydrogen atom
const LN10      = Float64(Float32(2.3025851))   # ln(10) as TLUSTY writes it, a single-precision literal widened to double

end # module
