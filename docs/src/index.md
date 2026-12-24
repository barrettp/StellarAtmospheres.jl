# StellarAtmospheres

A Julia implementation of the non-LTE model-atmosphere program TLUSTY (Hubeny and Lanz), with the beginnings of its
spectrum-synthesis program Synspec.

## Status

| Part | State |
| :--- | :--- |
| Input of a run, explicit atomic model, model files | complete |
| LTE-grey starting model of a star, with molecules and convection | works |
| Converging a model with molecules | with the Rybicki scheme, in LTE and non-LTE; with convection for a white dwarf, not for cool stars |
| Solution of the transfer equation, with the opacity of continua and lines | works |
| Complete linearization to a converged model, LTE and non-LTE with continua and lines, without convection | works |
| Non-LTE lines: opacity, line selection, radiative rates, statistical equilibrium, and the linearized equations and their solution | works |
| Accretion disks: an annulus from the grey model to a converged model, LTE and non-LTE with continua and lines, without convection | works |
| Spectrum synthesis | the continuum, the lines of hydrogen and He II, metal lines in LTE and non-LTE, Kurucz models, and rotational and instrumental broadening |

The linearized equations include the opacity of the lines on the grid and its derivatives.

## Pages

- [Usage](usage.md): the whole chain first, then each step on its own, and the keywords.
- [Design](design.md): how the port is organized, its constants and where it departs from TLUSTY.
- [Bugs and limitations](bugs.md): the slips of TLUSTY, and what the port does not do yet.
- [Validation](validation.md): how closely each part agrees with TLUSTY.
- [Performance](performance.md): time and memory.
