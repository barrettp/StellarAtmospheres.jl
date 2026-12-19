# StellarAtmospheres

A Julia implementation of the non-LTE model-atmosphere program TLUSTY (Hubeny and Lanz), to be extended with the
spectrum-synthesis program Synspec.

## Status

| Part | State |
| :--- | :--- |
| Input of a run, explicit atomic model, model files | complete |
| LTE-grey starting model of a star without molecules, with convection | works |
| Solution of the transfer equation, with the opacity of continua and lines | works |
| Complete linearization to a converged model, LTE and non-LTE with continua, without convection | works |
| Non-LTE lines: opacity, line selection, radiative rates, statistical equilibrium and the sums over frequency of the linearized equations | works |
| Non-LTE lines: solving the linearized equations, and so iterating to a converged model | not implemented |
| Accretion disks and spectrum synthesis | not implemented |

In LTE the linearized equations include the opacity of the lines on the grid and its derivatives.

## Pages

- [Usage](usage.md): the whole chain first, then each step on its own, and the keywords.
- [Design](design.md): how the port is organized, its constants and where it departs from TLUSTY.
- [Bugs and limitations](bugs.md): the slips of TLUSTY, and what the port does not do yet.
- [Validation](validation.md): how closely each part agrees with TLUSTY.
- [Performance](performance.md): time and memory.
