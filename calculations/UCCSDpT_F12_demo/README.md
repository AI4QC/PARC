# CCSD(T)-F12 reference calculations

CCSD(T)-F12 reference calculations for three reactions — `rxn000022`,
`rxn000242` and `ts010399` — chosen because their transition states are
suspected of multireference character.

## File naming

| Token | Meaning |
|---|---|
| `rXXXXXX` / `tsXXXXXX` | Reactant / transition-state geometry of reaction `XXXXXX`. |
| `_r` | **R**estricted reference (RHF-based, closed-shell singlet). |
| `_u_s` | **U**nrestricted **s**inglet: UHF with `GUESSMIX` and `%scf Stabperform true`, i.e. deliberately searching for a broken-symmetry solution. |
| `_u_t` | **U**nrestricted **t**riplet (multiplicity 3, same protocol). |
| `_job2` | Artifacts of the second job of a `$new_job` compound input — the CCSD(T)-F12 step built on the converged UHF reference from job 1. |

## Levels of theory

* **ORCA**: `! CCSD(T)-F12/RI cc-pVDZ-F12 cc-pVDZ-F12-CABS cc-pVTZ/C`, canonical
  (not DLPNO), single point, no solvation and no dispersion correction.
* **Q-Chem**: `CCSD(T)` / `cc-pVDZ` — plain CCSD(T) in a smaller basis, **not**
  F12. It is a cross-check of the UHF stability behaviour, not an
  energy-matched replicate, so its totals are not comparable with ORCA's.

All geometries are inline in the `.inp` files; nothing depends on an external
coordinate file. All jobs terminated normally.

## Why these three

For all three transition states the UHF singlet reference lies *below* RHF.
`ts010399` is the clearest case: its singlet and triplet are nearly degenerate
(≈0.36 kcal/mol apart) and both sit below the RHF result, while its `_r` job
carries a (T) correction of −0.0855 Eh against −0.049 Eh for the corresponding
reactant. That is a diradical / multireference signature, and it is consistent
with these reactions being excluded from both difficulty tiers.

---
