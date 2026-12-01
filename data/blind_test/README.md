# PARC external blind-test set (v1, 2026-12-01)

External reaction barriers with high-level references, filtered to the conditions PARC was
trained on, for (1) accuracy tests outside rRDB7 and (2) single-point timing on larger
structures. No model has been run on these structures yet; the inclusion rules below were
fixed before any inference.

## Contents

| File | What it holds |
|---|---|
| `barriers.csv` | One row per barrier (1,033 rows; 253 included). TS, other side with stoichiometry, reference barrier (kcal/mol), TS size, inclusion flag and reason, overlap audit, analysis subset |
| `structures.csv` | The 439 structures used by included barriers, sorted by atom count: role (TS/minimum), atoms, heavy atoms, formula, charge, multiplicity, SHA256 |
| `xyz/<set>/<name>.xyz` | Geometries as distributed by the source (line 2 = `charge multiplicity`) |
| `summary.json` | Counts, size bins, exclusion reasons, source commit |
| `scripts/build_blindtest.py` | Script that produced this package |

## Sizes

- 439 structures (151 TS, 288 minima), 3–63 atoms, up to 31 heavy atoms.
- Structure atom counts: ≤20: 171; 21–40: 141; 41–60: 124; 61–63: 3.
- Primary subset TS sizes: 9–63 atoms; heavy atoms ≤7: 26, 8–12: 37, 13–20: 82, >20: 79.
- rRDB7 training reactants have at most 7 heavy atoms, so most primary barriers are larger
  than anything PARC was trained on.

## Sources

| Set | Included / total barriers | Reference | Geometries |
|---|---|---|---|
| BH9 | 203 / 898 | DLPNO-CCSD(T)/CBS (Prasad et al., *J. Chem. Theory Comput.* 2022, 18, 151) | DFT-optimized, from the BH9 SI |
| BHPERI (GMTKN55) | 22 / 26 | W1-F12/W2-F12 and earlier high-level values (Karton & Goerigk, *J. Comput. Chem.* 2015, 36, 622; GMTKN55) | GMTKN55 |
| BHDIV10, BH76, PX13, WCPT18 (GMTKN55) | 28 / 109 | GMTKN55 references (W*n*-F12 for PX13, WCPT18); 68 BH76 entries as stored in `refdata` | GMTKN55 |

All files come from the public `refdata` repository (github.com/aoterodelaroza/refdata,
commit `2b09de29c7e0c23e621b2de988bc41c8090d4481`, GPL-3.0), which redistributes BH9 and
GMTKN55. Cite the original papers (BH9; GMTKN55, Goerigk et al., *Phys. Chem. Chem. Phys.*
2017, 19, 32184; and the set-specific references) if these data are used. BH9 references are
taken as stored in `refdata` (`10_din/bh9_bh.din`); the BH9 correction notice has not yet been
cross-checked against them. Reference geometries are not CCSD(T) geometries.

## Consistency with `data/benchmarks/`

The 203 BH9 barriers are exactly the 203 rows of `data/benchmarks/BH9-reaction.csv`
(Chen et al., *J. Chem. Phys.* 2023, 158, 074103), with identical reference values (all within
0.01 kcal/mol). The BHPERI (22), BHDIV10 (5), PX13 (8) and WCPT18 (12) barriers match
`data/benchmarks/GMTKN55-reaction.csv`. Compared with that table, this set adds three BH76
barriers (HCN/HNC isomerization in both directions and one C5H8 reaction) and leaves out
BHROT27 (19) and INV24 (13), which are conformational barriers. What this package adds is the
geometries, sizes, charge/multiplicity checks and the overlap audit.

## Inclusion rule

A barrier is included only if every species contains H, C, N and O only, has charge 0, and is
a singlet (multiplicity 1), and the entry is mass balanced. Open-shell entries (402 in BH9, 53 in
BH76) and charged entries are excluded because PARC was trained only on neutral closed-shell
structures. BHROT27 (bond rotation) and INV24 (inversion) are not reaction barriers and were not
considered. In BH9, the included barriers are mostly pericyclic reactions (type 02: 194), with
8 of type 07 and 1 of type 05.

## Overlap audit against rRDB7

Bond orders were assigned with RDKit (`DetermineBonds`, charge 0) and compared as canonical
SMILES without stereochemistry against all RDB7 reactant and product structures of matching
formula, in all splits.

- BH9: reactant and product sets known; no BH9 reaction matches an RDB7 reaction in either direction.
- GMTKN55 entries list only one side. Forward/reverse pairs sharing a TS were compared as full
  reactions (no match). For bimolecular entries, RDB7 reactions producing the same fragments were
  flagged as possible reverse matches: BHPERI_7 (butadiene + ethylene; rxn004630, train — the same
  case found in the November pilot) and WCPT18_15. For unimolecular entries the products are not
  in the set, so only the number of RDB7 reactions containing the reactant is reported.
- `molecule_overlap` lists side species that also occur somewhere in RDB7 (54 entries).

## Analysis subsets

- `primary` (224): BH9 and BHPERI without any possible reaction overlap. Use for the main
  blind-test statistics and size-binned errors.
- `supplementary` (29): small-molecule GMTKN55 sets (most within the rRDB7 size range, several
  with reactants that appear in RDB7) and the two flagged entries. Report separately.

## Suggested use

- Accuracy: predict total energies with charge 0 and spin 0 (the training convention), then
  form barrier = E(TS) − Σ c·E(side) with the stoichiometry in `other_side`, and compare with
  `reference_kcal_mol`. Report MAE overall and by `ts_heavy_atoms` bins.
- Timing: `structures.csv` is already sorted by atom count. Time PARC and DFT on the same GPU
  (warm-up pass, then median of three passes, model loading excluded) and record atoms and
  basis functions per structure. This set tops out at 63 atoms; a separate size series is
  needed for a scaling fit beyond that range.
