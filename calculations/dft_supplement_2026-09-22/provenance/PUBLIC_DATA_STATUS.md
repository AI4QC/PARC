# Public data status (2026-09-22)

The Data availability section of the Liu et al. paper and the first page of its SI both state that the per-reaction raw data are provided in the supplementary file `RDB7_refined.xlsx`, covering the full database, each subset and the data related to the refined references. The source for D2(b) and D8(b) was earlier given as "paper SI or contact the authors"; the public supplementary file should now be checked first.

The software, basis sets and methods were verified through the publisher full text and the SI, and the input settings in SI Section 7 were read. Direct download from the publisher article page returned HTTP 403; the XLSX/ZIP file names tried returned HTTP 404. Therefore **this bundle neither contains nor parses that Excel file**, and makes no claim that its IDs, column definitions, coverage or geometries match the local data.

Access points:

- [Publisher article page](https://pubs.rsc.org/en/content/articlelanding/2025/cp/d5cp01181g)
- [SI PDF (checked)](https://www.rsc.org/suppdata/d5/cp/d5cp01181g/d5cp01181g2.pdf)

Once the Excel file is obtained, first check the reaction IDs, directions, meaning of the energy/error columns, basis sets, geometry source and reference-value version, then export the per-reaction DFT comparison and the refined reference. Public def2-TZVP data cannot directly replace the def2-TZVPD data of D2(c) in this bundle, and pre- and post-refinement reference values must not be mixed in one unlabeled column.

---

# 2026-09-27 update

The publisher supplementary archive `d5cp01181g1_suppl.zip` was obtained.
It contains `RDB7_refined_worksheet.xlsx`.

Workbook SHA256:

`f39039fc7e6b838501c6509768e2a5e59168dd3937c6ce479ae1d0db13699da8`

The workbook has now been parsed. The `Full RDB7 without refinement`
worksheet contains reaction-resolved R/TS/product electronic energies and
FBH/RBH/RE values for restricted wB97X-D3, RHF:CCSD(T)-F12a,
RHF:CCSD(T)-F12b, unrestricted wB97X-D3, wB97M-V, MN15 and wB97M(2).

The difficult-collection worksheets also contain the published refined
CCSD(T)-F12 references.

A reference audit found that the historical `Green-mol.csv` `ref` values
used by the UMA and Uni-Mol2 experiments numerically correspond to the
public F12b energies rather than F12a. A separately validated F12a
manifest has therefore been generated for final retraining.

See:

`experiments/uma_unimol2_rawbarrier/F12_REFERENCE_AUDIT_2026-09-27.md`
