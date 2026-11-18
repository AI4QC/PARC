# Figure 5: experimental rates and selected product-selectivity application

This package accompanies the manuscript on the Paper-new branch of AI4QC/PARC and in its Overleaf project.

Scope: four reactions / 65 absolute-rate conditions (R8, R9, R10, R13). The selected product-selectivity application is R9, cyclopentadiene + methyl vinyl ketone. R10 remains in the four-reaction rate comparison only. Experimental product ratios are not training or fitting targets. See SI Section S12 for full units, source admission and approximation details.

Reproduce numerical tables and the figure from this directory:

```sh
python scripts/prepare_figure5.py
python scripts/plot_figure5.py
```

Dependencies: Python 3.11, numpy, pandas, scipy, pyyaml, rdkit, matplotlib and PyMuPDF. Arial is required for publication export. The plot reads prepared CSVs only. Outputs are in figures/.

inputs/ contains preserved source-table subsets and published R9 Arrhenius parameters. Input transformations and original SHA256 hashes are recorded in sources/input_transform_manifest.json. The source publications are Chung and Green, J. Phys. Chem. A 2023, DOI 10.1021/acs.jpca.3c01825 (Zenodo 7747557), and Lording et al., Chem. Sci. 2020, DOI 10.1039/D0SC04553E, Table 1, 4CPD-n/x. Experimental rates reproduce the published compilation; historical original rates were not all independently retranscribed. The 79:21 product ratio was read directly from the original Lording article.

results/ contains measured SMD/timing records and the frozen inference metadata. Benchmark drivers preserve the original run settings. Re-running quantum calculations requires the indicated GPU4PySCF environment; re-running PARC inference requires the externally stored checkpoint and FairChem training configuration. Frozen predictions suffice to reproduce all paper tables. Benchmark model-root paths must be configured for the local machine and are not bundled weights.

The same B3LYP-derived thermal/solvent corrections are applied to PARC and B3LYP where stated. Other quantum-chemical protocols retain their published settings. Full-precision and rounded published B3LYP rates differ slightly. Per-condition records are not independent reaction samples. Single-point timings exclude geometry searches, Hessians and solvent calculations.
