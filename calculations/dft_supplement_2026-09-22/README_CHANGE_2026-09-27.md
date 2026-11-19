# D2 UKS initialization and portability corrections — 2026-09-27

Before any D2, RKS, or force calculations were submitted, the prepared
ORCA inputs and execution workflow were re-audited.

## D2 and force UKS initialization

The previous D2 and force input generator used the ORCA `GUESSMIX`
keyword. The D2/force protocol was changed to use an explicit 20-degree
beta HOMO/LUMO orbital rotation:

    %scf
      Rotate
        {beta_HOMO, beta_LUMO, 20, 1, 1}
      end
    end

For the present neutral-singlet H/C/N/O systems, the orbital indices are
derived from the total electron count:

    beta_LUMO = n_electrons // 2
    beta_HOMO = beta_LUMO - 1

The D2 calculations retain UKS, wB97M-V/def2-TZVPD, RIJCOSX/def2-J,
TightSCF, DEFGRID3, tight SCF thresholds, stability analysis, and restart
from an unstable unrestricted solution.

The force-pilot inputs use the same initialization and additionally retain
`EnGrad`.

The paired RKS controls were not given the orbital rotation and retain

    STABPerform true
    STABRestartUHFifUnstable false

so that an unstable restricted solution is recorded rather than silently
replaced by an unrestricted solution.

The D8 UHF batch was not changed.

## Input regeneration

No quantum-chemistry jobs had been submitted when this correction was made.

The existing geometry files were first checked against the SHA256 values
stored in their job manifests. All geometry checks passed. Only the D2 and
force ORCA input files were regenerated, after which the per-batch and
master input SHA256 values were synchronized.

Post-correction checks:

- D2 explicit Rotate inputs: 3475 / 3475
- D2 GUESSMIX inputs: 0
- force explicit Rotate inputs: 150 / 150
- force GUESSMIX inputs: 0
- RKS Rotate inputs: 0
- RKS `STABRestartUHFifUnstable false`: 3475 / 3475
- D2 generator/hash consistency: 3475 / 3475
- force generator/hash consistency: 150 / 150
- RKS generator/hash consistency: 3475 / 3475
- `workflow.py verify`: 17,675 files verified

## Repository-path corrections

`build_bundle.py` previously resolved the repository root one directory too
shallow and referred to several source files using obsolete repository
paths. The repository root and the following source locations were
corrected:

- `data/geometries/RDB7_xyz.zip`
- `data/geometries/RDB7_xyz_old.zip`
- `data/geometries/diff_new_TS_xyz_round1.zip`
- `data/benchmarks/Green-mol.csv`
- `data/benchmarks/Green-reaction.csv`

These source archives/files were confirmed to exist at those locations.

## Relocation portability correction

The execution tests exposed a pre-existing macOS path-canonicalization
issue in `workflow.py`: a resolved child path could be under
`/private/var/...` while the temporary bundle root remained represented as
`/var/...`, causing a false `Path escapes bundle` error.

`verified_path()` now resolves the bundle root before performing the
containment check. The path-traversal protection remains in place.

The same three execution tests failed at the pre-change commit
`7ff0df21`, confirming that this portability defect pre-dated the present
D2 input correction.

After the fix:

- unit tests: 12 / 12 passed
- package verification: passed
- scientific input generator/hash consistency: passed

Actual ORCA parsing, SCF convergence, and server execution remain subject
to the planned D2 and RKS pilot calculations.
