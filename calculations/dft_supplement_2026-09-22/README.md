# rRDB7 supplementary calculation bundle

This directory can be uploaded to a Slurm server as a whole. It contains the structures, ORCA inputs, reaction/fragment mappings, submission scripts and result-collection scripts. The server needs Python 3.9+, the quantum chemistry program ORCA 6.x and a matching MPI; the main jobs do not depend on any Python scientific libraries.

The inputs come from the current `RDB7_xyz.zip` and the test manifest of the UMA experiments: **1,192 reactions, 3,945 structure records, 3,475 unique structures after deduplication**. Only XYZ files that are byte-identical and have the same charge and multiplicity are merged; all product fragments and their repeat counts are kept in the mapping table. This delivery only prepares the calculations; no quantum chemistry jobs have been run yet.

## Starting the calculations after upload

Unpack, enter this directory and load the server's existing ORCA/MPI environment. If the programs are already on PATH and the default partition may be used, the configuration works as is. Otherwise, put the site's `module load` commands in `env.sh`, or set `orca` in `server.json` to the absolute path of the executable in the ORCA installation directory; partition, account and QoS are set in the same file.

```bash
# Check inputs, structure mapping and checksums
python3 workflow.py verify

# Check the server's ORCA, MPI and Slurm environment (source the site environment first)
source env.sh
python3 workflow.py verify --environment

# First submit 3 reactions covering the three difficulty levels, 10 unique structures in total
bash submit.sh --batch d2 --pilot

# After the pilot jobs finish, collect results and check for failed or unstable SCF
python3 workflow.py collect

# Submit all D2 single points; pilot results that passed the checks are skipped automatically
bash submit.sh --batch d2
```

To see the submission commands without queueing, append `--dry-run` to any submission command. The pilot jobs confirm the local ORCA version, MPI and the combination of input keywords; no usable ORCA installation is available locally, so no native test run has been done yet.

## Prepared batches

| `--batch` | Directory | Independent jobs | Calculation and purpose |
|---|---|---:|---|
| `d2` | `01_D2_wb97mv_uks/` | 3,475 | ωB97M-V/def2-TZVPD unrestricted single points with spin-mixed initial guess and stability analysis; main DFT comparison for D2(c) |
| `uhf` | `02_D8_uhf/` | 3,475 | UHF/def2-TZVP single points with stability analysis, reporting ⟨S²⟩; low-cost diagnostic for D8(c) |
| `fod` | `03_D8_fod_tpss/` | 3,475 | ORCA FOD at TPSS/def2-TZVP with an electronic temperature of 5,000 K; usable when only ORCA is available on the server |
| `force` | `04_D10_force_pilot/` | 150 | Original TS and positively/negatively perturbed TS of 50 test reactions, ωB97M-V/def2-TZVPD energies and gradients; force-quality pilot for D10(a) |
| `rks` | `05_optional_D2_rks/` | 3,475 | Restricted single points with the same DFT functional/basis set, with stability analysis and no automatic switch to UHF; paired with `d2` to separate "restricted solution unstable" from "strong correlation". **Changed from optional to required as of 2026-09-23** |
| `xtb` | `06_optional_D8_xtb_fod/` | 3,475 | GFN2-xTB FOD at 5,000 K; corresponds to the original plan, requires xTB on the server, optional |

```bash
# Submit independent batches separately
bash submit.sh --batch uhf
bash submit.sh --batch fod
bash submit.sh --batch force

# Or submit the three main batches together, 10,425 jobs in total
bash submit.sh --batch all

# Optional control calculations
bash submit.sh --batch rks
bash submit.sh --batch xtb

# Retry only jobs with a recorded failure, keeping the previous output
bash submit.sh --batch d2 --retry-failed
```

`all` covers `d2,uhf,fod`. FOD-TPSS and FOD-xTB are different diagnostics and are collected in separate columns. Neither can replace the zero-electronic-temperature energies of D2. The 50-reaction force pilot only provides DFT reference gradients; the model must later be run on the same coordinates. It does not mean that TS optimization, imaginary-frequency or IRC validation has been completed.

## Slurm resources and restarts

By default each structure is one single-node job: 8 MPI ranks, 1 thread per rank, 32 GiB memory, `%maxcore 3000` MB/rank, 24 hours. Each array holds at most 500 jobs; arrays within **the same submission** are chained with `afterany`, and at most 8 structures run concurrently. Separate runs of `submit.sh` each get their own concurrency allowance; to keep the total concurrency at 8, use `--batch all` or a comma-separated list of batches.

Resources are set in `server.json`; the script rewrites `%pal` and `%maxcore` in the run copy of each job accordingly. The original scientific inputs are not modified. `maxcore × nprocs` must not exceed 75% of the requested memory. ORCA launches MPI itself; the scripts do not wrap it in `mpirun` or `srun`.

Run files are stored in `runs/<job_id>/<UTC time>/`, including the actual input, XYZ, `job.out`, orbital files and other native outputs. A retry after failure creates a new timestamped directory and does not overwrite old output. A job lock prevents the same structure from being computed twice at the same time. Jobs killed by the server without a final status file are resubmitted when the original batch is submitted again; `--retry-failed` only handles jobs with a recorded failure.

Each submission saves the job table, a snapshot of the resource configuration and the Slurm job IDs in `submissions/`; scheduler logs are in `logs/`. Jobs currently use separate job directories on a shared file system, which keeps evidence of failures; orbital and temporary files are not cleaned up automatically and should be managed according to actual disk usage after the calculations.

## Collecting results

```bash
python3 workflow.py collect
```

Generated files:

| File | Content |
|---|---|
| `results/job_status.csv` | Status, energy, ⟨S²⟩, FOD, wall time, core count, node and program version of every job |
| `results/d2_barriers.csv` | Forward and reverse electronic barriers, reaction energies and reference errors for all 1,192 reactions; incomplete reactions keep empty values |
| `results/rks_barriers.csv` | The same results for the optional restricted DFT |
| `results/structure_diagnostics.csv` | Diagnostics mapped back to the 3,945 structure records, with the existing AIQM1 standard deviations |
| `results/completion_summary.json` | Completed, failed and pending counts per batch |

Barriers are `E_TS − E_R` and `E_TS − Σ E_Pk`, converted from Hartree to kcal/mol. **No ZPE or thermal corrections are added**, consistent with the current raw electronic barrier target. If any product is incomplete, no full barrier is reported for that reaction. HF, FOD and DFT energies are never mixed.

An ORCA output must pass the exit-code, normal-termination, SCF-convergence and finite-energy checks; jobs that require stability analysis must also report stable in the last stability analysis. FOD jobs must have a finite FOD value; gradient jobs are also checked for `.engrad`. During collection, the SHA256 of completed outputs and actual inputs is re-checked, and modified or missing files are no longer used as successful results.

DFT timings for D12 are recorded directly by these jobs, so the same single points need not be computed again. The actual cost after deduplication is defined differently from the cost of computing each reaction independently; CC/DFT/model timing comparisons must use the same definition, hardware and program versions. CC, AIQM1 and model timings are not part of this DFT run.

## Relation to the settings of the Xiao Liu paper

The DFT calculations of Xiao Liu et al. use **Q-Chem 5.4 + def2-TZVP** with four functionals, ωB97X-D3, ωB97M-V, MN15 and ωB97M(2), with a spin-polarized initial guess and GDM. ORCA 5.0.4 was used for UHF stability and UCCSD(T)-F12 calculations, and Q-Chem for κ-OOMP2 and UCCSD ⟨S²⟩. [Original Methods](https://pubs.rsc.org/de-at/content/articlepdf/2025/cp/d5cp01181g)

The `d2` batch of this bundle uses ORCA + **def2-TZVPD** to match the OMol25 pretraining level of theory of UMA; it uses `TightSCF`, `DEFGRID3`, `Thresh=1e-12`, `TCut=1e-13` and RIJCOSX, corresponding to the main numerical settings given in the OMol25 paper. ωB97M-V uses the VV10 built into ORCA without additional D3/D4; the nonlocal term is treated post-SCF, the ORCA default. [OMol25 Appendix A](https://arxiv.org/html/2505.08762v1#A1), [ORCA B97-V documentation](https://www.faccts.de/docs/orca/6.0/manual/contents/detailed/model.html)

This is not an exact reproduction of the original Xiao Liu calculations. Low-cost UHF and FOD cannot reconstruct the κ-OOMP2 classification or replace spin-projected CC references. The existing ORCA outputs in this repository report version 6.1.1, which does not indicate the version used in that paper.

Geometries are taken from the current ZIP; `RDB7_xyz_old.zip` and the 854 separately reoptimized TSs are not mixed in. Historical model runs left only paths, without coordinate hashes, so the paths alone cannot prove that the coordinates on the training server were identical to the current ZIP. Before splitting errors into model error and DFT error, rerun inference on the XYZ files of this bundle or check the coordinate hashes on the training side.

## Documentation and reproduction

- `manifests/structure_map.csv`: original species, reactions, fragments, unique structures, original ZIP paths and checksums.
- `manifests/force_pilot.csv`: the 50 reactions, stratification attributes, perturbation amplitudes and coordinate hashes.
- `build_bundle.py`: rebuilds the inputs, only inside the original repository; not needed on the server. Refuses to overwrite when run records exist.

```bash
python3 -m unittest discover -s tests -v
```

The Python/Bash checks and output-parsing tests in this bundle only show that preparation and workflow checks pass; actual ORCA input parsing, SCF convergence and server execution are established by the pilot calculations.
