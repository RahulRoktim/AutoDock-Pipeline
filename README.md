# AutoDock Pipeline

An automated, reproducible **structure-based virtual screening** pipeline built on
AutoDock Vina. Given a protein target and a set of small molecules, it prepares
both, predicts a binding pocket, docks every ligand, analyses the poses and
interactions, and — crucially — **validates its own docking protocol against a
crystallographic reference** before reporting results.

The pipeline is designed for research use: deterministic runs, explicit
provenance, structural quality control, and a redocking validation gate that
refuses to present results without disclosing whether the protocol can
reproduce a known binding pose.

> **Status:** actively being hardened. See [`docs/TECHNICAL_AUDIT.md`](docs/TECHNICAL_AUDIT.md)
> for a full technical + scientific self-audit and the current fix roadmap.

---

## Scientific workflow

```mermaid
flowchart TD
    A[Receptor PDB] --> B[Protein preparation<br/>pKa protonation @ pH 7.4 · QC]
    B --> C[Receptor PDBQT<br/>occupancy-aware altloc selection]
    D[Ligand IDs / SMILES] --> E[Fetch from PubChem]
    E --> F[Standardize + protonate @ pH 7.4<br/>salt strip · dominant protomer · 3D embed]
    F --> G[Ligand PDBQT via Meeko<br/>fault-tolerant, per-failure audit]
    A --> H[Pocket detection<br/>P2Rank]
    C --> I[Docking · AutoDock Vina<br/>fixed seed · configured exhaustiveness]
    G --> I
    H --> I
    I --> J[Score parsing + ranking]
    J --> K[Descriptors + ligand efficiency<br/>LE / LLE / BEI]
    J --> L[Interaction analysis · ProLIF]
    K --> M[Reports · CSV / Excel / JSON / HTML]
    L --> M
    C --> N[Redocking validation<br/>symmetry-aware RMSD vs co-crystal ligand]
    M --> O[Results]
    N --> O
```

## Key features

- **Reproducible docking.** Every Vina run is built by a single command builder
  that always applies the configured seed and sampling parameters, so results
  regenerate exactly.
- **Physiological protonation.** Ligands are standardized and protonated at
  pH 7.4 (Dimorphite-DL); receptors are protonated with PDB2PQR + PROPKA. Charge
  states are assigned, not assumed.
- **Structural QC.** Receptor preparation reports backbone gaps (missing
  residues/loops), missing atoms, and unknown/hetero groups to a provenance JSON.
- **Occupancy-aware receptor cleanup.** Alternate conformations are resolved
  per residue by occupancy with deterministic tie-breaks, and every decision is
  logged.
- **Self-validating.** A redocking stage re-docks a co-crystallized reference
  ligand and reports a symmetry-corrected RMSD against the crystal pose,
  distinguishing "top-ranked pose reproduced the crystal" from "only a sampled
  pose did." Failures are surfaced, never silently discarded.
- **Fault-tolerant screening.** Ligand prep and docking isolate, classify, and
  audit per-molecule failures instead of aborting the batch.
- **Multiple report formats.** CSV, Excel, JSON, and HTML, plus PyMOL
  visualization scripts.

## Installation

The pipeline needs a Python environment plus two external tools (AutoDock Vina
and P2Rank) that are installed separately.

```bash
# Option A - conda (recommended)
conda env create -f environment.yml
conda activate autodock_pipeline

# Option B - pip
pip install -r requirements.txt
```

External tools (configure their paths in `config/tools.yaml`):

- **AutoDock Vina** — the docking engine.
- **P2Rank** — ML binding-pocket prediction.

## Quickstart

```bash
# 1. Put your receptor at data/proteins/receptor.pdb
# 2. List ligand PubChem CIDs (one per line) in data/ligands/compound_list.txt
# 3. Point config/tools.yaml at your local Vina and P2Rank executables
# 4. Run
python run_pipeline.py
```

Results are written under `output/` (reports in `output/reports/`).

## Configuration

All behavior is driven by `config/config.yaml`. Highlights:

| Setting | Meaning |
|---|---|
| `docking.exhaustiveness` | Vina search thoroughness (default 16) |
| `docking.seed` | Fixed RNG seed for reproducibility (default 42) |
| `docking.box_size` | Search-box edge in Å (default 25) |
| `ligands.protonation.ph` | pH for ligand protonation (default 7.4) |
| `protein.protonation.ph` | pH for receptor protonation (default 7.4) |
| `protein.remove_water` | Drop crystallographic waters during prep |

Every setting that appears in the config changes real behavior; there are no
decorative options.

## Outputs

```
output/
├── prepared/      prepared receptor + preparation QC JSON
├── pockets/       P2Rank pocket predictions
├── pdbqt/         prepared receptor & ligand PDBQT files
├── docking/       Vina poses, failure audit, docking summary
├── interactions/  per-ligand interaction analyses
└── reports/       CSV / Excel / JSON / HTML result tables
```

## Validation & reproducibility

- **Redocking RMSD control** — the docking protocol is validated by re-docking a
  co-crystallized reference ligand and computing a symmetry-aware RMSD to the
  crystal pose (pass threshold 2.0 Å).
- **Deterministic** — a fixed seed and deterministic preparation make runs
  reproducible.
- **Provenance** — receptor preparation, altloc selection, and docking failures
  are all written to machine-readable JSON/CSV.

## Testing

```bash
pytest
```

The suite includes regression tests that guard the critical scientific
invariants (e.g. that production docking always carries the seed, and that
ligands are protonated to the correct charge state at pH 7.4).

## Limitations & assumptions

Stated honestly, as a research tool should:

- The search box is currently a fixed-size cube centered on the top predicted
  pocket. Deriving the box from pocket geometry is planned (see the audit).
- One protomer/conformer per ligand is docked by default; multi-protomer
  enumeration is available but off by default.
- Redocking validation requires a co-crystallized reference ligand; without one,
  the protocol cannot be crystallographically validated for that target.
- Docking scores are approximate binding free energies and should be treated as
  a ranking/enrichment signal, not quantitative affinities.

## Project structure

```
AutoDock_Pipeline/
├── run_pipeline.py         entry point
├── config/                 YAML configuration
├── src/
│   ├── core/               orchestration, config, logging
│   ├── preparation/        protein & ligand preparation
│   ├── docking/            Vina engine + batch docking
│   ├── analysis/           scoring, ranking, efficiency, interactions
│   ├── validation/         redocking / RMSD / score-integrity validation
│   └── reporting/          CSV / Excel / JSON / HTML reports
├── tests/                  test suite
└── docs/                   technical audit & documentation
```

## License

See repository license.
