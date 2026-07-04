# AutoDock Pipeline

An automated, pocket-guided molecular docking and protein–ligand interaction analysis workflow for structure-based virtual screening.

The pipeline integrates ligand retrieval, receptor and ligand preparation, binding-pocket prediction, batch molecular docking, docking-score ranking, ligand-efficiency analysis, docked-pose interaction profiling, visualization, experiment archiving, and automated scientific reporting into a reproducible Python workflow.

---

## Overview

Molecular docking studies often require repetitive manual work across multiple tools: downloading compounds, preparing ligands, converting structures, identifying a binding pocket, configuring docking coordinates, running each ligand separately, extracting scores, ranking compounds, and analyzing protein–ligand interactions.

This project automates those stages into a single workflow.

### Input

- A receptor structure in PDB format
- A list of PubChem compound IDs

### Workflow

```text
Protein Structure + Compound List
                |
                v
        Input Validation
                |
                v
      Previous Run Archiving
                |
                v
        Output Cleanup
                |
                v
       Protein Preparation
                |
                v
     Automatic Ligand Retrieval
                |
                v
       Receptor Conversion
                |
                v
        Ligand Preparation
                |
                v
    Binding-Pocket Prediction
             P2Rank
                |
                v
    Automatic Docking-Box Setup
                |
                v
       Batch Molecular Docking
          AutoDock Vina
                |
                v
        Docking Score Parsing
                |
                v
          Ligand Ranking
                |
                v
       Docking Statistics
                |
                v
       Ligand Efficiency
                |
                v
 Protein-Ligand Interaction Analysis
              ProLIF
                |
                v
      Interaction Fingerprints
                |
                v
     Binding-Residue Identification
                |
                v
 Visualization + Scientific Reporting
```

---

## Key Features

### Automated Ligand Retrieval

PubChem compound IDs are read from:

```text
data/ligands/compound_list.txt
```

The requested compounds are automatically retrieved and assembled into a ligand dataset for downstream preparation.

---

### Protein Preparation

The receptor structure is processed before docking.

The pipeline also summarizes structural information including:

- atom count
- residue count
- chain count
- heteroatom count

---

### Binding-Pocket Prediction

P2Rank is used to identify predicted ligand-binding pockets.

The highest-ranked predicted pocket is automatically selected and converted into an AutoDock Vina search box.

This reduces manual docking-box configuration.

---

### Batch Molecular Docking

Prepared ligands are automatically docked against the receptor using AutoDock Vina.

The pipeline:

- runs docking for every prepared ligand
- stores docked poses
- extracts Vina binding affinities
- ranks compounds by docking score

---

### Docking Statistics

The pipeline automatically calculates summary statistics for a docking experiment, including:

- best binding affinity
- worst binding affinity
- mean affinity
- median affinity
- standard deviation

---

### Ligand Efficiency Analysis

Ligand-efficiency analysis is included as an additional compound-evaluation metric.

This provides a size-normalized complement to raw docking affinity when comparing docked ligands.

---

### Protein–Ligand Interaction Analysis

Validated Vina docked poses are analyzed using ProLIF.

The interaction-analysis stage detects:

- hydrogen bonds
- hydrophobic contacts
- π–π stacking
- π–cation interactions
- salt bridges
- metal interactions
- halogen bonds
- binding residues

Interaction fingerprints are generated for every successfully analyzed ligand.

---

### Strict Interaction Validation

Interaction-analysis failures are not silently replaced with zero-valued results.

For every ranked ligand, the pipeline requires:

- a valid docked pose
- successful ProLIF worker execution
- complete interaction data
- a generated interaction fingerprint
- a generated LigNetwork file

If one or more ligands fail interaction analysis, the interaction stage raises an error and the pipeline is not reported as successfully completed.

---

### Interactive Interaction Networks

ProLIF LigNetwork HTML files are generated for analyzed docked poses.

These interactive networks provide atom-level ligand visualization and residue-level interaction information.

---

### PyMOL Visualization

The pipeline automatically generates a PyMOL script for visualization of:

- the receptor
- ranked docked ligand poses

This allows docking results to be inspected in a molecular visualization environment.

---

### Automated Scientific Reporting

The reporting system automatically generates:

- ranked docking CSV
- interaction-analysis CSV
- structured Excel workbook
- JSON report
- HTML dashboard
- PDF interaction report
- SVG interaction-profile figures
- 600 DPI PNG interaction-profile figures
- ProLIF interaction fingerprints
- interactive LigNetwork HTML files
- PyMOL visualization script

The static SVG and PNG interaction-profile figures summarize interaction counts.

They should not be interpreted as structural 2D ligand–residue diagrams.

Structural interaction visualization is provided by the ProLIF LigNetwork output.

---

## Project Structure

```text
AutoDock-Pipeline/
|
|-- config/
|   |-- config.yaml
|   |-- targets.yaml
|   `-- tools.yaml
|
|-- data/
|   |-- ligands/
|   |   `-- compound_list.txt
|   |
|   `-- proteins/
|       `-- receptor.pdb
|
|-- src/
|   |
|   |-- analysis/
|   |   |-- interaction_analyzer.py
|   |   |-- ligand_efficiency.py
|   |   |-- prolif_worker.py
|   |   |-- ranking.py
|   |   |-- score_parser.py
|   |   `-- statistics.py
|   |
|   |-- chemistry/
|   |
|   |-- core/
|   |   |-- config_loader.py
|   |   |-- exceptions.py
|   |   |-- logger.py
|   |   |-- pipeline_manager.py
|   |   |-- run_archiver.py
|   |   `-- run_cleaner.py
|   |
|   |-- databases/
|   |
|   |-- docking/
|   |   |-- base_engine.py
|   |   |-- batch_docking.py
|   |   `-- vina_engine.py
|   |
|   |-- plugins/
|   |
|   |-- preparation/
|   |   |-- ligand_fetcher.py
|   |   |-- ligand_preparation.py
|   |   |-- pocket_detector.py
|   |   |-- protein_converter.py
|   |   `-- protein_preparation.py
|   |
|   |-- reporting/
|   |   |-- csv_report.py
|   |   |-- excel_report.py
|   |   |-- html_report.py
|   |   |-- interaction_report.py
|   |   `-- json_report.py
|   |
|   |-- utils/
|   |
|   `-- visualization/
|       |-- pose_export.py
|       `-- pymol_generator.py
|
|-- environment.yml
|-- requirements.txt
|-- run_pipeline.py
`-- README.md
```

Generated outputs, experiment archives, and external software installations are excluded from version control.

---

## Core Technologies

The workflow uses:

- Python
- AutoDock Vina 1.2.7
- P2Rank
- Meeko
- ProLIF
- RDKit
- MDAnalysis
- Open Babel
- pandas
- matplotlib
- openpyxl
- ReportLab
- PyMOL

AutoDock Vina and P2Rank are treated as external tools and are not bundled with this repository.

Their local executable paths are configured in:

```text
config/tools.yaml
```

---

## Installation

Clone the repository:

```bash
git clone https://github.com/RahulRoktim/AutoDock-Pipeline.git
cd AutoDock-Pipeline
```

Create the primary Conda environment:

```bash
conda env create -f environment.yml
conda activate autodock_pipeline
```

AutoDock Vina and P2Rank must be installed separately.

The default project-relative tool locations are:

```text
tools/AutoDockVina/vina.exe
tools/p2rank/prank.bat
```

Alternative locations can be configured in:

```text
config/tools.yaml
```

### Interaction-Analysis Environment

The current implementation executes ProLIF interaction analysis through an isolated Python environment to avoid binary dependency conflicts encountered during development.

The ProLIF worker is executed as a subprocess by the main pipeline.

The interaction-analysis Python executable must therefore be configured for the local system before reproducing the complete workflow.

---

## Input

### Receptor

Place the receptor structure at:

```text
data/proteins/receptor.pdb
```

### Compound List

Add one PubChem CID per line to:

```text
data/ligands/compound_list.txt
```

Example:

```text
2244
3672
5280343
969516
```

The ligand dataset is generated automatically and is not tracked by Git.

---

## Running the Pipeline

Activate the primary environment:

```bash
conda activate autodock_pipeline
```

Run:

```bash
python run_pipeline.py
```

The workflow then executes the configured docking and interaction-analysis stages.

---

## Generated Outputs

Pipeline results are written to:

```text
output/
|
|-- cache/
|-- docking/
|-- figures/
|   `-- interactions/
|
|-- interactions/
|-- logs/
|-- pdbqt/
|-- pockets/
|-- poses/
|-- prepared/
|-- pymol/
`-- reports/
```

### Docking Outputs

The workflow stores:

- prepared receptor structures
- prepared ligand structures
- PDBQT files
- predicted pocket information
- docked poses
- ranked docking results

### Interaction Outputs

For every successfully analyzed ligand:

```text
*_fingerprint.pkl
*_interactions.json
*_lignetwork.html
```

### Scientific Reports

The reporting stage generates:

```text
ranked_results.csv
interaction_results.csv
Docking_Report.xlsx
Docking_Report.json
Docking_Report.html
Interaction_Report.pdf
```

Interaction-profile figures are generated in:

```text
output/figures/interactions/
```

in both SVG and 600 DPI PNG formats.

---

## Experiment Archiving

Previous experiment results are archived before a new run.

Timestamped experiment directories preserve relevant inputs and generated results for later inspection.

This reduces the risk of mixing files from separate docking experiments and improves workflow traceability.

Generated experiment archives are excluded from Git version control.

---

## Scientific Scope and Limitations

This pipeline is designed for automated structure-based virtual screening and post-docking interaction analysis.

The workflow does **not** claim that docking scores represent experimental binding affinity.

It does not independently establish:

- biological activity
- clinical efficacy
- compound safety
- pharmacokinetic suitability
- therapeutic effectiveness

The pipeline does not replace:

- experimental binding assays
- biological validation
- toxicity studies
- molecular dynamics simulations where conformational dynamics are required

AutoDock Vina scores are treated as computational ranking metrics within the limitations of the docking scoring function.

Predicted protein–ligand interactions are derived from computationally generated docked poses and therefore depend on docking-pose quality.

---

## Current Validation Status

The engineering workflow has been tested for complete automated execution from receptor and compound input through docking, interaction analysis, and report generation.

Formal docking-protocol validation through co-crystallized ligand redocking and RMSD-based pose reproduction is planned.

Until formal redocking validation is completed, this repository should be considered a workflow-development and computational screening project rather than a validated docking protocol.

---

## Planned Development

Future scientific development includes:

- co-crystallized ligand redocking
- RMSD-based pose reproduction analysis
- validation across multiple protein–ligand systems
- docking-workflow benchmarking
- standardized cross-pipeline data exchange
- integration with independent QSAR workflows
- integration with an independent ADMET profiling pipeline
- multi-parameter hit prioritization

---

## Project Objective

The objective of this project is to reduce repetitive manual operations in molecular docking studies while preserving modular analysis stages, traceable outputs, and reproducible experiment organization.

The project was developed as part of my training in computational drug discovery and computer-aided drug design.

---

## Author

**Rahul Roktim**

BPharm Student

Research interests:

- Computer-Aided Drug Design
- AI-Driven Drug Discovery
- Molecular Docking
- Virtual Screening
- QSAR
- Computational Chemistry
- Machine Learning for Drug Discovery

---

## Disclaimer

This software is intended for research and educational use.

Computational predictions and molecular docking results generated by this workflow should not be interpreted as clinical, therapeutic, or experimental evidence without appropriate scientific validation.
