# AutoDock Pipeline — Technical & Scientific Audit

**Reviewer role:** Senior computational-chemistry software architect / computational chemist
**Date:** 2026-07-17
**Pipeline version reviewed:** working tree of `AutoDock_Pipeline` (git `main`, uncommitted)
**Audit type:** Architecture · code quality · scientific correctness · reproducibility · repository readiness

---

## 0. How to read this document

Every finding is written the same way so you can learn the reasoning, not just the fix:

- **What** — the concrete thing in the code.
- **Why it's wrong** — the principle it violates.
- **Severity** — how much it matters.
- **Scientific impact** — does it change the *results* or their *credibility*?
- **Fix** — the direction (not always the exact patch).

**Severity legend**

| Level | Meaning |
|---|---|
| 🔴 **Critical** | Produces wrong, non-reproducible, or misleading scientific results. Blocks publication. Fix before any real run. |
| 🟠 **High** | Materially weakens scientific validity or is a claimed feature that silently does nothing. |
| 🟡 **Medium** | Code quality / maintainability / reproducibility risk. Won't necessarily corrupt a result today, but will cause pain and erode trust. |
| 🟢 **Strength** | Done well. Keep it. Do not "refactor" it away. |

**Method & honesty boundary.** I read, in full, the code that determines scientific validity: the entry point, orchestrator, config, both docking code paths (`vina_engine`, `batch_docking`), box definition (`pocket_detector`), the redocking box builder and RMSD logic (`redocking_validator`, `rmsd_validator`), ligand fetch + prep, protein prep + conversion, and the score→rank→efficiency chain. I have **not yet** deeply read: the reporting modules, `interaction_analyzer`/`prolif_worker`, `cocrystal_detector`/`cocrystal_extractor`, `score_integrity`, `benchmark/*`, `config_loader`, `logger`. Those are covered in a second pass (see §7). I did not run the pipeline (no Vina binary / receptor in the review sandbox), so runtime claims below are derived from reading the code, and the two "always-null / always-default" bugs should be confirmed by one instrumented run on your machine.

---

## 1. Verdict (read this first)

This is **not** hopeless AI-slop, and it is **not** production-ready research software either. The truth is more interesting:

The pipeline contains genuinely sophisticated, above-average work — occupancy-aware alternate-location selection with provenance, symmetry-corrected redocking RMSD validation that honestly distinguishes "top pose reproduced the crystal" from "only a sampled pose did," and production-grade failure handling. Someone (you, directing the AI) had good scientific instincts.

But those good parts sit next to **two critical defects that invalidate the headline results**:

1. **The docking runs that actually screen your library are non-reproducible and use the wrong sampling settings** — the code path in production silently drops the random seed and every sampling parameter you configured (§2.1).
2. **The validation that is supposed to certify the protocol validates a *different* protocol than the one you run** — different search box *and* different sampling (§2.2).

The net effect: today, the pipeline can print a confident "VALIDATION PASSED / Top pose RMSD 1.2 Å" while the numbers in your results table came from a seedless, default-exhaustiveness run inside an oversized box that was never the thing validated. That specific gap — *validated protocol ≠ executed protocol* — is exactly what a competent reviewer or a Japanese lab PI will catch, and it is fixable.

**Bottom line:** the architecture's *bones* are better than you feared; the *scientific wiring* has crossed wires. Fixing the wiring (roughly a week of focused work) turns this into a credible portfolio piece. Shipping it as-is would actively hurt you if anyone technical looked closely.

---

## 2. Critical findings 🔴

### 2.1 — Production docking drops the seed and all sampling parameters (non-reproducible, wrong settings)

**What.** There are **three** separate places that build an AutoDock Vina command line:

| Code path | Passes seed? | Passes exhaustiveness / num_modes / energy_range? | Used in production? |
|---|:---:|:---:|:---:|
| `src/docking/vina_engine.py` (`VinaEngine.dock`) | ✅ | ✅ | ❌ **never imported anywhere** |
| `src/docking/batch_docking.py` (`BatchDocking.dock_one`, lines 163–194) | ❌ | ❌ | ✅ **this is the real one** |
| `src/validation/redocking_validator.py` (`_build_vina_command`, lines 553–608) | ✅ | ✅ | ✅ (validation only) |

`PipelineManager.run()` calls `BatchDocking(...).run()` for the actual screen. That command line contains only `--receptor --ligand --center_* --size_* --out`. It **omits** `--seed`, `--exhaustiveness`, `--num_modes`, `--energy_range`, and `--cpu`.

**Why it's wrong.** AutoDock Vina's search is stochastic. Without `--seed`, every run explores different random trajectories, so **the same ligand can produce different top scores and poses on repeat runs**. And without `--exhaustiveness 16 / --num_modes 20 / --energy_range 5`, Vina falls back to its built-in defaults (exhaustiveness 8, num_modes 9, energy_range 3). So the run you *documented* in `config.yaml` is not the run that *happened*. You have a clean, correct `VinaEngine` class that does all of this properly — and nothing calls it. The working command was re-implemented inline in `BatchDocking` and the parameters were lost in the copy.

**Severity.** 🔴 Critical. This is the single most damaging issue in the pipeline.

**Scientific impact.** Direct and severe. (a) *Reproducibility*: results cannot be regenerated — an automatic rejection criterion at any serious venue and the antithesis of "research-grade." (b) *Validity*: exhaustiveness 8 samples the pocket less thoroughly than the 16 you claim; low-exhaustiveness Vina runs have higher pose-prediction variance, so borderline rankings may be noise. (c) *Integrity*: your methods section would describe a protocol you did not execute.

**Fix.** Delete the duplication. There should be exactly **one** Vina invocation in the codebase. Route `BatchDocking` (and, ideally, the redocking validator) through `VinaEngine.dock()`, which already takes the box and reads all parameters from config. This simultaneously fixes §2.1 and the root cause of the triplication in §4.1. After the fix, assert in a test that the generated command contains `--seed` and the configured exhaustiveness.

---

### 2.2 — The redocking validation certifies a protocol you never run (box + sampling mismatch)

**What.** "Redocking" is the gold-standard control for a docking protocol: take a crystal structure whose ligand pose is known, re-dock that ligand, and check the RMSD to the true pose (< 2 Å = the protocol can reproduce reality). Your `redocking_validator` does this — well — but with a **different box and different sampling than production**:

- **Production box** (`pocket_detector.py`, lines 306–326): center = P2Rank's top-pocket center; size = **hardcoded 25 × 25 × 25 Å**, regardless of pocket or ligand.
- **Validation box** (`redocking_validator.py`, lines 448–551): center = midpoint of the **co-crystal ligand's own atoms**; size = **ligand span + padding, floored at a minimum**; the code even labels `box_source = "crystallographic reference ligand heavy-atom coordinates."`
- **Sampling**: validation passes `--seed`/`--exhaustiveness` (§2.1); production does not.

**Why it's wrong.** A validation is only meaningful if it exercises the *same* protocol as the real experiment. Here the validator centers on and tightly sizes to the *known answer* — a near-ideal "in-place" redock that is almost guaranteed to succeed — and runs it at full exhaustiveness with a fixed seed. Production, meanwhile, centers on a *predicted* pocket inside a fixed oversized cube, seedless, at half the exhaustiveness. A green "VALIDATION PASSED" therefore tells you almost nothing about the runs in your results table. (To be clear: a ligand-derived box is the *correct* way to do redocking **in isolation** — the defect is the disconnect, not the validator's box math.)

Separately, the fixed **25 Å cube is itself a scientific weakness** even ignoring the mismatch. 25³ = 15,625 Å³ is large for focused docking; it is not derived from the pocket geometry P2Rank actually gives you (which includes pocket points/residues), and it is not adaptive to ligand size. Larger boxes + fixed exhaustiveness = coarser sampling and more false positives. Vina's own guidance is to make the box just large enough to enclose the pocket and ligand with modest padding.

**Severity.** 🔴 Critical (as a validity *claim*); the box size alone is 🟠 High.

**Scientific impact.** The pipeline's central credibility claim ("we validated our docking against a crystal pose") does not hold as written. This is publication-blocking until the validated protocol equals the executed protocol.

**Fix (two coupled decisions, and I want your input before I implement):**
1. Make production box derivation *principled and reproducible* — derive center **and** size from the P2Rank pocket (e.g., bounding box of the pocket's predicted points/residues + a fixed padding, with a sane min/max), instead of a magic 25. Record the derived box in provenance.
2. Make validation run the **same** box-derivation and sampling logic as production, so a pass actually certifies the screen. Keep the crystal-ligand box too, but report it as a *second, complementary* check ("in-place redock") rather than the primary certification.

---

## 3. High-severity findings 🟠

### 3.1 — No pKa-aware protonation for protein or ligand (physiology ignored)

**What.** Receptor prep (`protein_converter.py`) calls Meeko `mk_prepare_receptor -p`, which adds hydrogens by geometry. Ligand prep (`ligand_preparation.py`) calls Meeko `mk_prepare_ligand`. A grep across `preparation/` finds **no** PROPKA, pdb2pqr, H++, `reduce`, OpenBabel `-p`, or Dimorphite-DL. Ligands are pulled from PubChem (`ligand_fetcher.py`) as their as-drawn (usually neutral) 3D form.

**Why it's wrong.** Binding happens at physiological pH (~7.4). At that pH, carboxylates are deprotonated, most amines are protonated, and histidine tautomer/charge state matters at the active site. Meeko's `-p` places hydrogens but does **not** assign pKa-dependent protonation states. Docking the wrong charge state changes both electrostatics and hydrogen-bond topology — it can move a pose and shift a score by more than the differences you rank on.

**Severity.** 🟠 High.

**Scientific impact.** For any ionizable compound (i.e., most drug-like molecules) the binding mode and score may be physically wrong. Reviewers routinely ask "how were protonation states assigned at pH 7.4?" — "we didn't" is not an acceptable answer for research-grade work.

**Fix.** Add an explicit, logged protonation stage: receptor via PROPKA/pdb2pqr (or at minimum document the assumption and pH); ligands via Dimorphite-DL or `obabel -p 7.4` before Meeko, ideally enumerating dominant protomers. Make pH a config value that is actually consumed (see §4.2).

### 3.2 — Ligand efficiency, LLE, and BEI are always null (dead feature reported as real)

**What.** `LigandEfficiency.run()` reads `heavy_atoms`, `logp`, and `molecular_weight` off each result dict. Nothing ever puts them there — the results carry only `ligand`, `pose`, `affinity`, `rank`. The module that was meant to compute them, `src/chemistry/descriptor_calculator.py`, is an **empty stub** (0 bytes). So `calculate_le` receives `None`, returns `None`, and every LE/LLE/BEI value written to your Excel/JSON/HTML reports is null.

**Why it's wrong.** A feature that is wired into the pipeline and printed in reports but silently produces nothing is worse than an absent feature — it looks complete. Ligand efficiency is also one of the more scientifically meaningful columns (raw affinity favors big greasy molecules; LE normalizes by size).

**Severity.** 🟠 High (silent, and in the reported output).

**Scientific impact.** No wrong numbers, but a headline metric is missing while appearing present. Also a minor sign-convention issue: LE is computed as `affinity/heavy_atoms` (negative) while LLE uses `-affinity - logp` — conventionally LE is reported positive as `-ΔG/N_heavy`. Fix the population bug and the sign together.

**Fix.** Implement `descriptor_calculator.py` with RDKit (heavy atom count, MolLogP, MW, and while you're there HBD/HBA/TPSA/rotatable bonds for filters), attach descriptors to each ligand result before the efficiency stage, and standardize the LE sign.

### 3.3 — `protein_preparation.py` prepares nothing; several protein config flags are inert

**What.** Despite its name, `ProteinPreparation.run()` only *parses and prints a summary* (atom/residue/chain/HETATM/water counts). It does not remove water, fix missing atoms/residues, cap termini, strip unwanted heteroatoms, or select a biological assembly. The real structural work is the altloc handling + Meeko call in `protein_converter.py`. Meanwhile `config.yaml` advertises `protein.remove_water: true`, `protein.prepare: true`, `ligands.add_hydrogen: true` — none of which are wired to behavior.

**Why it's wrong.** Naming implies a contract the code doesn't honor, and config keys imply capabilities that don't exist. A user who sets `remove_water: false` expecting waters retained gets whatever Meeko does by default either way. (Crystallographic waters can be mechanistically important; blanket handling should at least be a real, logged decision.)

**Severity.** 🟠 High (missing QC + misleading config).

**Scientific impact.** Whether waters/ions/cofactors are handled correctly is target-dependent and can matter a lot. Right now the pipeline makes no explicit, validated decision — it inherits Meeko defaults silently.

**Fix.** Either make `ProteinPreparation` do real, logged preparation (water/hetero handling, missing-atom check, optional protonation from §3.1) or rename it to `ProteinInspector` and delete the dead config keys. My recommendation: make it real, and have it emit a QC report (chain breaks, missing residues, gaps near the pocket) that the run records.

---

## 4. Medium-severity findings 🟡

### 4.1 — Triplicated Vina-command logic (root cause of §2.1)
Three hand-maintained copies of the Vina command line guarantee they drift — which is exactly how production lost its seed. One engine, imported everywhere. (Fixing §2.1 fixes this.)

### 4.2 — "Decorative" config: keys that do nothing
Confirmed inert or partially inert config: `parallel.workers` (docking loop is serial, §4.3), `pocket_detection.top_n` (hardcoded to `iloc[0]`), `checkpoint.*` / `cache.*` / `resume` (no implementation found in the run path), `ligands.add_hydrogen`, `protein.remove_water`. A config that lies is a reproducibility trap: you change a knob, nothing happens, and you draw a false conclusion. Fix: wire them, or delete them. A config key must either change behavior or not exist.

### 4.3 — Docking is serial despite a parallel config
`BatchDocking.run()` docks ligands one at a time. For a real library (thousands of compounds) this is the dominant time cost, and Vina is embarrassingly parallel across ligands. Fix: a process pool over ligands with `workers` from config; keep per-ligand determinism (each still gets `--seed`).

### 4.4 — Inconsistent project-root resolution (portability bug)
`pocket_detector.py` and `ligand_fetcher.py` resolve paths from `Path.cwd()` (and some paths are hardcoded relative, e.g. `data/ligands/compound_list.txt`), while `protein_converter.py` uses `Path(__file__).resolve().parents[2]`. Running the pipeline from any directory other than the repo root will send some modules to the wrong place. Fix: one canonical `project_root` (from `__file__`), injected via config/context, used everywhere.

### 4.5 — `print()` instead of logging, pipeline-wide
Almost every module narrates with `print()`; `PipelineLogger` exists but is used only for banner lines. Consequences: run logs are incomplete (stdout isn't captured to the log file), no levels/timestamps, hard to debug a failed overnight screen. Fix: replace `print` with module loggers; keep console output via a handler.

### 4.6 — Fragile ligand identity handling
`ligand_preparation.py` splits the SDF naively on `$$$$` and uses the record's first line as the molecule name, then matches prepared PDBQTs back by filename stem. Duplicate/blank titles or characters Meeko sanitizes will mis-attribute successes/failures. Fix: parse with RDKit, assign stable unique IDs, and carry the ID (not a title string) through the pipeline.

### 4.7 — Bare `except Exception` swallowing in ligand fetch
`ligand_fetcher.py` catches every exception per compound and just appends to `failed`, hiding whether the cause was a network error, a not-found ID, or a parse failure. Fix: catch specific exceptions, log the reason, and surface it in the failure report.

### 4.8 — Version-string chaos
`config.yaml` says `version: 5.0`, `run_pipeline.py` says "v5", `pipeline_manager.py` logs "v11." Pick one source of truth (e.g., `__version__` in the package) and read it everywhere. Small thing; signals discipline.

---

## 5. Strengths — keep these 🟢

These are genuinely good and above the level of typical student/AI pipelines. Do **not** let a future refactor erase them.

- **Symmetry-aware redocking RMSD** with a 2.0 Å threshold, and an honest split between "top-ranked pose reproduced the crystal" (`PASS_TOP_RANKED`) vs "only a sampled pose did" (`PASS_SAMPLED_NOT_TOP_RANKED`). Symmetry-corrected RMSD is the *correct* way to score redocking and is commonly gotten wrong. (`rmsd_validator.py`)
- **Occupancy-aware, per-residue alternate-location selection** with deterministic tie-breaks and a provenance JSON of every decision. This is reproducible, defensible, and exactly what crystallographic prep should do. (`protein_converter.py`)
- **Fault-tolerant ligand preparation** — batch first, then isolate each failure, retry in a temp dir, classify the failure reason, and write a `failed_ligands.csv` audit. Production-minded. (`ligand_preparation.py`)
- **Robust docking failure handling** — per-ligand failure classification, an attempted == success + failed reconciliation check, and a machine-readable summary JSON. (`batch_docking.py`)
- **Fail-loud-not-silent validation policy** — a redocking failure is surfaced with a warning and results are preserved for investigation, not discarded. Good scientific ethics. (`pipeline_manager.py`)
- **Right tool choices** — Meeko for prep, P2Rank (ML) for pocket detection, an abstract `BaseDockingEngine` so engines can be swapped. The intended design is sound; it just isn't fully wired.

---

## 6. Repository readiness (portfolio-facing)

Your explicit goal is GitHub repositories that convince a Japanese CADD lab you can build research software. On that axis, independent of the science:

- 🔴 **`README.md` is 0 bytes.** For a portfolio centerpiece this is the first thing a reviewer opens, and it's empty. Needs: what it does, a workflow diagram, install, a worked example with expected output, the validation story, and limitations.
- 🔴 **No tests exist.** `tests/` is empty. There is not a single unit or integration test. For "research-grade automation," a test suite is table stakes (and it's how we lock in the §2 fixes so they never regress).
- 🟠 **Version control is barely used.** One commit ("Initial release"), and the working tree has since diverged by ~16k lines that were never committed. There is no history showing how the work evolved — reviewers read that as inability to work in a team. (We fix this today; see below.)
- 🟠 **23 empty stub modules** create "architecture theater": `chemistry/` (all three files), `databases/chembl.py` + `pdb.py`, all of `utils/`, `plugins/`, `visualization/pose_export.py`. The tree implies capabilities that don't exist. Either implement or delete; empty files that look like features are a credibility risk.
- 🟡 **Stray artifacts in the repo root:** `notebook.docx` (353 KB) and ad-hoc scripts `diagnose_interactions.py`, `inspect_altlocs.py`. Move debugging scripts to `scripts/` or delete; keep binaries out.
- 🟢 **`.gitignore` is actually good** — outputs, tools, venvs, generated files, backups are all ignored, and no outputs are tracked. Solid foundation.

---

## 7. What I have not reviewed yet (honest scope)

Deferred to the next pass, so you know this audit is not yet complete: `reporting/*` (excel/html/json/csv/interaction), `analysis/interaction_analyzer.py` + `prolif_worker.py` (ProLIF interaction fingerprints — scientifically important, need to verify correctness), `validation/cocrystal_detector.py` + `cocrystal_extractor.py` + `score_integrity.py`, `benchmark/*`, `core/config_loader.py`, `core/logger.py`, `core/run_archiver.py` / `run_cleaner.py`. No verdicts are implied for these yet.

---

## 8. What specifically would block publication

1. Non-reproducible docking (no seed) and executed-≠-documented sampling settings (§2.1).
2. Validation that doesn't test the production protocol (§2.2).
3. No stated protonation/pH treatment for receptor or ligands (§3.1).
4. Unjustified, non-adaptive search box (§2.2, box portion).
5. No positive/negative controls beyond the (disconnected) redock, and no reported score reproducibility/variance across seeds.
6. No tests / no reproducible environment lockfile → results can't be independently regenerated.

None of these are fatal to the *approach*. All are fixable.

---

## 9. Prioritized fix roadmap

Ordered by scientific impact per unit effort. Each is a reviewable commit on the audit branch.

| # | Fix | Addresses | Effort | Why this order |
|---|---|---|:---:|---|
| 1 | Single Vina engine; restore seed + all sampling params in production | §2.1, §4.1 | S | Highest-impact, lowest-risk. Makes results reproducible immediately. |
| 2 | Principled, reproducible box derivation from the P2Rank pocket; unify production & validation box/sampling | §2.2 | M | Restores the meaning of validation. |
| 3 | Implement `descriptor_calculator`; populate descriptors; fix LE/LLE/BEI + sign | §3.2 | S | Turns a dead reported feature real. |
| 4 | Explicit, logged protonation stage (receptor + ligand) with pH in config | §3.1 | M | Removes the biggest silent physical-validity gap. |
| 5 | Wire or delete decorative config; make `ProteinPreparation` real (or rename) | §3.3, §4.2 | S | Config stops lying; QC becomes real. |
| 6 | Parallelize docking; unify project-root; `print`→logging | §4.3–4.5 | M | Performance + robustness + debuggability. |
| 7 | Tests (unit + one tiny end-to-end), README, workflow diagram | §6 | M | Locks in 1–6 and makes the repo portfolio-ready. |

**Guardrail for every code fix:** it lands on a branch, as its own commit, with a one-paragraph rationale, and — wherever it touches scientific behavior — a test that would fail on the old code and pass on the new. That is how we make sure "fixing" never silently changes a result you can't see.
