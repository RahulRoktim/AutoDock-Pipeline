"""
docking_replicates.py

Replicate-based uncertainty quantification for the docking ranking.

Why this exists
---------------
A single Vina run at one seed gives a *point estimate* of the score. That is
reproducible (same seed -> same number) but says nothing about whether a
compound's rank is *robust* or just an artefact of one stochastic search.
Reviewers of a virtual screen routinely ask "is this rank real or seed noise?".
This stage answers that: it re-docks the top-K ligands under N different RNG
seeds and reports, per compound,

    * score mean +/- 95% confidence interval (t-based),
    * score standard deviation,
    * rank mean / rank standard deviation across seeds,
    * a high/low RANK CONFIDENCE verdict,

and, for the whole set, Kendall's W (coefficient of concordance) - a single
number for how consistent the ranking is across seeds.

Design contract
---------------
* Target-agnostic: nothing about the protein/ligands is hardcoded; it operates
  on whatever ranked_results/ligands it is given.
* Off by default: docking.replicates == 1 -> the stage is a no-op, so existing
  single-seed runs are byte-for-byte unchanged.
* Guarded: raising here must never break a completed screen (the caller wraps
  it in try/except); internally, a failed replicate dock is dropped, not fatal.
* Pure-python statistics (no numpy/scipy dependency) so the maths is unit
  testable anywhere.

Cost: ~ K * N Vina runs. Bounded by replicate_top_k, not the whole library.
"""

import csv
import json
import math
import shutil
from pathlib import Path

from src.docking.vina_engine import VinaEngine
from src.analysis.score_parser import ScoreParser


# Two-sided 95% Student-t critical values by degrees of freedom (n-1).
# For df > 30 the normal approximation (1.96) is used. Keeping this inline
# avoids a scipy dependency for a handful of small-sample CIs.
_T95 = {
    1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365,
    8: 2.306, 9: 2.262, 10: 2.228, 11: 2.201, 12: 2.179, 13: 2.160,
    14: 2.145, 15: 2.131, 16: 2.120, 17: 2.110, 18: 2.101, 19: 2.093,
    20: 2.086, 21: 2.080, 22: 2.074, 23: 2.069, 24: 2.064, 25: 2.060,
    26: 2.056, 27: 2.052, 28: 2.048, 29: 2.045, 30: 2.042,
}


def _t_critical_95(n):
    df = n - 1
    if df <= 0:
        return None
    return _T95.get(df, 1.96)


def _mean(values):
    return sum(values) / len(values) if values else None


def _sample_std(values):
    """Sample standard deviation (ddof=1). None if fewer than 2 values."""
    n = len(values)
    if n < 2:
        return None
    mu = _mean(values)
    var = sum((v - mu) ** 2 for v in values) / (n - 1)
    return math.sqrt(var)


def _ranks_ascending(score_by_item):
    """Map {item: score} -> {item: rank}, rank 1 = most negative (best).

    Ties receive the average of the ranks they span (standard fractional
    ranking), so a tie does not spuriously inflate rank variance.
    """
    ordered = sorted(score_by_item.items(), key=lambda kv: kv[1])
    ranks = {}
    i = 0
    while i < len(ordered):
        j = i
        while j + 1 < len(ordered) and ordered[j + 1][1] == ordered[i][1]:
            j += 1
        avg_rank = (i + 1 + j + 1) / 2.0  # 1-based average over the tie block
        for k in range(i, j + 1):
            ranks[ordered[k][0]] = avg_rank
        i = j + 1
    return ranks


def _kendall_w(rank_matrix):
    """Kendall's coefficient of concordance W over complete rankings.

    rank_matrix: list (per seed) of {item: rank} dicts. Only items ranked by
    EVERY seed (complete cases) are used. Returns W in [0, 1] (1 = seeds agree
    perfectly) or None if under-determined.
    """
    if len(rank_matrix) < 2:
        return None
    common = set(rank_matrix[0])
    for r in rank_matrix[1:]:
        common &= set(r)
    n = len(common)
    m = len(rank_matrix)
    if n < 2:
        return None
    rank_sums = {item: sum(r[item] for r in rank_matrix) for item in common}
    mean_rs = sum(rank_sums.values()) / n
    s = sum((rs - mean_rs) ** 2 for rs in rank_sums.values())
    denom = (m ** 2) * (n ** 3 - n)
    if denom == 0:
        return None
    return 12.0 * s / denom


class DockingReplicates:

    def __init__(self, config):
        self.config = config or {}
        self.project_root = Path(__file__).resolve().parents[2]

        docking = self.config.get("docking", {}) or {}
        self.n_replicates = int(docking.get("replicates", 1))
        self.top_k = int(docking.get("replicate_top_k", 10))
        self.base_seed = int(docking.get("seed", 42))

        exhaustiveness = docking.get("replicate_exhaustiveness", None)
        self.replicate_exhaustiveness = (
            None if exhaustiveness in (None, "", "null")
            else int(exhaustiveness)
        )

        self.ci_halfwidth_threshold = float(
            docking.get("ci_halfwidth_threshold", 0.5)
        )
        self.rank_std_threshold = float(
            docking.get("rank_std_threshold", 0.75)
        )

        explicit = docking.get("replicate_seeds", None)
        if explicit:
            self.seeds = [int(s) for s in explicit][: self.n_replicates]
        else:
            # Deterministic, reproducible seed set that INCLUDES the production
            # seed first, so seed[0] reproduces the main run and the rest sample
            # the search distribution around it.
            self.seeds = [
                self.base_seed + i for i in range(self.n_replicates)
            ]

        reports = self.config.get("paths", {}).get("reports", "output/reports")
        self.reports_dir = Path(reports)
        if not self.reports_dir.is_absolute():
            self.reports_dir = self.project_root / self.reports_dir
        self.reports_dir.mkdir(parents=True, exist_ok=True)

        self.replicate_dir = (
            self.project_root / "output" / "docking" / "replicates"
        )

        self.engine = VinaEngine(self.config)

    # ---- helpers --------------------------------------------------------

    def _ligand_path_index(self, ligands):
        """Map ligand stem -> prepared input PDBQT path (what was docked)."""
        index = {}
        for lig in ligands:
            index[Path(lig).stem] = Path(lig)
        return index

    def _select_top_k(self, ranked_results):
        scored = [
            r for r in ranked_results
            if isinstance(r.get("affinity"), (int, float))
        ]
        scored.sort(key=lambda r: r["affinity"])  # most negative first
        return scored[: self.top_k]

    def _dock_seed(self, ligand_path, docking_box, seed, out_dir):
        """One Vina run at a given seed; return best affinity or None."""
        out_dir.mkdir(parents=True, exist_ok=True)
        pose = out_dir / f"{ligand_path.stem}_seed{seed}.pdbqt"
        if pose.exists():
            pose.unlink()
        command = self.engine.build_command(
            receptor=self.receptor,
            ligand=ligand_path,
            docking_box=docking_box,
            output_pose=pose,
            exhaustiveness=self.replicate_exhaustiveness,
            seed=seed,
        )
        import subprocess
        try:
            result = subprocess.run(
                command, capture_output=True, text=True, check=False,
                timeout=self._timeout,
            )
        except subprocess.TimeoutExpired:
            return None
        if result.returncode != 0 or not pose.exists():
            return None
        return ScoreParser([]).parse_pose(pose)

    # ---- main -----------------------------------------------------------

    def run(self, ranked_results, ligands, receptor, docking_box):
        if self.n_replicates <= 1:
            return None  # feature disabled -> no-op, single-seed run unchanged

        self.receptor = Path(receptor)
        docking_cfg = self.config.get("docking", {}) or {}
        self._timeout = int(docking_cfg.get("timeout_seconds", 600))

        top = self._select_top_k(ranked_results)
        if not top:
            print("Replicate uncertainty: no scored ligands - skipped.")
            return None

        path_index = self._ligand_path_index(ligands)

        print()
        print("=" * 60)
        print("Replicate Uncertainty Quantification")
        print("=" * 60)
        print(
            f"Re-docking top {len(top)} ligand(s) under {self.n_replicates} "
            f"seeds {self.seeds} "
            f"(exhaustiveness "
            f"{self.replicate_exhaustiveness or self.engine.exhaustiveness})."
        )

        # scores[ligand] = list of (seed, affinity)
        scores = {r["ligand"]: [] for r in top}
        # per-seed score dict for ranking
        per_seed = {seed: {} for seed in self.seeds}

        for r in top:
            name = r["ligand"]
            ligand_path = path_index.get(name)
            if ligand_path is None or not ligand_path.exists():
                print(f"  {name}: input PDBQT not found - skipped")
                continue
            for seed in self.seeds:
                out_dir = self.replicate_dir / f"seed_{seed}"
                affinity = self._dock_seed(
                    ligand_path, docking_box, seed, out_dir
                )
                if affinity is not None:
                    scores[name].append((seed, affinity))
                    per_seed[seed][name] = affinity
            got = len(scores[name])
            print(f"  {name}: {got}/{self.n_replicates} replicate scores")

        # per-seed rankings (only ligands scored in that seed)
        rank_matrix = []
        for seed in self.seeds:
            if len(per_seed[seed]) >= 2:
                rank_matrix.append(_ranks_ascending(per_seed[seed]))

        records = self._summarise(top, scores, rank_matrix)
        kendall_w = _kendall_w(rank_matrix)

        self._write_csv(records)
        self._write_summary(records, kendall_w)
        self._print_summary(records, kendall_w)
        self._cleanup_poses()
        return records

    def _summarise(self, top, scores, rank_matrix):
        # collect each ligand's rank across seeds
        ranks_by_ligand = {}
        for ranks in rank_matrix:
            for name, rank in ranks.items():
                ranks_by_ligand.setdefault(name, []).append(rank)

        single_seed = {r["ligand"]: r.get("affinity") for r in top}

        records = []
        for r in top:
            name = r["ligand"]
            affinities = [a for _, a in scores.get(name, [])]
            n_ok = len(affinities)
            mean = _mean(affinities)
            std = _sample_std(affinities)
            sem = (std / math.sqrt(n_ok)) if (std is not None and n_ok) else None
            t = _t_critical_95(n_ok)
            half = (t * sem) if (t is not None and sem is not None) else None

            rank_list = ranks_by_ligand.get(name, [])
            rank_mean = _mean(rank_list)
            rank_std = _sample_std(rank_list)

            confidence = self._confidence(half, rank_std, n_ok)

            records.append({
                "ligand": name,
                "n_replicates_ok": n_ok,
                "seeds": ";".join(str(s) for s, _ in scores.get(name, [])),
                "single_seed_affinity": single_seed.get(name),
                "mean_affinity": _round(mean),
                "std_affinity": _round(std),
                "sem": _round(sem),
                "ci95_low": _round((mean - half) if (mean is not None and half is not None) else None),
                "ci95_high": _round((mean + half) if (mean is not None and half is not None) else None),
                "ci95_halfwidth": _round(half),
                "rank_mean": _round(rank_mean),
                "rank_std": _round(rank_std),
                "rank_confidence": confidence,
            })
        # order by mean affinity (best first) for a readable report
        records.sort(
            key=lambda x: (x["mean_affinity"] if x["mean_affinity"] is not None
                           else 1e9)
        )
        return records

    def _confidence(self, ci_halfwidth, rank_std, n_ok):
        if n_ok < 2:
            return "unknown"
        score_ok = (
            ci_halfwidth is not None
            and ci_halfwidth <= self.ci_halfwidth_threshold
        )
        rank_ok = (rank_std is not None and rank_std <= self.rank_std_threshold)
        # rank_std may be None if the ligand was rankable in <2 seeds; treat as
        # indeterminate on the rank axis but still judge on the score CI.
        if rank_std is None:
            return "high" if score_ok else "low"
        return "high" if (score_ok and rank_ok) else "low"

    # ---- io -------------------------------------------------------------

    def _write_csv(self, records):
        path = self.reports_dir / "uncertainty_report.csv"
        fields = [
            "ligand", "n_replicates_ok", "seeds", "single_seed_affinity",
            "mean_affinity", "std_affinity", "sem", "ci95_low", "ci95_high",
            "ci95_halfwidth", "rank_mean", "rank_std", "rank_confidence",
        ]
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            for r in records:
                writer.writerow(r)
        self.csv_path = path

    def _write_summary(self, records, kendall_w):
        low = [r["ligand"] for r in records if r["rank_confidence"] == "low"]
        summary = {
            "n_replicates": self.n_replicates,
            "seeds": self.seeds,
            "top_k": self.top_k,
            "exhaustiveness": (
                self.replicate_exhaustiveness or self.engine.exhaustiveness
            ),
            "ci_halfwidth_threshold": self.ci_halfwidth_threshold,
            "rank_std_threshold": self.rank_std_threshold,
            "kendall_w": _round(kendall_w, 3),
            "ligands_evaluated": len(records),
            "low_confidence_ligands": low,
            "n_low_confidence": len(low),
        }
        path = self.reports_dir / "uncertainty_summary.json"
        path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    def _print_summary(self, records, kendall_w):
        print()
        print(f"{'ligand':<14}{'mean':>8}{'std':>7}{'95% CI half':>13}"
              f"{'rank sd':>9}  conf")
        for r in records:
            print(
                f"{r['ligand'][:13]:<14}"
                f"{_fmt(r['mean_affinity']):>8}"
                f"{_fmt(r['std_affinity']):>7}"
                f"{_fmt(r['ci95_halfwidth']):>13}"
                f"{_fmt(r['rank_std']):>9}  {r['rank_confidence']}"
            )
        if kendall_w is not None:
            agreement = (
                "strong" if kendall_w >= 0.7
                else "moderate" if kendall_w >= 0.4 else "weak"
            )
            print()
            print(
                f"Kendall's W (rank concordance across seeds): "
                f"{kendall_w:.3f} ({agreement} agreement)."
            )
        print(f"Report: {self.csv_path}")
        print("=" * 60)

    def _cleanup_poses(self):
        """Replicate poses are large and only needed for scoring; drop them."""
        try:
            if self.replicate_dir.exists():
                shutil.rmtree(self.replicate_dir, ignore_errors=True)
        except Exception:
            pass


def _round(value, ndigits=3):
    return round(value, ndigits) if isinstance(value, (int, float)) else None


def _fmt(value):
    return f"{value:.2f}" if isinstance(value, (int, float)) else "-"
