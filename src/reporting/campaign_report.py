"""
campaign_report.py

One interpreted PDF that answers "so what?" for a whole screening run.

The pipeline emits many files (ranking, consensus, ADMET, interactions,
validation). This module merges them into one per-ligand master table, applies
the same reasoning a medicinal chemist would (combine docking with drug-likeness
and structural alerts; a top score with LogP 6 and a reactive alert is NOT a
good candidate), assigns an MD-readiness tier per compound, names the best
candidate with the rationale, and writes a single comprehensive PDF.

Reads (all optional; missing ones are skipped gracefully):
    output/reports/consensus_report.csv        (consensus rank, vina, vinardo, pose validity)
    output/reports/ranked_results.csv          (fallback ranking)
    output/reports/admet_report.csv            (descriptors, QED, rules, structural alerts)
    output/reports/interaction_results.csv     (H-bonds, contacts, binding residues)
    output/docking/docking_summary.json        (success/recovery)
    output/validation/validation_summary.json  (redocking status)
    output/validation/redocking/cocrystal_detection.json (mode, chains, warnings)
"""

import csv
import json
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import mm
from reportlab.platypus import (
    SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak,
)


TIER_ORDER = {"A": 3, "B": 2, "C": 1}
TIER_COLOR = {
    "A": colors.HexColor("#1B5E20"),
    "B": colors.HexColor("#B26A00"),
    "C": colors.HexColor("#8B1E1E"),
}
TIER_BG = {
    "A": colors.HexColor("#E6F4EA"),
    "B": colors.HexColor("#FDF0DA"),
    "C": colors.HexColor("#FBE4E4"),
}
REACTIVE_ALERT_KEYWORDS = (
    "aldehyde", "quinone", "michael", "epoxide", "pains", "nitro", "azide",
    "isocyanate", "thiol", "imine", "anhydride", "acyl halide", "hydrazine",
    "isothiocyanate", "peroxide",
)


def _num(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _int(value):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return None


def _is_false(value):
    return str(value).strip().lower() in ("false", "0", "no")


def _is_true(value):
    return str(value).strip().lower() in ("true", "1", "yes")


def _stem(name):
    return Path(str(name)).stem if name else ""


class CampaignReport:

    def __init__(self, config):
        self.config = config or {}
        self.project_root = Path(__file__).resolve().parents[2]

        reports = self.config.get("paths", {}).get("reports", "output/reports")
        self.reports_dir = Path(reports)
        if not self.reports_dir.is_absolute():
            self.reports_dir = self.project_root / self.reports_dir
        self.reports_dir.mkdir(parents=True, exist_ok=True)
        self.output_pdf = self.reports_dir / "Campaign_Report.pdf"

        self.project_name = (
            self.config.get("project", {}).get("name", "Virtual Screening")
        )

        # Interpretation thresholds - CONFIGURABLE, not hardcoded. Every rule is
        # data-driven (read from the actual result files) and its cut-off can be
        # overridden under reporting.campaign in config.yaml. Defaults follow
        # common medicinal-chemistry norms.
        campaign_cfg = (
            self.config.get("reporting", {}) or {}
        ).get("campaign", {}) or {}
        self.logp_lipophilic = float(campaign_cfg.get("logp_lipophilic", 5.0))
        self.logp_very_lipophilic = float(
            campaign_cfg.get("logp_very_lipophilic", 5.5)
        )
        self.reactive_keywords = tuple(
            str(k).lower()
            for k in campaign_cfg.get("reactive_alerts", REACTIVE_ALERT_KEYWORDS)
        )

    # ---- IO -------------------------------------------------------------

    def _read_csv(self, relative):
        path = self.reports_dir / relative
        if not path.exists():
            return []
        with path.open(newline="", encoding="utf-8") as handle:
            return list(csv.DictReader(handle))

    def _read_json(self, relative_to_root):
        path = self.project_root / relative_to_root
        if not path.exists():
            return {}
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except Exception:
            return {}

    def _read_reports_json(self, filename):
        path = self.reports_dir / filename
        if not path.exists():
            return {}
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except Exception:
            return {}

    # ---- merge ----------------------------------------------------------

    def _merge(self):
        consensus = {
            _stem(r.get("ligand")): r for r in self._read_csv("consensus_report.csv")
        }
        ranked = {
            _stem(r.get("Ligand")): r for r in self._read_csv("ranked_results.csv")
        }
        admet = {
            _stem(r.get("ligand")): r for r in self._read_csv("admet_report.csv")
        }
        interactions = {
            _stem(r.get("ligand")): r
            for r in self._read_csv("interaction_results.csv")
        }
        uncertainty = {
            _stem(r.get("ligand")): r
            for r in self._read_csv("uncertainty_report.csv")
        }

        names = (
            set(consensus) | set(ranked) | set(admet) | set(interactions)
        )
        records = []
        for name in names:
            c = consensus.get(name, {})
            r = ranked.get(name, {})
            a = admet.get(name, {})
            it = interactions.get(name, {})
            u = uncertainty.get(name, {})
            record = {
                "ligand": name,
                "consensus_rank": _int(c.get("consensus_rank")),
                "vina": _num(c.get("vina") or c.get("affinity")
                             or r.get("Affinity (kcal/mol)")),
                "vinardo": _num(c.get("vina_vinardo")),
                "posebusters_valid": c.get("posebusters_valid"),
                "ci95_halfwidth": _num(u.get("ci95_halfwidth")),
                "rank_std": _num(u.get("rank_std")),
                "rank_confidence": (u.get("rank_confidence") or "").strip(),
                "mw": _num(a.get("mw")),
                "logp": _num(a.get("logp")),
                "qed": _num(a.get("qed")),
                "druglike": a.get("druglike"),
                "rules_passed": a.get("rules_passed"),
                "n_alerts": _int(a.get("n_structural_alerts")),
                "alerts": (a.get("structural_alerts") or "").strip(),
                "total_interactions": (
                    None if str(it.get("total_interactions")).strip()
                    in ("", "NA", "None") else _int(it.get("total_interactions"))
                ),
                "hbonds": _int(it.get("hydrogen_bonds")),
                "binding_residues": it.get("binding_residues", ""),
                "int_status": it.get("status", ""),
            }
            record["md_tier"], record["flags"] = self._interpret_ligand(record)
            records.append(record)

        records.sort(
            key=lambda x: (
                x["consensus_rank"] if x["consensus_rank"] is not None else 10**9,
                -(x["vina"] if x["vina"] is not None else -10**9),
            )
        )
        return records

    # ---- per-ligand interpretation -------------------------------------

    def _interpret_ligand(self, record):
        tier = "A"
        flags = []

        def down(candidate):
            nonlocal tier
            if TIER_ORDER[candidate] < TIER_ORDER[tier]:
                tier = candidate

        logp = record["logp"]
        alerts = record["alerts"]
        n_alerts = record["n_alerts"] or 0
        reactive = any(
            key in alerts.lower() for key in self.reactive_keywords
        )

        if _is_false(record["posebusters_valid"]):
            flags.append("physically invalid pose (PoseBusters)")
            down("C")

        if reactive:
            flags.append(f"reactive alert: {alerts}")
            down("C")
        elif n_alerts > 0:
            flags.append(f"structural alert: {alerts}")
            down("B")

        if logp is not None and logp > self.logp_very_lipophilic:
            flags.append(f"very lipophilic (LogP {logp:.1f})")
            down("C" if n_alerts > 0 else "B")
        elif logp is not None and logp > self.logp_lipophilic:
            flags.append(f"lipophilic (LogP {logp:.1f})")

        if _is_false(record["druglike"]):
            flags.append("fails Lipinski/Veber")
            down("B")

        status = str(record["int_status"]).upper()
        if "ANALYSIS_FAILED" in status or record["total_interactions"] is None:
            flags.append("interactions not measured")
        elif record["total_interactions"] == 0:
            flags.append("no detected interactions")
            down("B")
        elif record["hbonds"] == 0:
            flags.append("all-hydrophobic binding (no H-bond)")

        # Rank robustness across seed replicates (does not change the chemistry
        # tier - a clean compound can still have an uncertain rank - but it is a
        # first-order caveat for choosing what to advance to MD).
        if record.get("rank_confidence") == "low":
            half = record.get("ci95_halfwidth")
            ci_txt = (f", 95% CI +/-{half:.2f} kcal/mol"
                      if isinstance(half, (int, float)) else "")
            flags.append(
                f"low rank confidence (rank sigma {record.get('rank_std')}"
                f"{ci_txt})"
            )

        return tier, flags

    # ---- campaign-level interpretation ---------------------------------

    def _interpret_campaign(self, records, detection, validation,
                            uncertainty=None):
        tier_a = [r for r in records if r["md_tier"] == "A"]
        tier_b = [r for r in records if r["md_tier"] == "B"]
        tier_c = [r for r in records if r["md_tier"] == "C"]

        by_rank = lambda rs: sorted(
            rs, key=lambda r: (r["consensus_rank"] or 10**9)
        )
        pool = tier_a or tier_b
        best = by_rank(pool)[0] if pool else None
        top = by_rank(records)[0] if records else None
        top_is_best = bool(best and top and best["ligand"] == top["ligand"])

        lines = []
        lines.append(
            f"{len(records)} compounds were ranked. MD-readiness: "
            f"{len(tier_a)} ready (Tier A), {len(tier_b)} need review (Tier B), "
            f"{len(tier_c)} to deprioritise (Tier C). Tiers combine the "
            "consensus docking rank with drug-likeness, structural alerts and "
            "pose validity - not docking score alone."
        )

        if best:
            reasons = []
            if best["qed"] is not None:
                reasons.append(f"QED {best['qed']:.2f}")
            if best["logp"] is not None:
                reasons.append(f"LogP {best['logp']:.1f}")
            if best["n_alerts"] == 0:
                reasons.append("no structural alerts")
            if _is_true(best["posebusters_valid"]):
                reasons.append("physically valid pose")
            if best["total_interactions"]:
                reasons.append(f"{best['total_interactions']} interactions")
            lines.append(
                f"Recommended MD candidate: {best['ligand']} "
                f"(consensus rank {best['consensus_rank']}, "
                f"Vina {best['vina']}). Rationale: "
                + ", ".join(reasons) + "."
            )

        if best and not top_is_best and top:
            lines.append(
                f"Note: the top compound by docking score, {top['ligand']}, is "
                f"NOT the best candidate - {'; '.join(top['flags']) or 'lower overall quality'}. "
                "This is exactly why score alone is misleading; consensus + ADMET "
                f"favour {best['ligand']}."
            )

        # validation meaning
        status = (validation or {}).get("status")
        rmsd = (validation or {}).get("rmsd_validation") or {}
        if status in ("VALIDATED_TOP_RANKED", "VALIDATED_SAMPLING_ONLY"):
            lines.append(
                f"Docking protocol validation: PASSED ({status}); redocking best "
                f"RMSD {rmsd.get('best_pose_rmsd_angstrom')} A - poses are "
                "trustworthy."
            )
        elif status == "VALIDATION_FAILED":
            lines.append(
                "Docking protocol validation: FAILED redocking - treat the "
                "rankings as unverified until the box / preparation is corrected."
            )
        elif status == "NOT_APPLICABLE":
            lines.append(
                "Docking protocol validation: NOT APPLICABLE - no co-crystal "
                "ligand to redock. Validate this target by enrichment "
                "(known actives vs decoys) instead."
            )

        # setup caveat from detection
        chains = (detection or {}).get("protein_chains") or []
        if (detection or {}).get("mode") == "APO" and len(chains) >= 2:
            lines.append(
                f"Setup caution: ligand-free multi-chain structure "
                f"({len(chains)} chains). Confirm the box is on the intended "
                "biological pocket, not a fusion tag / crystal-packing surface, "
                "before committing to MD."
            )

        # rank robustness (only when replicate uncertainty was run)
        u = uncertainty or {}
        if u.get("n_replicates", 1) and u.get("n_replicates", 1) > 1:
            kw = u.get("kendall_w")
            text = (
                f"Rank robustness: the top {u.get('top_k')} compounds were "
                f"re-docked under {u.get('n_replicates')} seeds"
            )
            if kw is not None:
                agreement = ("strong" if kw >= 0.7 else
                             "moderate" if kw >= 0.4 else "weak")
                text += f"; Kendall's W = {kw} ({agreement} agreement)"
            n_low = u.get("n_low_confidence", 0)
            text += (
                f". {n_low} compound(s) flagged LOW rank confidence (score 95% "
                "CI or rank unstable across seeds)." if n_low else
                ". All evaluated compounds hold a stable rank across seeds."
            )
            lines.append(text)
        if best and best.get("rank_confidence") == "low":
            half = best.get("ci95_halfwidth")
            ci_txt = (f" (95% CI +/-{half:.2f} kcal/mol)"
                      if isinstance(half, (int, float)) else "")
            lines.append(
                f"Caution: the recommended candidate {best['ligand']} has LOW "
                f"rank confidence{ci_txt} - its lead over neighbouring compounds "
                "may be seed noise. Treat the ranking as provisional; MD or more "
                "replicates should break the tie."
            )

        return {
            "lines": lines,
            "best": best,
            "top": top,
            "top_is_best": top_is_best,
            "n_a": len(tier_a), "n_b": len(tier_b), "n_c": len(tier_c),
        }

    # ---- render ---------------------------------------------------------

    def generate(self):
        records = self._merge()
        detection = self._read_json(
            "output/validation/redocking/cocrystal_detection.json"
        )
        validation = self._read_json(
            "output/validation/validation_summary.json"
        )
        docking = self._read_json("output/docking/docking_summary.json")

        if not records:
            print("Campaign report: no result data found - skipped.")
            return None

        uncertainty = self._read_reports_json("uncertainty_summary.json")
        campaign = self._interpret_campaign(
            records, detection, validation, uncertainty)
        self._render_pdf(records, campaign, detection, docking)

        print()
        print("=" * 60)
        print("Campaign Report")
        print("=" * 60)
        print(f"Compounds        : {len(records)}")
        print(
            f"MD-ready (Tier A): {campaign['n_a']}  |  review: "
            f"{campaign['n_b']}  |  deprioritise: {campaign['n_c']}"
        )
        if campaign["best"]:
            print(f"Top MD candidate : {campaign['best']['ligand']}")
        print(f"Report           : {self.output_pdf}")
        print("=" * 60)
        return str(self.output_pdf)

    def _render_pdf(self, records, campaign, detection, docking):
        styles = getSampleStyleSheet()
        h1 = ParagraphStyle("h1", parent=styles["Title"], fontSize=18,
                            textColor=colors.HexColor("#17365D"), spaceAfter=2)
        sub = ParagraphStyle("sub", parent=styles["BodyText"], fontSize=10,
                             textColor=colors.HexColor("#555555"))
        h2 = ParagraphStyle("h2", parent=styles["Heading2"], fontSize=13,
                            textColor=colors.HexColor("#17365D"))
        body = ParagraphStyle("body", parent=styles["BodyText"], fontSize=9.5,
                              leading=13)

        doc = SimpleDocTemplate(
            str(self.output_pdf), pagesize=A4,
            leftMargin=16 * mm, rightMargin=16 * mm,
            topMargin=15 * mm, bottomMargin=15 * mm,
        )
        story = []

        story.append(Paragraph("Virtual Screening Campaign Report", h1))
        chains = ", ".join((detection or {}).get("protein_chains") or []) or "n/a"
        story.append(Paragraph(
            f"Project: {self.project_name} &nbsp;|&nbsp; chains analysed: {chains} "
            f"&nbsp;|&nbsp; compounds: {len(records)}", sub))
        story.append(Spacer(1, 6 * mm))

        # Executive summary
        story.append(Paragraph("Executive Summary &amp; Interpretation", h2))
        for line in campaign["lines"]:
            story.append(Paragraph("&bull; " + line, body))
            story.append(Spacer(1, 1.5 * mm))
        story.append(Spacer(1, 4 * mm))

        # Recommendation box
        if campaign["best"]:
            b = campaign["best"]
            story.append(Paragraph("Recommended for Molecular Dynamics", h2))
            rec = Table([[Paragraph(
                f"<b>{b['ligand']}</b> &nbsp; (consensus rank {b['consensus_rank']}, "
                f"Vina {b['vina']} kcal/mol, QED {b['qed']}, LogP {b['logp']}, "
                f"alerts: {b['n_alerts']}, interactions: {b['total_interactions']}) "
                f"&mdash; Tier {b['md_tier']}.", body)]],
                colWidths=[178 * mm])
            rec.setStyle(TableStyle([
                ("BACKGROUND", (0, 0), (-1, -1), TIER_BG["A"]),
                ("BOX", (0, 0), (-1, -1), 0.75, TIER_COLOR["A"]),
                ("LEFTPADDING", (0, 0), (-1, -1), 8),
                ("TOPPADDING", (0, 0), (-1, -1), 6),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
            ]))
            story.append(rec)
            story.append(Spacer(1, 5 * mm))

        # Master table
        story.append(Paragraph("Ranked Master Table (all data combined)", h2))
        header = ["#", "Ligand", "Vina", "Vinardo", "QED", "LogP",
                  "Rules", "Alerts", "Pose", "Inter.", "Conf", "Tier"]
        rows = [header]
        tier_rows = []
        conf_rows = []
        for r in records:
            conf = (r.get("rank_confidence") or "").lower()
            rows.append([
                str(r["consensus_rank"] or ""),
                r["ligand"][:12],
                _fmt(r["vina"]), _fmt(r["vinardo"]), _fmt(r["qed"]),
                _fmt(r["logp"]),
                str(r["rules_passed"] or ""),
                str(r["n_alerts"] if r["n_alerts"] is not None else ""),
                ("valid" if _is_true(r["posebusters_valid"])
                 else ("INVALID" if _is_false(r["posebusters_valid"]) else "-")),
                str(r["total_interactions"] if r["total_interactions"]
                    is not None else "-"),
                conf if conf in ("high", "low") else "-",
                r["md_tier"],
            ])
            tier_rows.append(r["md_tier"])
            conf_rows.append(conf)
        table = Table(rows, repeatRows=1, colWidths=[
            7 * mm, 20 * mm, 13 * mm, 14 * mm, 11 * mm, 12 * mm, 11 * mm,
            12 * mm, 14 * mm, 12 * mm, 12 * mm, 10 * mm])
        style = [
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#17365D")),
            ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
            ("FONTSIZE", (0, 0), (-1, -1), 8),
            ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
            ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#CCCCCC")),
            ("ALIGN", (0, 0), (-1, -1), "CENTER"),
            ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ]
        conf_color = {"high": TIER_COLOR["A"], "low": TIER_COLOR["C"]}
        for i, (tier, conf) in enumerate(zip(tier_rows, conf_rows), start=1):
            style.append(("BACKGROUND", (11, i), (11, i), TIER_COLOR[tier]))
            style.append(("TEXTCOLOR", (11, i), (11, i), colors.white))
            style.append(("BACKGROUND", (0, i), (9, i), TIER_BG[tier]))
            if conf in conf_color:
                style.append(("BACKGROUND", (10, i), (10, i), conf_color[conf]))
                style.append(("TEXTCOLOR", (10, i), (10, i), colors.white))
        table.setStyle(TableStyle(style))
        story.append(table)
        story.append(Paragraph(
            "Tier A = MD-ready; B = review; C = deprioritise. Rules = drug-likeness "
            "rule sets passed (of 5). Pose = PoseBusters validity. Conf = rank "
            "confidence across seed replicates (blank if replicates not run).", sub))
        story.append(Spacer(1, 4 * mm))

        # Flags per compound
        flagged = [r for r in records if r["flags"]]
        if flagged:
            story.append(PageBreak())
            story.append(Paragraph("Per-compound flags", h2))
            for r in flagged:
                story.append(Paragraph(
                    f"<b>{r['ligand']}</b> (Tier {r['md_tier']}): "
                    + "; ".join(r["flags"]), body))
                story.append(Spacer(1, 1.2 * mm))

        # Methods
        story.append(Spacer(1, 5 * mm))
        story.append(Paragraph("Methods &amp; provenance", h2))
        succ = docking.get("successful")
        att = docking.get("attempted")
        story.append(Paragraph(
            "Docking: AutoDock Vina, consensus with Vinardo (Exponential "
            "Consensus Ranking). Pose validity: PoseBusters. Drug-likeness: "
            "Lipinski/Veber/Egan/Ghose/Muegge + PAINS/Brenk/NIH structural "
            f"alerts. Docking success: {succ}/{att}. Data merged from "
            "consensus_report.csv, admet_report.csv, interaction_results.csv "
            "and the validation reports.", sub))

        doc.build(story)


def _fmt(value):
    return f"{value:.2f}" if isinstance(value, (int, float)) else "-"
