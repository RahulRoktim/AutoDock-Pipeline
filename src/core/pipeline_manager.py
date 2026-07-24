from pathlib import Path

from src.core.logger import PipelineLogger
from src.core.config_loader import ConfigLoader
from src.core.run_archiver import RunArchiver
from src.core.run_cleaner import RunCleaner

from src.utils.validators import Validator

from src.preparation.ligand_fetcher import LigandFetcher
from src.preparation.protein_preparation import ProteinPreparation
from src.preparation.protein_converter import ProteinConverter
from src.preparation.ligand_preparation import LigandPreparation
from src.preparation.ligand_standardizer import LigandStandardizer
from src.preparation.pocket_detector import PocketDetector

from src.docking.batch_docking import BatchDocking

from src.analysis.score_parser import ScoreParser
from src.analysis.ranking import Ranking
from src.analysis.statistics import DockingStatistics
from src.analysis.interaction_analyzer import InteractionAnalyzer
from src.analysis.ligand_efficiency import LigandEfficiency

from src.chemistry.descriptor_calculator import DescriptorCalculator

from src.validation.score_integrity import ScoreIntegrityValidator
from src.validation.validation_manager import ValidationManager

from src.reporting.csv_report import CSVReport
from src.reporting.excel_report import ExcelReport
from src.reporting.json_report import JSONReport
from src.reporting.html_report import HTMLReport
from src.reporting.interaction_report import InteractionReport

from src.visualization.pymol_generator import PyMOLGenerator


class PipelineManager:

    def __init__(self, config_dir="config", overrides=None):

        self.logger = (
            PipelineLogger()
            .get_logger()
        )

        self.config = (
            ConfigLoader(config_dir)
            .get()
        )

        if overrides:
            self._apply_overrides(overrides)

    def _apply_overrides(self, overrides):
        """Apply CLI input overrides (protein / ligands / compound list) on top
        of the loaded config, so a run can target any inputs without editing
        config.yaml."""

        paths = self.config.setdefault("paths", {})
        ligands_cfg = self.config.setdefault("ligands", {})

        if overrides.get("protein"):
            paths["protein"] = overrides["protein"]
            self.logger.info("[override] protein -> %s", overrides["protein"])

        if overrides.get("ligands"):
            # A ready SDF: dock it directly and do NOT let the fetcher
            # overwrite it.
            paths["ligands"] = overrides["ligands"]
            ligands_cfg["source"] = "sdf"
            self.logger.info(
                "[override] ligands (SDF, no fetch) -> %s", overrides["ligands"]
            )

        if overrides.get("compounds"):
            # A PubChem CID list: fetch these into ligands.sdf.
            paths["compound_list"] = overrides["compounds"]
            ligands_cfg["source"] = "pubchem"
            self.logger.info(
                "[override] compound list (PubChem fetch) -> %s",
                overrides["compounds"],
            )

    def _enforce_validation_gate(
        self,
        validation_result,
        enforcement,
        rmsd_threshold,
    ):
        """Gate screening on crystallographic redocking (diagnostic fix B).

        Redocking is the ground-truth control: if the protocol cannot
        reproduce a known crystal pose to < threshold RMSD, the poses for
        unknown library ligands are not interpretable. Historically this ran
        only AFTER screening and merely printed a warning. This gate runs it
        up front.

        enforcement="strict" aborts the run on failure; "warn" logs and
        continues. A structure with no credible co-crystal ligand cannot be
        gated this way (NOT_APPLICABLE) and is allowed through with a warning.
        """
        status = validation_result.get("status")
        rmsd = validation_result.get("rmsd_validation") or {}
        top = rmsd.get("top_pose_rmsd_angstrom")
        best = rmsd.get("best_pose_rmsd_angstrom")

        if status in {"VALIDATED_TOP_RANKED", "VALIDATED_SAMPLING_ONLY"}:
            self.logger.info(
                "Redocking gate PASSED (status=%s, top=%s A, best=%s A).",
                status, top, best,
            )
            return

        if status == "NOT_APPLICABLE":
            self.logger.warning(
                "Redocking gate NOT APPLICABLE (no credible co-crystal "
                "ligand). Proceeding without redocking validation; an "
                "alternative validation strategy is required."
            )
            return

        message = (
            "Redocking validation FAILED before screening "
            f"(status={status}, top_pose_rmsd={top} A, "
            f"best_pose_rmsd={best} A; pass requires < {rmsd_threshold} A). "
            "The docking protocol cannot reproduce the crystallographic pose, "
            "so screening rankings would not be trustworthy. Check the search "
            "box (box_mode=reference_ligand), receptor preparation (stray "
            "HETATM/waters, loop gaps), and pocket selection, then re-validate."
        )

        if enforcement == "strict":
            raise RuntimeError("[VALIDATION GATE] " + message)

        self.logger.warning(
            "[VALIDATION GATE] %s (enforcement=warn: continuing).", message
        )

    def run(self):

        self.logger.info(
            "=" * 70
        )

        self.logger.info(
            "AutoDock Pipeline v11 Started"
        )

        self.logger.info(
            "=" * 70
        )

        Validator.validate_project(
            self.config
        )

        RunArchiver().run()

        RunCleaner().run()

        prepared_receptor, protein_qc = ProteinPreparation(
            self.config
        ).run()

        self.logger.info(
            "Receptor preparation: %s (backbone gaps flagged: %s)",
            protein_qc["protonation"].get("status"),
            len(protein_qc["protonation"].get("backbone_gaps", [])),
        )

        # Ligand input: fetch PubChem CIDs, or use a provided SDF directly.
        # source=sdf means "the user supplied ligands.sdf" -> never overwrite it
        # (previously the fetcher always ran and clobbered any hand-made SDF).
        ligand_source = str(
            self.config.get("ligands", {}).get("source", "pubchem")
        ).lower()
        ligands_path = Path(
            self.config.get("paths", {}).get(
                "ligands", "data/ligands/ligands.sdf"
            )
        )

        if ligand_source == "sdf":
            if not ligands_path.is_file():
                raise FileNotFoundError(
                    f"ligands.source is 'sdf' but no ligand file was found at "
                    f"{ligands_path}. Provide that SDF, or set ligands.source "
                    f"to 'pubchem' to fetch from compound_list.txt."
                )
            self.logger.info(
                "Using provided ligand SDF (no PubChem fetch): %s", ligands_path
            )
            raw_ligand_sdf = ligands_path
        else:
            raw_ligand_sdf = LigandFetcher(self.config).run()

        receptor = ProteinConverter(
            self.config,
            input_pdb=prepared_receptor,
        ).run()

        # Standardize + protonate ligands at physiological pH before Meeko
        # (audit finding 3.1). Returns the path to the docking-ready SDF.
        standardized_ligand_sdf, standardization_report = (
            LigandStandardizer(self.config).run(raw_ligand_sdf)
        )

        self.logger.info(
            "Ligand standardization/protonation: %s record(s) written, "
            "%s failure(s)",
            standardization_report.get("written", "n/a"),
            len(standardization_report.get("failed", [])),
        )

        ligands = LigandPreparation(
            self.config,
            input_sdf=standardized_ligand_sdf,
        ).run()

        # --- Pre-screening redocking gate (diagnostic fix B) ---------------
        # Optionally validate the docking protocol against the crystallographic
        # pose BEFORE spending compute on the library. Defaults preserve the
        # legacy behaviour (gate off, validation still runs at the end).
        validation_cfg = self.config.get("validation", {}) or {}
        gate_enabled = bool(
            validation_cfg.get("pre_screen_gate", False)
        )
        enforcement = str(
            validation_cfg.get("enforcement", "warn")
        ).lower()
        rmsd_threshold = float(
            validation_cfg.get("rmsd_threshold_angstrom", 2.0)
        )

        validation_result = None
        if gate_enabled:
            self.logger.info(
                "Pre-screening redocking gate ENABLED "
                "(enforcement=%s, threshold=%.2f A)",
                enforcement,
                rmsd_threshold,
            )
            validation_result = ValidationManager(
                self.config
            ).run()
            self._enforce_validation_gate(
                validation_result,
                enforcement,
                rmsd_threshold,
            )

        docking_box = PocketDetector(
            self.config
        ).run()

        docking_results = BatchDocking(
            self.config,
            receptor,
            ligands,
            docking_box,
        ).run()

        parsed_results = ScoreParser(
            docking_results
        ).run()

        ranked_results = Ranking(
            parsed_results
        ).run()

        # Attach physicochemical descriptors (heavy atoms, MW, LogP, ...) so
        # the ligand-efficiency stage produces real numbers. Without this the
        # descriptor keys are absent and LE/LLE/BEI silently evaluate to null.
        ranked_results, descriptor_gaps = DescriptorCalculator(
            self.config
        ).attach(ranked_results)

        if descriptor_gaps:
            self.logger.warning(
                "Descriptors missing for %d ligand(s); their efficiency "
                "metrics will be null: %s",
                len(descriptor_gaps),
                ", ".join(str(name) for name in descriptor_gaps),
            )

        score_integrity = (
            ScoreIntegrityValidator(
                ranked_results,
                self.config,
            ).run()
        )

        statistics = DockingStatistics(
            ranked_results
        ).run()

        ligand_efficiency = LigandEfficiency(
            ranked_results
        ).run()

        interactions = InteractionAnalyzer(
            ranked_results
        ).run()

        interaction_reports = (
            InteractionReport(
                interactions,
                self.config,
            ).generate()
        )

        CSVReport(
            ranked_results,
            self.config,
        ).generate()

        ExcelReport(
            ranked_results,
            statistics,
            ligand_efficiency,
            interactions,
            self.config,
        ).generate()

        JSONReport(
            ranked_results,
            statistics,
            ligand_efficiency,
            interactions,
            self.config,
        ).generate()

        HTMLReport(
            ranked_results,
            statistics,
            ligand_efficiency,
            interactions,
            self.config,
        ).generate()

        PyMOLGenerator(
            receptor,
            ranked_results,
        ).generate()

        # Additive consensus rescoring layer (research-grade). Fully guarded:
        # it writes an extra consensus_report.csv and never mutates the primary
        # Vina outputs, so any failure here cannot break a completed screen.
        try:
            rescoring_cfg = self.config.get("rescoring", {}) or {}
            if rescoring_cfg.get("enabled", True):
                from src.rescoring.rescoring_manager import (
                    RescoringManager,
                )
                RescoringManager(self.config).run(
                    ranked_results,
                    receptor,
                )
        except Exception as error:
            self.logger.warning(
                "Consensus rescoring stage skipped (non-fatal): %s",
                error,
            )

        # ADMET / drug-likeness profiling of the library (guarded, non-fatal,
        # ligand-only so target-agnostic).
        try:
            admet_cfg = self.config.get("admet", {}) or {}
            if admet_cfg.get("enabled", True):
                from src.chemistry.admet_filter import AdmetProfiler
                AdmetProfiler(self.config).run()
        except Exception as error:
            self.logger.warning(
                "ADMET profiling stage skipped (non-fatal): %s",
                error,
            )

        # Replicate uncertainty quantification (guarded, non-fatal). Re-docks
        # the top-K under multiple seeds for score 95% CI + rank stability.
        # docking.replicates == 1 makes this a no-op (single-seed run unchanged).
        try:
            docking_cfg = self.config.get("docking", {}) or {}
            if int(docking_cfg.get("replicates", 1)) > 1:
                from src.validation.docking_replicates import DockingReplicates
                DockingReplicates(self.config).run(
                    ranked_results,
                    ligands,
                    receptor,
                    docking_box,
                )
        except Exception as error:
            self.logger.warning(
                "Replicate uncertainty stage skipped (non-fatal): %s",
                error,
            )

        # Reproducibility manifest (guarded, non-fatal): versions, seeds,
        # config + input hashes, platform. Cheap FAIR-data insurance.
        try:
            reporting_cfg = self.config.get("reporting", {}) or {}
            if reporting_cfg.get("provenance", True):
                from src.core.provenance import ProvenanceManifest
                ProvenanceManifest(self.config).generate()
        except Exception as error:
            self.logger.warning(
                "Provenance manifest stage skipped (non-fatal): %s",
                error,
            )

        print()
        print("=" * 70)
        print("Automatic Docking Validation")
        print("=" * 70)

        # Reuse the gate's redocking result when it already ran, so the
        # reference ligand is not redocked twice in a gated run.
        if validation_result is None:
            validation_result = (
                ValidationManager(
                    self.config
                ).run()
            )

        print()
        print("=" * 70)
        print("Pipeline Validation Status")
        print("=" * 70)

        print(
            "Validation route : "
            f"{validation_result.get('validation_route')}"
        )

        print(
            "Validation status: "
            f"{validation_result.get('status')}"
        )

        print(
            "Co-crystal       : "
            f"{validation_result.get('cocrystal_available')}"
        )

        rmsd_result = (
            validation_result.get(
                "rmsd_validation"
            )
            or {}
        )

        if rmsd_result:

            print(
                "RMSD status      : "
                f"{rmsd_result.get('status')}"
            )

            print(
                "Top pose RMSD    : "
                f"{rmsd_result.get('top_pose_rmsd_angstrom')} A"
            )

            print(
                "Best pose RMSD   : "
                f"{rmsd_result.get('best_pose_rmsd_angstrom')} A"
            )

        if (
            validation_result.get(
                "status"
            )
            == "VALIDATION_FAILED"
        ):

            print()
            print(
                "WARNING:"
            )

            print(
                "The screening run completed, "
                "but crystallographic redocking "
                "did not satisfy the predefined "
                "RMSD validation criterion."
            )

            print(
                "Screening results are preserved "
                "for investigation and are not "
                "silently discarded."
            )

        elif (
            validation_result.get(
                "status"
            )
            == "NOT_APPLICABLE"
        ):

            print()
            print(
                "NOTE:"
            )

            print(
                "No credible co-crystallized "
                "reference ligand was detected."
            )

            print(
                "Crystallographic redocking is "
                "not applicable to this receptor."
            )

        else:

            print()
            print(
                "Docking validation completed "
                "successfully."
            )

        print("=" * 70)

        # Single interpreted campaign report (guarded, non-fatal): merges every
        # output into one PDF with automatic interpretation and an MD-candidate
        # recommendation. Runs last so it can read the validation result too.
        try:
            reporting_cfg = self.config.get("reporting", {}) or {}
            if reporting_cfg.get("campaign_pdf", True):
                from src.reporting.campaign_report import CampaignReport
                CampaignReport(self.config).generate()
        except Exception as error:
            self.logger.warning(
                "Campaign report stage skipped (non-fatal): %s",
                error,
            )

        self.logger.info(
            "=" * 70
        )

        self.logger.info(
            "Pipeline Finished Successfully"
        )

        self.logger.info(
            "=" * 70
        )

        return {
            "ranked_results":
                ranked_results,
            "score_integrity":
                score_integrity,
            "statistics":
                statistics,
            "ligand_efficiency":
                ligand_efficiency,
            "interactions":
                interactions,
            "interaction_reports":
                interaction_reports,
            "validation":
                validation_result,
        }