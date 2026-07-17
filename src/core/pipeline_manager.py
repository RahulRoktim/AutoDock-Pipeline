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

    def __init__(self):

        self.logger = (
            PipelineLogger()
            .get_logger()
        )

        self.config = (
            ConfigLoader()
            .get()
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

        raw_ligand_sdf = LigandFetcher(
            self.config
        ).run()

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

        print()
        print("=" * 70)
        print("Automatic Docking Validation")
        print("=" * 70)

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
                f"{rmsd_result.get('validation_status')}"
            )

            print(
                "Top pose RMSD    : "
                f"{rmsd_result.get('top_pose_rmsd')} A"
            )

            print(
                "Best pose RMSD   : "
                f"{rmsd_result.get('best_pose_rmsd')} A"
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