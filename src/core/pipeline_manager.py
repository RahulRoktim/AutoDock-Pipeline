from src.core.logger import PipelineLogger
from src.core.config_loader import ConfigLoader
from src.core.run_archiver import RunArchiver
from src.core.run_cleaner import RunCleaner

from src.utils.validators import Validator

from src.preparation.ligand_fetcher import LigandFetcher
from src.preparation.protein_preparation import ProteinPreparation
from src.preparation.protein_converter import ProteinConverter
from src.preparation.ligand_preparation import LigandPreparation
from src.preparation.pocket_detector import PocketDetector

from src.docking.batch_docking import BatchDocking

from src.analysis.score_parser import ScoreParser
from src.analysis.ranking import Ranking
from src.analysis.statistics import DockingStatistics
from src.analysis.interaction_analyzer import InteractionAnalyzer
from src.analysis.ligand_efficiency import LigandEfficiency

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
            "AutoDock Pipeline v9 Started"
        )

        self.logger.info(
            "=" * 70
        )

        Validator.validate_project(
            self.config
        )

        RunArchiver().run()

        RunCleaner().run()

        ProteinPreparation(
            self.config
        ).run()

        LigandFetcher(
            self.config
        ).run()

        receptor = ProteinConverter(
            self.config
        ).run()

        ligands = LigandPreparation(
            self.config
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

        statistics = DockingStatistics(
            ranked_results
        ).run()

        ligand_efficiency = LigandEfficiency(
            ranked_results
        ).run()

        interactions = InteractionAnalyzer(
            ranked_results
        ).run()

        interaction_reports = InteractionReport(
            interactions,
            self.config,
        ).generate()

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
            "receptor":
                receptor,
            "ranked_results":
                ranked_results,
            "statistics":
                statistics,
            "ligand_efficiency":
                ligand_efficiency,
            "interactions":
                interactions,
            "interaction_reports":
                interaction_reports,
        }