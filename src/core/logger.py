"""
logger.py

Central logging system for AutoDock Pipeline.
"""

from pathlib import Path
import logging
from datetime import datetime


class PipelineLogger:

    def __init__(
        self,
        log_directory="output/logs",
        level=logging.INFO,
    ):

        self.log_directory = Path(log_directory)
        self.log_directory.mkdir(
            parents=True,
            exist_ok=True,
        )

        timestamp = datetime.now().strftime(
            "%Y%m%d_%H%M%S"
        )

        self.log_file = (
            self.log_directory /
            f"pipeline_{timestamp}.log"
        )

        self.logger = logging.getLogger(
            "AutoDockPipeline"
        )

        self.logger.setLevel(level)

        self.logger.handlers.clear()

        formatter = logging.Formatter(
            "%(asctime)s | %(levelname)s | %(message)s",
            "%Y-%m-%d %H:%M:%S",
        )

        console_handler = logging.StreamHandler()
        console_handler.setFormatter(formatter)

        file_handler = logging.FileHandler(
            self.log_file,
            encoding="utf-8",
        )
        file_handler.setFormatter(formatter)

        self.logger.addHandler(console_handler)
        self.logger.addHandler(file_handler)

    def get_logger(self):

        return self.logger