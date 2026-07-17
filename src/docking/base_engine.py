"""
base_engine.py

Abstract docking engine interface.
"""

from abc import ABC, abstractmethod


class BaseDockingEngine(ABC):

    @abstractmethod
    def dock(
        self,
        receptor,
        ligand,
        docking_box,
        output_directory,
    ):
        """
        Run docking for a single ligand.

        Parameters
        ----------
        receptor : Path
        ligand : Path
        docking_box : dict
        output_directory : Path

        Returns
        -------
        dict
        """
        pass