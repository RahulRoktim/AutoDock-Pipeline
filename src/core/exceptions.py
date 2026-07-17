"""
exceptions.py

Custom exceptions for AutoDock Pipeline.
"""


class PipelineError(Exception):
    """Base exception for the pipeline."""
    pass


class ConfigurationError(PipelineError):
    """Raised when configuration is invalid."""
    pass


class ToolNotFoundError(PipelineError):
    """Raised when an external tool is missing."""
    pass


class ProteinPreparationError(PipelineError):
    """Raised when protein preparation fails."""
    pass


class LigandPreparationError(PipelineError):
    """Raised when ligand preparation fails."""
    pass


class PocketDetectionError(PipelineError):
    """Raised when pocket detection fails."""
    pass


class DockingError(PipelineError):
    """Raised when docking fails."""
    pass


class AnalysisError(PipelineError):
    """Raised when result analysis fails."""
    pass


class ReportGenerationError(PipelineError):
    """Raised when report generation fails."""
    pass


class ValidationError(PipelineError):
    """Raised when input validation fails."""
    pass