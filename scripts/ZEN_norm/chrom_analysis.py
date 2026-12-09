"""
Backward-compatibility shim.

ChromAnalysisCore and ChromAnalysisExtended have been split into their own
modules (chrom_analysis_core.py and chrom_analysis_extended.py).
This file re-exports both so existing `from .chrom_analysis import …` imports
continue to work without change.
"""
from .chrom_analysis_core import ChromAnalysisCore
from .chrom_analysis_extended import ChromAnalysisExtended

__all__ = ["ChromAnalysisCore", "ChromAnalysisExtended"]
