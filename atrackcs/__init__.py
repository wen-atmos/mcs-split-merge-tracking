# atrackcs/__init__.py
# Modified ATRACKCS package exports, documented 2026-12-01; see NOTICE.md.

__version__ = '2.1.1-area-centroid-motion-fixed-20261027'

from .config import ATRACKCSConfig
from .identify import read_identify_mcs_parallel
from .tracking import finder_msc


def __getattr__(name):
    """Load optional feature dependencies only when feature export is used."""
    if name == "resume_track":
        from .features import resume_track
        return resume_track
    raise AttributeError(name)
