# Modified ATRACKCS configuration, documented 2026-12-01; see NOTICE.md.

class ATRACKCSConfig:
    """Default configuration settings for the storm tracking library."""

    TB_VALUE = 215  # Cold-cloud threshold (K)
    AREA_VALUE = 1000  # Minimum cloud hull area (km²)
    THRESHOLD_OVERLAPPING_PERCENTAGE = 40  # Minimum overlap (%)
    DURATION = 3  # Minimum consecutive hourly records
    N_JOBS = -1  # Identification workers (-1 uses all CPUs)
    UTC_LOCAL_HOUR = 0  # Time shift (hours)
