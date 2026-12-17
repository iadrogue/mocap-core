"""mocapcore: core processing for optical motion capture recordings.

    from mocapcore import Recording, lowpass, force_platforms
"""
from .c3d import Recording
from .filters import lowpass, butterworth_coefficients
from .forceplate import ForcePlatform, force_platforms

__all__ = ["Recording", "lowpass", "butterworth_coefficients", "ForcePlatform", "force_platforms"]
__version__ = "0.1.0"
