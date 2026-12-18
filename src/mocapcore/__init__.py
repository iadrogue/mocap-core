"""mocapcore: core processing for optical motion capture recordings.

    from mocapcore import Recording, lowpass, force_platforms
"""
from .c3d import Recording
from .filters import lowpass, butterworth_coefficients
from .forceplate import ForcePlatform, force_platforms
from .rigid import fit_pose, to_lab, to_segment_frame
from .segments import End, Frame, Segment, segment_frame, pelvis_frame, davis_hip_centre, standing_positions
from .angles import cardan_xyz

__all__ = ["Recording", "lowpass", "butterworth_coefficients", "ForcePlatform", "force_platforms",
           "fit_pose", "to_lab", "to_segment_frame", "End", "Frame", "Segment", "segment_frame", "pelvis_frame",
           "davis_hip_centre", "standing_positions", "cardan_xyz"]
__version__ = "0.1.0"
