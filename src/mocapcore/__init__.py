"""mocapcore: core processing for optical motion capture recordings.

    from mocapcore import Recording, lowpass, force_platforms
"""
from .c3d import Recording
from .filters import lowpass, butterworth_coefficients
from .forceplate import ForcePlatform, force_platforms
from .rigid import fit_pose, to_lab, to_segment_frame
from .segments import End, Frame, Segment, segment_frame, pelvis_frame, davis_hip_centre, standing_positions
from .angles import cardan_xyz
from .inertia import DEMPSTER_MASS_FRACTION, frustum_cg_fraction, frustum_inertia, centre_of_mass
from .derivatives import first_derivative, second_derivative, angular_velocity, angular_acceleration
from .dynamics import BodySegment, newton_euler, ground_wrench, at_frames, resolve, joint_power, joint_angular_velocity
from .assignment import force_structures, assign_structures, assignment_masks
from .model import LowerBodyModel, MarkerNames, Kinematics, ground_on_feet

__all__ = ["Recording", "lowpass", "butterworth_coefficients", "ForcePlatform", "force_platforms",
           "fit_pose", "to_lab", "to_segment_frame", "End", "Frame", "Segment", "segment_frame", "pelvis_frame",
           "davis_hip_centre", "standing_positions", "cardan_xyz", "DEMPSTER_MASS_FRACTION", "frustum_cg_fraction",
           "frustum_inertia", "first_derivative", "second_derivative", "angular_velocity", "angular_acceleration",
           "BodySegment", "newton_euler", "ground_wrench", "at_frames", "resolve", "joint_power", "joint_angular_velocity", "centre_of_mass",
           "force_structures", "assign_structures", "assignment_masks",
           "LowerBodyModel", "MarkerNames", "Kinematics", "ground_on_feet"]
__version__ = "0.1.0"
