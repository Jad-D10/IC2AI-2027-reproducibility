"""C8 metric names in original column order."""
from .locked import CONFIG

AXES = CONFIG["axis_order"]
RATIOS = ["Jt", "Je", *AXES, "V", "X"]
LEVELS = ["S", "lower", "upper", "outside", "static", "D", "peak", "speed_rms",
          "thrust_rms", "Mx_rms", "My_rms", "Mz_rms"]
