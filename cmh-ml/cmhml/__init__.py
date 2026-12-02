"""CMH-ML: magnetic fields of moving charges from the current-magnetisation hypothesis.

Pick a kernel and a system; every function returns the CMH field next to the Biot-Savart field.

    import cmhml
    k = cmhml.load_kernel("L2")                 # "CMH-ML", "L1", "L2" or "L2'"
    cmhml.weibel_field(1e24, 150, 80, k)        # plasma
    cmhml.wire_profile(k, R=30)                 # Cu wire
    cmhml.ribbon_field(k, n_rows=7)             # graphene nanoribbon
    cmhml.benzene_axis(k)                       # molecule
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "model"))

from .kernels import DESCRIPTION, KERNELS, Kernel, load_kernel  # noqa: E402
from .plasma import weibel_field  # noqa: E402
from .wire import wire_profile, paper_wire_profile  # noqa: E402
from .ribbon import ribbon_field  # noqa: E402
from .molecule import benzene_field, benzene_axis, benzene_map  # noqa: E402

__all__ = ["DESCRIPTION", "KERNELS", "Kernel", "load_kernel", "weibel_field", "wire_profile",
           "paper_wire_profile", "ribbon_field", "benzene_field", "benzene_axis", "benzene_map"]
