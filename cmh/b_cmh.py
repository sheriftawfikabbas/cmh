# pip3 install numpy matplotlib itertools pandas importlib

import pickle
import time
import string
import random
import multiprocessing as mp
import numpy as np
import matplotlib.pyplot as plt
from itertools import cycle

import numpy as np  # linear algebra
import pandas as pd  # data processing, CSV file I/O (e.g. pd.read_csv)
import matplotlib.pyplot as plt

from .constants import *
from . import constants
from .kernel import evaluate_kernel
# from_point = 0
# to_point = 1


def distance(ax, ay, az, bx, by, bz):
    return np.sqrt(
        (ax * distance_unit - bx * distance_unit) ** 2
        + (ay * distance_unit - by * distance_unit) ** 2
        + (az * distance_unit - bz * distance_unit) ** 2
    )


def B_GSOI_XYZ(
    positions_df,
    lookup_table,
    p_id,
    space_x,
    space_y,
    space_z,
    kernel_type=None,
):
    """
    Divergence-free CMH version of the GSOI field from particle p_id at point
    (space_x, space_y, space_z).

    It starts from a scalar CMH field:

        B_raw = C_i * b(s),

    with a radial kernel b(s) selected via `kernel_type` (default:
    constants.kernel_type; see cmh.kernel for the available kernels), and
    then adds the CMH divergence-free correction:

        B_i^*(r) = C_i b(s)
                 + (b'(s) s / 2) [ C_i - (C_i · s_hat) s_hat ].

    `kernel_type` defaults to constants.kernel_type so existing callers are
    unaffected unless that constant is changed, or a kernel is requested
    explicitly for this call.
    """
    if kernel_type is None:
        kernel_type = constants.kernel_type

    # --- 1. Source position (simulation units) ---
    p_x = positions_df.loc[p_id].x
    p_y = positions_df.loc[p_id].y
    p_z = positions_df.loc[p_id].z

    # --- 2. Distance s = |r - r_i| (in metres), using the SAME distance() helper ---
    s = distance(p_x, p_y, p_z, space_x, space_y, space_z)

    # --- 3. Radial envelope b(s) and derivative b'(s) ---
    a = curvature_a * distance_unit
    kappa = curvature_b * distance_unit
    b, b_prime = evaluate_kernel(s, a, kappa, kernel_type=kernel_type)

    # --- 4. Original raw field: this is EXACTLY what your old code did ---
    #     B_raw = C * b(s)
    C_vec = np.array(lookup_table[p_id][:3], dtype=float)
    B_raw = C_vec * b

    # If s == 0 or b == 0, the correction term vanishes (or is ill-defined);
    # in either case, we just return the original raw field.
    if s == 0.0 or b == 0.0:
        return B_raw[0], B_raw[1], B_raw[2]

    # --- 5. Unit vector s_hat from source to field point ---
    #     We reconstruct the displacement in metres, consistent with distance()
    dx = (space_x - p_x) * distance_unit
    dy = (space_y - p_y) * distance_unit
    dz = (space_z - p_z) * distance_unit
    # s is already sqrt(dx^2 + dy^2 + dz^2)
    s_hat = np.array([dx, dy, dz], dtype=float) / s

    # --- 7. Divergence-free correction term ---
    #     alpha = (b'(s) * s) / 2
    alpha = 0.5 * b_prime * s
    # component of C_vec perpendicular to s_hat
    C_dot_s = np.dot(C_vec, s_hat)
    C_perp = C_vec - C_dot_s * s_hat

    # Full divergence-free field:
    #     B_star = B_raw + alpha * C_perp
    B_star = B_raw + alpha * C_perp

    return B_star[0], B_star[1], B_star[2]



def GSOI_single_point(
    x, y, z, positions_df, lookup_table, kernel_type=None
):
    B_temp_X = 0
    B_temp_Y = 0
    B_temp_Z = 0
    for p_id in lookup_table.keys():
        # p_id = int(p_id)
        BGSOI = B_GSOI_XYZ(
            positions_df, lookup_table, p_id, x, y, z,
            kernel_type=kernel_type,
        )
        B_temp_X += BGSOI[0]
        B_temp_Y += BGSOI[1]
        B_temp_Z += BGSOI[2]
        # print(BGSOI)
        # print(p_id,B_temp_X,B_temp_Y,B_temp_Z)
        # if np.isnan(B_temp_X):
        #     break
    return B_temp_X, B_temp_Y, B_temp_Z

