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

from os import listdir
import sys
from .constants import *


def B_SOI_XYZ(
    q, p1_x, p1_y, p1_z, v1_x, v1_y, v1_z, p2_x, p2_y, p2_z, v2_x, v2_y, v2_z
):
    d = distance(p1_x, p1_y, p1_z, p2_x, p2_y, p2_z)
    p_x = p1_x - p2_x
    p_y = p1_y - p2_y
    p_z = p1_z - p2_z
    v_x = v1_x - v2_x
    v_x = -v_x
    v_y = v1_y - v2_y
    v_y = -v_y
    v_z = v1_z - v2_z
    v_z = -v_z
    BX = (
        -q
        * C
        * mu0
        / (4 * np.pi)
        * distance_unit**2
        * (p_y * v_z - p_z * v_y)
        / (d**3)
        / time_unit
    )
    BY = (
        -q
        * C
        * mu0
        / (4 * np.pi)
        * distance_unit**2
        * (p_z * v_x - p_x * v_z)
        / (d**3)
        / time_unit
    )
    BZ = (
        -q
        * C
        * mu0
        / (4 * np.pi)
        * distance_unit**2
        * (p_x * v_y - p_y * v_x)
        / (d**3)
        / time_unit
    )

    # print('q', q, 'p1_x', p1_x, 'p1_y', p1_y, 'p1_z', p1_z, 'p2_x',
    #       p2_x, 'p2_y', p2_y, 'p2_z', p2_z, 'B:', BX, BY, BZ)

    return BX, BY, BZ


def distance(ax, ay, az, bx, by, bz):
    return np.sqrt(
        (ax * distance_unit - bx * distance_unit) ** 2
        + (ay * distance_unit - by * distance_unit) ** 2
        + (az * distance_unit - bz * distance_unit) ** 2
    )


def fill_lookup_table_from_positions(positions_df, from_particle, to_particle):
    lookup_table = {}
    print("Filling lookup table: fill_lookup_table_from_positions")

    ofile = open("output_" + str(from_particle) + "_" + str(to_particle) + ".out", "w")

    particles = np.array(positions_df)
    cc = 0
    # for p1id, p1 in positions_df.loc[positions_df['Atom'] == 'e'].iterrows():
    for p1id, p1 in positions_df.iterrows():
        if p1id <= to_particle and p1id >= from_particle:
            ofile.write(str(p1id) + "\n")
            ofile.flush()
            p1_id = p1id
            p1_q = p1[2]
            p1_x = p1[3]
            p1_y = p1[4]
            p1_z = p1[5]
            v1_x = p1[6]
            v1_y = p1[7]
            v1_z = p1[8]

            B_temp_X = 0
            B_temp_Y = 0
            B_temp_Z = 0
            # for p2id, p2 in positions_df.loc[positions_df['Atom'] != 'e'].iterrows():
            for p2id, p2 in positions_df.iterrows():
                p2_id = p2id
                if p2_id != p1_id:
                    p2_q = p2[2]
                    p2_x = p2[3]
                    p2_y = p2[4]
                    p2_z = p2[5]
                    v2_x = p2[6]
                    v2_y = p2[7]
                    v2_z = p2[8]

                    d = distance(p1_x, p1_y, p1_z, p2_x, p2_y, p2_z)
                    if d != 0:

                        if p2_q == 0:
                            p2_q = -1
                        # print('p2_q', p2_q)
                        exp_factor = np.exp(-k * d)

                        temp = B_SOI_XYZ(
                            p2_q,
                            p1_x,
                            p1_y,
                            p1_z,
                            v1_x,
                            v1_y,
                            v1_z,
                            p2_x,
                            p2_y,
                            p2_z,
                            v2_x,
                            v2_y,
                            v2_z,
                        )
                        B_temp_X += exp_factor * temp[0]
                        B_temp_Y += exp_factor * temp[1]
                        B_temp_Z += exp_factor * temp[2]
                        """
                        if p2_q != 0:
                    
                            exp_factor = np.exp(-k*d)
                            temp = B_SOI_XYZ(p2_q, p1_x, p1_y, p1_z, v1_x, v1_y,
                                            v1_z, p2_x, p2_y, p2_z, v2_x, v2_y, v2_z)
                            B_temp_X += exp_factor * temp[0]
                            B_temp_Y += exp_factor * temp[1]
                            B_temp_Z += exp_factor * temp[2]
                        """
                        # print(d,exp_factor,temp[0],B_temp_X)

            print(cc, "Added ", p1_id)
            cc += 1
            lookup_table[(p1_id)] = (B_temp_X, B_temp_Y, B_temp_Z)
    ofile.close()
    return lookup_table


def estimate_current(positions_df):
    w1 = positions_df[3].min()
    w2 = positions_df[3].max()
    h1 = positions_df[4].min()
    h2 = positions_df[4].max()
    h = h2 - h1
    z = h / 2

    area_units = distance_unit**2
    speed_units = distance_unit / time_unit
    n = 2 / (3.509300 * distance_unit) ** 3
    v = positions_df[8].mean() * speed_units
    A = h * (w2 - w1) * area_units
    I = -n * v * A * C
    return I
