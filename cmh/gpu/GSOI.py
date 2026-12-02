# pip3 install numpy matplotlib itertools pandas importlib

import multiprocessing
import time
import string
import random
import multiprocessing as mp
import numpy as np
import matplotlib.pyplot as plt
from itertools import cycle
import pickle
import numpy as np  # linear algebra
import pandas as pd  # data processing, CSV file I/O (e.g. pd.read_csv)
import matplotlib.pyplot as plt
import os
import sys
from os import listdir
import biot_savart
import importlib

# This file lives in cmh/gpu/; the repo root (three levels up) holds the
# cmh package with the shared kernel.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from cmh.kernel import evaluate_kernel

USE_DIVERGENCE_FREE = True
USE_DIVERGENCE_FREE_tag = "divfree" if USE_DIVERGENCE_FREE else "original"
plt.rcParams.update({"font.size": 30})

mu0 = 4 * np.pi * 1e-7

# 1/r
power = 1
kappa = 0.001
q = 5.842

C = 1.602176634e-19
bond = 3e-10
I = 1
k = 1e9
k = 0

edge_factor = 1.8


def fill_lookup_table_from_positions(positions_df):
    lookup_table = {}
    # print('Filling lookup table: fill_lookup_table_from_positions')
    f = open("lt_" + USE_DIVERGENCE_FREE_tag + ".txt", "w+")
    f.write("starting..\n")
    moving_electrons = positions_df.loc[
        (positions_df.type == "H") & (positions_df.y == 0)
    ]
    ions = positions_df.loc[positions_df.type == "Ne"]

    moving_electrons = np.array(moving_electrons)
    ions = np.array(ions)
    cc = 0
    for me in moving_electrons:
        movingElectron_x = me[1]
        movingElectron_z = me[3]

        f.write(
            "movingElectron_x="
            + str(movingElectron_x)
            + ",movingElectron_z="
            + str(movingElectron_z)
            + "\n"
        )
        f.flush()
        B_temp_X = 0
        B_temp_Z = 0
        for ion in ions:
            ion_x = ion[1]
            ion_y = ion[2]
            ion_z = ion[3]

            if ion_y >= -extent and ion_y <= extent:
                d = distance(movingElectron_x, movingElectron_z, ion_x, ion_y, ion_z)
                exp_factor = np.exp(-k * d)
                temp = B_SOI_XZ(ion_x, ion_y, ion_z, movingElectron_x, movingElectron_z)
                B_temp_X += exp_factor * temp[0]
                B_temp_Z += exp_factor * temp[1]

        print(cc, "Added ", movingElectron_x, movingElectron_z, ion_x, ion_y, ion_z)
        cc += 1
        lookup_table[(movingElectron_x, movingElectron_z)] = (B_temp_X, B_temp_Z)
    f.close()
    return lookup_table


def fill_lookup_table(rangeions_x, rangeions_y, rangeions_z, extent, k, kappa):
    print("Filling lookup table")
    lookup_table = {}
    # f = open("fill_lookup_table_progress_" + USE_DIVERGENCE_FREE_tag + ".txt", "w")
    for movingElectron_x in range(-rangeions_x - 1, rangeions_x + 2, 2):
        for movingElectron_z in range(-rangeions_z - 1, rangeions_z + 2, 2):

            # f.write(
            #     "movingElectron_x="
            #     + str(movingElectron_x)
            #     + ",movingElectron_z="
            #     + str(movingElectron_z)
            #     + "\n"
            # )
            # f.flush()
            B_temp_X = 0
            B_temp_Z = 0
            # for ion_x in range(movingElectron_x-extent, movingElectron_x+extent+1, 2):
            for ion_x in range(-rangeions_x, rangeions_x + 1, 2):
                # if ion_x < -rangeions_x or ion_x > rangeions_x:
                #     continue
                for ion_z in range(-rangeions_z, rangeions_z + 1, 2):
                    for ion_y in range(-extent, extent + 1, 2):
                        # for ion_y in range(-rangeions_y, rangeions_y+1, 2):
                        # if ion_y < -rangeions_y or ion_y > rangeions_y:
                        #     continue
                        # for ion in range(-rangeions, rangeions+1, 2):

                        d = distance(
                            movingElectron_x, movingElectron_z, ion_x, ion_y, ion_z
                        )
                        exp_factor = np.exp(-k * d)
                        # exp_factor = 1
                        # print(movingElectron_x,movingElectron_z,exp_factor)
                        temp = B_SOI_XZ(
                            ion_x, ion_y, ion_z, movingElectron_x, movingElectron_z
                        )
                        B_temp_X += exp_factor * temp[0]
                        B_temp_Z += exp_factor * temp[1]
            lookup_table[(movingElectron_x, movingElectron_z)] = (B_temp_X, B_temp_Z)
            print("Added ", movingElectron_x, movingElectron_z)

    # f.close()
    return lookup_table


def fill_lookup_table_process(
    x_chunks_i, x_chunks, rangeions_x, rangeions_y, rangeions_z, output, extent, k, kappa
):
    lookup_table = []
    # f = open(
    #     "fill_lookup_table_progress_"
    #     + USE_DIVERGENCE_FREE_tag
    #     + "_x_chunks_i_"
    #     + str(x_chunks_i)
    #     + ".txt",
    #     "w",
    # )
    for movingElectron_x in x_chunks[x_chunks_i]:
        for movingElectron_z in range(-rangeions_z - 1, rangeions_z + 2, 2):
            # f.write(
            #     "movingElectron_x="
            #     + str(movingElectron_x)
            #     + ",movingElectron_z="
            #     + str(movingElectron_z)
            #     + "\n"
            # )
            # f.flush()
            B_temp_X = 0
            B_temp_Z = 0
            # for ion_x in range(movingElectron_x-extent, movingElectron_x+extent+1, 2):
            for ion_x in range(-rangeions_x, rangeions_x + 1, 2):

                for ion_z in range(-rangeions_z, rangeions_z + 1, 2):
                    for ion_y in range(-extent, extent + 1, 2):

                        d = distance(
                            movingElectron_x, movingElectron_z, ion_x, ion_y, ion_z
                        )
                        exp_factor = np.exp(-k * d)

                        temp = B_SOI_XZ(
                            ion_x, ion_y, ion_z, movingElectron_x, movingElectron_z
                        )
                        B_temp_X += exp_factor * temp[0]
                        B_temp_Z += exp_factor * temp[1]

            print("Added ", movingElectron_x, movingElectron_z)
            lookup_table += [
                {
                    "movingElectron_x": movingElectron_x,
                    "movingElectron_z": movingElectron_z,
                    "B_X": B_temp_X,
                    "B_Z": B_temp_Z,
                }
            ]
            # output.put({"movingElectron_x": movingElectron_x, "movingElectron_z": movingElectron_z,
            #             "B_X": B_temp_X, "B_Z": B_temp_Z})
    # f.close()
    output.put({"x_chunks_i": x_chunks_i, "lookup_table": lookup_table})


def parallel_fill_lookup_table(rangeions_x, rangeions_y, rangeions_z, extent, k, kappa):
    print("Filling lookup table")
    lookup_table = {}
    output = mp.Queue()
    cores = multiprocessing.cpu_count()

    x = range(-rangeions_x - 1, rangeions_x + 2, 2)
    x_chunks = np.array_split(x, cores)

    processes = [
        mp.Process(
            target=fill_lookup_table_process,
            args=(i, x_chunks, rangeions_x, rangeions_y, rangeions_z, output, extent, k, kappa),
        )
        for i in range(cores)
    ]

    for p in processes:
        p.start()

    print("finished p.start()")

    # *** Collect results while workers are still running ***
    results = [output.get() for _ in processes]

    # Now it's safe to join: processes have already successfully put their data
    for p in processes:
        p.join()

    print("finished p.join()")

    lookup_table = {}
    for r in results:
        for l in r["lookup_table"]:
            lookup_table[(l["movingElectron_x"], l["movingElectron_z"])] = (
                l["B_X"],
                l["B_Z"],
            )

    return lookup_table


def positions(folder, rangeions_x, rangeions_y, rangeions_z):
    positions_list_type = []
    positions_list_x = []
    positions_list_y = []
    positions_list_z = []
    for movingElectron_x in range(-rangeions_x - 1, rangeions_x + 2, 2):
        for movingElectron_z in range(-rangeions_z - 1, rangeions_z + 2, 2):

            for ion_y in range(-rangeions_y, rangeions_y + 1, 2):
                positions_list_type += ["H"]
                positions_list_x += [movingElectron_x]
                positions_list_y += [ion_y]
                positions_list_z += [movingElectron_z]
    for ion_x in range(-rangeions_x, rangeions_x + 1, 2):
        for ion_z in range(-rangeions_z, rangeions_z + 1, 2):

            for ion_y in range(-rangeions_y, rangeions_y + 1, 2):
                positions_list_type += ["Ne"]
                positions_list_x += [ion_x]
                positions_list_y += [ion_y]
                positions_list_z += [ion_z]
    f = open(folder + "/positions_" + USE_DIVERGENCE_FREE_tag + ".xyz", "w")
    f.write(str(len(positions_list_type)) + "\n\n")
    with f:
        for i in range(len(positions_list_type)):
            f.write(
                positions_list_type[i]
                + "\t"
                + str(positions_list_x[i])
                + "\t"
                + str(positions_list_y[i])
                + "\t"
                + str(positions_list_z[i])
                + "\n"
            )
    f.close()

    return pd.DataFrame(
        {
            "type": positions_list_type,
            "x": positions_list_x,
            "y": positions_list_y,
            "z": positions_list_z,
        }
    )


def B_GSOI_XZ_divfree(lookup_table, field_x, field_y, field_z, src_x, src_z, kappa):
    """
    Divergence-free CMH via the curl-derived closed form.
    field_* : field point coordinates on your grid (same units as existing code)
    src_*   : moving-electron coordinates (y=0 layer), used as r_i
    Returns (B_x, B_z) at the field point due to this single source electron.
    """

    # Vector from source (src_x, 0, src_z) to field (field_x, field_y, field_z), in metres
    dx = bond * (field_x - src_x) / 2.0
    dy = bond * (field_y - 0.0) / 2.0
    dz = bond * (field_z - src_z) / 2.0
    s = np.sqrt(dx * dx + dy * dy + dz * dz)

    # Radial envelope and its derivative (cmh.kernel.b_original):
    kappa_a = kappa * bond
    kappa_len = kappa * bond
    if s == 0.0:
        # avoid 0/0; in practice the near-field is dominated by b(s) and correction -> 0
        b = kappa_a / (kappa_len + 1e-30)
        alpha = 0.0
    else:
        b, bp = evaluate_kernel(s, kappa_a, kappa_len, kernel_type="original")
        alpha = 0.5 * bp * s  # = (b'(s)*s)/2

    # Source "C" vector from lookup (screened SOI sum) — Y component is 0 in your model
    Cx, Cz = lookup_table[(src_x, src_z)]
    Cy = 0.0
    C = np.array([Cx, Cy, Cz], dtype=float)

    # Unit vector r-hat from source to field
    if s == 0.0:
        rhat = np.array([0.0, 0.0, 0.0])
    else:
        rhat = np.array([dx, dy, dz]) / s

    # B = C*b + alpha * ( C - (C·rhat) rhat )
    correction = alpha * (C - np.dot(C, rhat) * rhat)
    B = C * b + correction

    # Return only the X and Z components (the code plots BX, BZ)
    return B[0], B[2]


def B_GSOI_XZ(lookup_table, rx, rz, movingElectron_x, y, movingElectron_z):
    d = distance(rx, rz, movingElectron_x, y, movingElectron_z)
    b, _ = evaluate_kernel(d, kappa * bond, kappa * bond, kernel_type="original")
    return (
        lookup_table[(movingElectron_x, movingElectron_z)][0] * b,
        lookup_table[(movingElectron_x, movingElectron_z)][1] * b,
    )


def B_BS(x, w):
    x = x * bond / 2
    if (x > w / 2) or (x < -w / 2):
        return I * mu0 / (2 * np.pi * x)
    else:
        return I * mu0 * x / (2 * np.pi * (w / 2) ** 2)


def B_BS_Nanoribbon(x, w):
    x = x * bond / 2
    return I * mu0 / (2 * np.pi * w) * np.log(abs(w / 2 + x) / abs(w / 2 - x))


def distance(movingElectron_x, movingElectron_z, ion_x, ion_y, ion_z):
    return np.sqrt(
        (bond * movingElectron_x / 2 - bond * ion_x / 2) ** 2
        + (bond * ion_y / 2) ** 2
        + (movingElectron_z * bond / 2 - bond * ion_z / 2) ** 2
    )


def B_SOI_XZ(ion_x, ion_y, ion_z, movingElectron_x, movingElectron_z):
    d = distance(movingElectron_x, movingElectron_z, ion_x, ion_y, ion_z)
    BX = (
        -q
        * C
        * mu0
        / (4 * np.pi)
        * (movingElectron_z * bond / 2 - ion_z * bond / 2)
        / (d**3)
    )
    BZ = (
        -q
        * C
        * mu0
        / (4 * np.pi)
        * (ion_x * bond / 2 - movingElectron_x * bond / 2)
        / (d**3)
    )
    BX = BX * (bond**2) * bond / 1e-10 * 1e9 / 1.602176634
    BZ = BZ * (bond**2) * bond / 1e-10 * 1e9 / 1.602176634
    return BX, BZ


def GSOI_process(
    x_chunks_i,
    x_chunks,
    lookup_table,
    rangeions_x,
    rangeions_y,
    rangeions_z,
    movingElectron_Z,
    output,
    kappa=kappa,
):
    # f = open("GSOI_x_chunks_i_" + str(x_chunks_i), "w")
    B_Total_X = []
    B_Total_Z = []
    # print(x_chunks_i)
    xPlot = []
    for rx in x_chunks[x_chunks_i]:
        B_temp_X = 0
        B_temp_Z = 0
        print(x_chunks_i, "\t\t", rx)
        # f.write(str(rx) + "\n")
        # f.flush()
        for y_pos in range(-rangeions_y, rangeions_y + 1, 2):
            for z_pos in range(-rangeions_z - 1, rangeions_z + 2, 2):
                for movingElectron in range(-rangeions_x - 1, rangeions_x + 2, 2):
                    if USE_DIVERGENCE_FREE:
                        BGSOI = B_GSOI_XZ_divfree(
                            lookup_table,
                            field_x=rx,
                            field_y=y_pos,
                            field_z=movingElectron_Z,
                            src_x=movingElectron,
                            src_z=z_pos,
                            kappa=kappa,
                        )
                    else:
                        BGSOI = B_GSOI_XZ(
                            lookup_table,
                            rx,
                            movingElectron_Z,
                            movingElectron,
                            y_pos,
                            z_pos,
                        )
                    B_temp_X += BGSOI[0]
                    B_temp_Z += BGSOI[1]
        B_Total_X += [B_temp_X / ((rangeions_x + 2) * bond * (rangeions_z + 2) * bond)]
        B_Total_Z += [B_temp_Z / ((rangeions_x + 2) * bond * (rangeions_z + 2) * bond)]
        xPlot += [rx]
        if rx > 0:
            break
    output.put(
        {
            "order": x_chunks_i,
            "xPlot": xPlot,
            "B_Total_X": B_Total_X,
            "B_Total_Z": B_Total_Z,
        }
    )
    # f.close()


def GSOI(folder, rangeions_x, rangeions_y, rangeions_z, movingElectron_Z, lookup_table, kappa):
    # print("Doing ", rangeions_x)

    size = rangeions_x * 10
    if rangeions_x == 0:
        size = 10
    totalpoints = 200
    x = np.linspace(-size, size, totalpoints)
    output = mp.Queue()
    cores = multiprocessing.cpu_count()
    f = open(folder + "/GSOI_cores", "w")
    f.write(str(cores))
    f.close()
    x = np.array_split(x, 2)
    x_chunks = np.array_split(x[0], cores)

    processes = [
        mp.Process(
            target=GSOI_process,
            args=(
                x,
                x_chunks,
                lookup_table,
                rangeions_x,
                rangeions_y,
                rangeions_z,
                movingElectron_Z,
                output,
                kappa,
            ),
        )
        for x in range(cores)
    ]

    for p in processes:
        p.start()
    for p in processes:
        p.join()
    results = [output.get() for p in processes]

    results_dict = {}
    for r in results:
        results_dict[r["order"]] = r

    B_Total_X = []
    B_Total_Z = []
    xPlot = []

    for r in range(cores):
        for x in results_dict[r]["xPlot"]:
            xPlot += [x]
        for x in results_dict[r]["B_Total_X"]:
            B_Total_X += [x]
        for x in results_dict[r]["B_Total_Z"]:
            B_Total_Z += [x]
    yPlot1 = np.array(B_Total_X)
    yPlot2 = np.array(B_Total_Z)
    xPlot = np.array(xPlot)

    BGSOI_df = pd.DataFrame({"x": xPlot, "BX": yPlot1, "BZ": yPlot2})
    csv_f = folder + "/z_" + str(movingElectron_Z)
    BGSOI_df.to_csv(csv_f + ".csv")

    bs = biot_savart.biot_savart()

    plt.figure(figsize=(10, 10))
    yPlot_BS_X = []
    yPlot_BS_Z = []

    x = np.linspace(-size, size, totalpoints)
    xPlot = x
    yPlot1 = BGSOI_df.BX.tolist()
    yPlot2 = BGSOI_df.BZ.tolist()

    temp = BGSOI_df.BX.tolist()
    temp.reverse()
    yPlot1 = yPlot1 + temp

    temp = BGSOI_df.BZ * -1
    temp = temp.tolist()
    temp.reverse()
    yPlot2 = yPlot2 + temp

    yPlot1 = np.array(yPlot1)
    yPlot2 = np.array(yPlot2)

    for i in xPlot:
        temp = bs.B(
            i * bond / 2,
            movingElectron_Z * bond / 2 + (rangeions_z + 2) * bond / 2,
            -(rangeions_x + 1) * bond / 2,
            (rangeions_x + 1) * bond / 2,
            (rangeions_z + 2) * bond,
        )
        # temp = bs.B(i*bond/2, movingElectron_Z*bond/2, 0, 2*rangeions_x *
        #             bond/2, -rangeions_z*bond/2, rangeions_z*bond/2)
        yPlot_BS_X += [temp[0]]
        yPlot_BS_Z += [temp[1]]
        # yPlot_BS += [B_BS(i/bond, rangeions_x*bond)]
    yPlot_BS_X = np.array(yPlot_BS_X)
    yPlot_BS_Z = np.array(yPlot_BS_Z)
    xPlot = np.array(xPlot)
    (l1,) = plt.plot(
        xPlot * bond / 2 * 1e6, yPlot1, c="b", linewidth=2, label="$B^{CMH}_x$"
    )
    (l2,) = plt.plot(
        xPlot * bond / 2 * 1e6, yPlot2, c="r", linewidth=2, label="$B^{CMH}_z$"
    )
    (l3,) = plt.plot(xPlot * bond / 2 * 1e6, yPlot_BS_X, c="g", label="$B^{rec}_x$")
    (l4,) = plt.plot(xPlot * bond / 2 * 1e6, yPlot_BS_Z, c="k", label="$B^{rec}_z$")
    # l5, = plt.plot(xPlot*bond/2*1e+6, yPlot_BS_X_Forkl, c='m', label='$B^{F,rec}_x$')
    # l6, = plt.plot(xPlot*bond/2*1e+6, yPlot_BS_Z_Forkl, c='y', label='$B^{F,rec}_z$')
    # l5, = plt.plot(x, yPlot_BS, c='b', label='$B^{cir}_z$')
    # plt.ylim(-30, 30)
    plt.ylabel("$B$")
    plt.xlabel("Nanoribbon width ($\mu$m)")
    plt.legend(handles=[l1, l2, l3, l4])
    plt.savefig(csv_f, bbox_inches="tight", transparent=False)


if __name__ == "__main__":
    rangeions_x = int(sys.argv[1])
    rangeions_y = int(sys.argv[2])
    rangeions_z = int(sys.argv[3])
    extent = int(sys.argv[4])
    Z = int(sys.argv[5])
    k = int(sys.argv[6])
    kappa = float(sys.argv[7])
    
    folder = (
        "x_"
        + str(rangeions_x)
        + "_y_"
        + str(rangeions_y)
        + "_z_"
        + str(rangeions_z)
        + "_extent_"
        + str(extent)
        + "_ca"
        + str(kappa).replace(".", "-")
        + "_cb"
        + str(kappa).replace(".", "-")
        + "_k" + str(k).replace(".", "-")
        + "_"
        + USE_DIVERGENCE_FREE_tag
    )
    try:
        os.mkdir(folder)
    except FileExistsError:
        pass
    f = open(folder + "/overall_progress", "w")
    # p = positions(folder,rangeions_x, rangeions_y, rangeions_z)
    # p.to_csv(folder + "/positions.csv")

    do_reduced = False
    f.write("starting lookup table\n")
    f.flush()
    if not os.path.exists(folder + "/lookup_table.pkl"):
        lookup_table = parallel_fill_lookup_table(rangeions_x, rangeions_y, rangeions_z, extent, k, kappa)
        a_file = open(folder + "/lookup_table.pkl", "wb")
        pickle.dump(lookup_table, a_file)
        a_file.close()
    else:
        a_file = open(folder + "/lookup_table.pkl", "rb")
        lookup_table = pickle.load(a_file)
        a_file.close()
    f.write("finished lookup table\n")
    f.flush()
    f.write("starting GSOI\n")
    f.flush()
    GSOI(folder, rangeions_x, rangeions_y, rangeions_z, Z, lookup_table, kappa)
    f.write("finished GSOI\n")
    f.flush()
    f.close()
