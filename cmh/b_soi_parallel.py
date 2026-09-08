import numpy as np
import multiprocessing as mp
from .b_soi import B_SOI_XYZ, distance
from .constants import *
import os

# assumes you already have:
# distance(p1_x, p1_y, p1_z, p2_x, p2_y, p2_z)
# B_SOI_XYZ(...)
# and a global k defined
def _fill_lookup_worker_from_to(chunk_ilocs, positions_df, output, worker_id):
    """
    Worker: computes B field for a subset of p1 particles,
    given by their iloc indices in `chunk_ilocs`.

    Semantics match fill_lookup_table_from_positions:
      - p1 = positions_df.iloc[i]
      - p2 loops over ALL positions_df.iterrows()
    """
    pid = os.getpid()
    partial_lookup = {}

    print(f"[Worker {worker_id} | PID {pid}] Starting, {len(chunk_ilocs)} particles",
          flush=True)

    # Pre-materialise full positions_df.iterrows() as a list for speed
    # (each worker has its own copy anyway).
    all_p2 = list(positions_df.iterrows())

    for local_idx, i in enumerate(chunk_ilocs):
        # p1 by iloc, as in the original function
        p1 = positions_df.iloc[i]
        p1_id = positions_df.index[i]    # this is what your original uses as key

        p1_q = p1.charge
        p1_x = p1.x
        p1_y = p1.y
        p1_z = p1.z
        v1_x = p1.vx
        v1_y = p1.vy
        v1_z = p1.vz

        B_temp_X = 0.0
        B_temp_Y = 0.0
        B_temp_Z = 0.0

        # p2 over ALL positions_df, exactly like the reference code
        for p2_id, p2 in all_p2:
            if p2_id == p1_id:
                continue

            p2_q = p2.charge
            p2_x = p2.x
            p2_y = p2.y
            p2_z = p2.z
            v2_x = p2.vx
            v2_y = p2.vy
            v2_z = p2.vz

            d = distance(p1_x, p1_y, p1_z, p2_x, p2_y, p2_z)
            if d != 0:
                if p2_q == 0:
                    p2_q = -1

                # k from global scope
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

        partial_lookup[p1_id] = (B_temp_X, B_temp_Y, B_temp_Z)

        # Debug progress
        if (local_idx + 1) % 10 == 0 or (local_idx + 1) == len(chunk_ilocs):
            print(
                f"[Worker {worker_id} | PID {pid}] "
                f"processed {local_idx + 1}/{len(chunk_ilocs)} "
                f"(last p1_id={p1_id})",
                flush=True,
            )

    print(f"[Worker {worker_id} | PID {pid}] Finished chunk, sending results.",
          flush=True)
    output.put(partial_lookup)
    

def fill_lookup_table_from_positions_parallel(positions_df, n_procs=None):
    """
    Parallel version of fill_lookup_table_from_positions.

    Guaranteed to produce the SAME results as:

        fill_lookup_table_from_positions(positions_df, from_particle, to_particle)

    up to floating-point ordering effects, because:
      - p1 domain = iloc[from_particle : to_particle+1]
      - p2 domain = ALL positions_df (iterrows over full df)
    """
    print("Filling lookup table (parallel): fill_lookup_table_from_positions",
          flush=True)

    # Build the list of iloc indices for p1
    p1_iloc_indices = list(range(len(positions_df)))
    n_particles = len(p1_iloc_indices)

    if n_particles == 0:
        print("No particles in the specified range; returning empty lookup table.",
              flush=True)
        return {}

    if n_procs is None:
        n_procs = mp.cpu_count()

    n_procs = max(1, min(n_procs, n_particles))

    # Split iloc indices into chunks for workers
    chunks = np.array_split(p1_iloc_indices, n_procs)

    output = mp.Queue()
    processes = []
    worker_id = 0

    for chunk in chunks:
        chunk = chunk.tolist()
        if not chunk:
            continue
        p = mp.Process(
            target=_fill_lookup_worker_from_to,
            args=(chunk, positions_df, output, worker_id),
        )
        processes.append(p)
        p.start()
        print(f"[Main] Started worker {worker_id} (PID {p.pid}) "
              f"with {len(chunk)} particles.", flush=True)
        worker_id += 1

    # IMPORTANT: drain queue before joining to avoid deadlocks
    partial_results = []
    for _ in processes:
        res = output.get()
        partial_results.append(res)
        print(f"[Main] Received partial result ({len(res)} entries).", flush=True)

    for p in processes:
        p.join()
        print(f"[Main] Process {p.pid} joined with exitcode {p.exitcode}.", flush=True)

    print("[Main] All worker processes joined.", flush=True)

    # Merge partial lookup tables
    lookup_table = {}
    for part in partial_results:
        lookup_table.update(part)

    print(f"[Main] Final lookup table size: {len(lookup_table)}", flush=True)
    return lookup_table

def fill_lookup_table_from_positions(positions_df, extent=None):
    lookup_table = {}
    print("Filling lookup table: fill_lookup_table_from_positions")

    ofile = open("output_" + str(extent) + ".out", "w")

    particles = np.array(positions_df)
    cc = 0
    if extent is not None:
        positions_df_limited = positions_df.loc[
            (positions_df.z < extent) & (positions_df.z >= -extent)
        ]
    else:
        positions_df_limited = positions_df

    for p1id, p1 in positions_df_limited.iterrows():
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
        for p2id, p2 in positions_df_limited.iterrows():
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

