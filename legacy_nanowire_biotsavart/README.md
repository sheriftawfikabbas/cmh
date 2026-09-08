# Legacy: nanowire Biot–Savart pipeline

Python analysis scripts (`analysis/`) and LAMMPS MD input/output (`lammps/`)
used to obtain the results in the earlier preprint:

- Sherif Abdulkader Tawfik, *Ab initio calculation of magnetic field
  induction of nanowires*.
  https://www.researchsquare.com/article/rs-4140529/v1

This is conventional Biot–Savart post-processing of a classical MD
trajectory, predating the CMH kernel in [`cmh/`](../cmh) and the
divergence-free GSOI pipeline in
[`cmh_v2_divergence-free_new-kernel/`](../cmh_v2_divergence-free_new-kernel).
Kept here for reproducibility of that preprint; not under active
development.
