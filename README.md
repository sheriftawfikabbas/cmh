# CMH: the current-magnetisation hypothesis

CMH is an alternative to Biot–Savart/Maxwell–Lorentz magnetic induction. Instead of
building the field from a current density, it builds it from pairwise,
relative-motion correlations between charges, smoothed by a finite-range radial
kernel. This repository is the public code release, in two parts:

- [`cmh/`](cmh) — CMH: the field library, the tools used to test it against
  Biot–Savart and DFT/TDDFT references, a Lorentz-covariant extension, and the
  legacy pipeline behind the earliest CMH preprint.
- [`cmh-ml/`](cmh-ml) — CMH-ML: the learned kernels and end-to-end field
  calculations (plasmas, wires, graphene nanoribbons, molecules), with a GUI and
  reproduction of the CMH-ML paper.

## Theory

### The CMH source

For a charge `i` moving through the fields sourced by every other charge `j`,
CMH defines a per-particle "correlation vector"

```
C_i = Σ_{j≠i} (v_i − v_j) × E_j(r_i)
```

i.e. the sum, over all other charges, of the relative velocity crossed with the
electric field that charge `j` produces at `i`'s position. `C_i` is a property
of the source configuration alone — it does not depend on the field point `r`.

### The radial kernel and the divergence-free field

The field at a point `r`, a distance `s = |r − r_i|` from source `i`, is

```
B_i(r) = b(s) C_i + (s b'(s)/2) [C_i − (C_i·ŝ) ŝ]          ŝ = (r−r_i)/s
```

`b(s)` is a finite-range kernel; the only one implemented is

```
b(s) = a / (s + κ)          (a = κ by default)
```

which is regular at `s → 0` (unlike a `1/s` Biot–Savart-type singularity) and
recovers the ordinary `1/ρ` wire field far from the source. `cmh/kernel.py` is
the single source of truth for `b(s)` and `b'(s)` — every other module (CPU or
GPU) calls into it rather than redefining the kernel. The second term above is
the divergence-free correction; dropping it gives the "original" (non-
divergence-free) CMH field used in earlier work.

`κ` is the one structural difference between CMH and its 19th-century
relational predecessor, Weber electrodynamics — and, as shown in
`papers/paper_10_Reconnection`, it is the *only* thing standing between a
bounded field and a field that diverges as a current sheet collapses to zero
thickness. Because of that, several of the papers below are specifically about
whether `κ` (and CMH's boundedness more generally) can be pinned down
independently rather than fitted after the fact.

### Known extensions

- **Self-energy / far-field divergence.** The raw kernel's `1/s` far tail gives
  infinite field self-energy for a bounded source with a nonzero net moment.
  `cmh/molecules/cmh_reciprocal_source.py` fixes this for molecular calculations by
  applying CMH's own source rule symmetrically to the ionic background (a
  "reciprocal ion source"), without changing `b(s)` itself.
- **Lorentz covariance.** `cmh/relativistic/` extends CMH to retarded
  worldline events, so the field a source produces depends on where/when that
  source *was*, not where it is "now" — the standard requirement for a
  relativistic field theory. It also derives the non-relativistic equation of
  motion under CMH ("Eq. 50": `m r̈_i = f_i,ext + e ṙ_i × B_CMH(r_i)`).

## Code

The repository has two parts: **CMH** itself (the theory's field library and the
tools that test it) and **CMH-ML** (the learned kernels and the end-to-end field
calculations of the CMH-ML paper).

```
cmh/                               CMH: the field library and everything built on it
  kernel.py                          b(s), b'(s) — single source of truth
  constants.py                       shared physical/model constants
  b_cmh.py, b_soi.py                 divergence-free / original field at a point
  b_soi_parallel.py                  multiprocessing field-map evaluation
  biot_savart.py                     reference Biot–Savart field, for comparison
  gpu/                               batched field + lookup tables over (κ, a) sweeps
    GSOI.py, GSOI_gpu.py               CPU / torch (GPU) versions
    test_gsoi_gpu_eq23.py              regression test
    job*.sh, run_*                     cluster job scripts
  molecules/                         molecular CMH-vs-Biot–Savart analysis
    cmh_molecular_observables.py       near-field suppression, NICS, bond asymmetry
    cmh_nonplanar.py                   non-planar/twisted geometries
    cmh_polycyclic.py                  benzene → naphthalene → azulene →
                                        corannulene → annulene-18 aromatic set
    cmh_nv_prediction.py               field values at NV-centre stand-off distances
    cmh_reciprocal_source.py           the reciprocal-ion-source self-energy fix
    verify_reciprocal_source.py,
    generate_v4_results.py, tests/     verification scripts and pytest suite
  dft/                               Gaussian16 + Octopus TDDFT integration
    cmh_octopus.py                     CMH field from an Octopus TDDFT run
    extract_g16_to_octopus_xyz.py,
    generate_cmh_qsub_scripts*.py      geometry conversion, batch job generation
    compute_topology_table.py, analyze_cmh_bs_ratio.py,
    verify_bs_brute_force.py, plot_cmh_cross_section.py   analysis and plots
  relativistic/                      Lorentz-covariant CMH (retarded worldlines)
    cmh_retarded.py                    retarded 4-potential/field, Lorentz utilities
    dynamics.py                        Eq. 50 demonstrations
    test_eq50.py                       pytest regression tests
  legacy_nanowire/                   earlier preprint: Biot–Savart post-processing
                                      of a LAMMPS nanowire trajectory

cmh-ml/                            CMH-ML: learned kernels (CMH-ML, L1, L2, L2′) and
                                     CMH vs Biot–Savart fields in plasmas, wires,
                                     graphene nanoribbons and molecules; GUI
                                     (streamlit run app.py) and reproduction of the
                                     paper's figures — see cmh-ml/README.md
```

`results/` trees, precomputed lookup tables (`*.pkl`/`*.pt`), and the
Gaussian16/Octopus job outputs used while developing `cmh/` are not committed
here — they are large, regenerable from the scripts above, and not part of the
library itself.

## Using CMH

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt        # core (numpy, scipy, pandas, matplotlib, torch)
```

Evaluate the kernel directly:

```python
from cmh.kernel import evaluate_kernel

b, b_prime = evaluate_kernel(s=1e-9, a=1e-9, kappa=1e-9, kernel_type="original")
```

Evaluate the full divergence-free field at a point from a set of sources, on
CPU (`cmh/b_cmh.py::B_GSOI_XYZ`) or in batched form on GPU
(`cmh/gpu/GSOI_gpu.py`, requires `torch` + CUDA).

Run the molecular CMH-vs-Biot–Savart comparisons:

```bash
python3 cmh/molecules/cmh_molecular_observables.py
python3 -m pytest cmh/molecules/tests
```

Run the relativistic extension's checks and demonstrations:

```bash
pip install -r cmh/relativistic/requirements.txt
python3 -m pytest cmh/relativistic/test_eq50.py
python3 cmh/relativistic/dynamics.py               # writes app*.pdf figures
python3 cmh/relativistic/figures/make_retarded_worldline_figure.py
```

The DFT/TDDFT integration scripts under `cmh/dft/` expect a local Gaussian16
and/or Octopus installation and are meant to be run from a job-submission
environment (see `cmh/dft/g16_opt_b3lyp/README.md` and
`cmh/dft/octopus_10p1_samples/README.md`), not as a standalone pip package.

## Using CMH-ML

```bash
cd cmh-ml
streamlit run app.py                     # GUI
python paper/reproduce_figures.py        # the paper's figures
```

```python
import cmhml
cmhml.weibel_field(1e24, 150, 80, cmhml.load_kernel("L2"))
```

See [`cmh-ml/README.md`](cmh-ml/README.md) for the wire, ribbon and molecule calls.

## Published papers

- Sherif Abdulkader Tawfik and Salvy P. Russo, *Magnetic fields from
  microscopic sources: a new quantum-based discrete interaction approach*,
  Physical Chemistry Chemical Physics (PCCP), DOI:
  [10.1039/d6cp01344a](https://doi.org/10.1039/d6cp01344a) — introduces the
  CMH framework implemented in this repository.

Everything else in the codebase (the GPU pipeline, the molecular/DFT
verification scripts, and the relativistic extension) supports work still in
preprint/manuscript form; this list will grow as those are published.
