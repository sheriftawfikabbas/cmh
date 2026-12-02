# CMH: the current-magnetisation hypothesis

CMH is an alternative to Biot–Savart/Maxwell–Lorentz magnetic induction. Instead of
building the field from a current density, it builds it from pairwise,
relative-motion correlations between charges, smoothed by a finite-range radial
kernel. This repository is the public code release.

- [`cmh/`](cmh) — CMH: the field library, the tools used to test it against
  Biot–Savart and DFT/TDDFT references, a Lorentz-covariant extension, and the
  legacy pipeline behind the earliest CMH preprint.
- [`cmh-ml/`](cmh-ml) — CMH-ML: the learned kernels and end-to-end field
  calculations (plasmas, wires, graphene nanoribbons, molecules), with a GUI and
  reproduction of the CMH-ML paper.
- [`fitting/`](fitting) — source code for fitting and plotting CMH-ML and
  **CMHAE-ML**, its all-electron wire refit.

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

`b(s)` is the radial kernel. The analytical CMH kernel is

```
b(s) = a / (s + κ)          (a = κ by default)
```

which is regular at `s → 0` (unlike a `1/s` Biot–Savart-type singularity) and
recovers the ordinary `1/ρ` wire field far from the source. `cmh/kernel.py`
defines this analytical kernel and its derivative for the CMH field library.
The fitting code also implements learned radial kernels. The second term above
is the divergence-free correction. Dropping it gives the original CMH field
used in earlier work.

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

The field library lives in `cmh/`, the CMH-ML application in `cmh-ml/`, and
the source for both fitting workflows in `fitting/`.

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

fitting/
  CMH-ML/de-occamisation/          CMH-ML fit stages and benchmark plotting
  CMHAE-ML/                        all-electron wire calibration, refit and plotting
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

## Fitting CMH-ML and CMHAE-ML

The [CMH-ML fitting code](fitting/CMH-ML/de-occamisation) includes the
[gradient fit](fitting/CMH-ML/de-occamisation/ml/train_grad.py),
[Level-2 KernelNet trainer](fitting/CMH-ML/de-occamisation/ml/train_kernel_net.py),
and [functional fits](fitting/CMH-ML/de-occamisation/ml/train_functional.py).
[CMHAE-ML](fitting/CMHAE-ML) uses the same Level-2 trainer with an all-electron
copper wire grid from the [grid generator](fitting/CMHAE-ML/validation/al_wire/wire_k1k2_grid_allelectron.py).
Its launcher also provides an effective-charge control (`base`) and an
all-electron sensitivity run with the preprint's wire reference cost (`aefix`).

With the reference inputs in place, run the Level-2 fits from the repository
root in a CUDA-enabled PyTorch environment.

```bash
python3 fitting/CMH-ML/de-occamisation/ml/train_kernel_net.py --mode joint --anchor joint --steps 2000
bash fitting/CMHAE-ML/run_l2.sh ae joint
```

The fitting tree contains source code. The NMR and susceptibility reference
tables and wire grids are separate inputs. The
[benchmark plotting script](fitting/CMHAE-ML/plot_benchmarks.py) reads the
saved fit summaries.

## Why CMHAE-ML was developed

The effective-charge lattice calculation predicted that an aluminium wire
would produce about **28% less far-field magnetic field per ampere** than an
otherwise matched copper wire. That material dependence motivated CMHAE-ML.
It represents each ion site as a nucleus and its core electrons, with
co-located self-interactions excluded, and recalibrates the kernel against
the copper wire and molecular benchmarks.

### Benchmark comparison

| Metric | CMH-ML preprint | CMH-ML refit (`base`) | CMHAE-ML (`ae`) |
| --- | ---: | ---: | ---: |
| Copper wire RMS on the all-electron grid | 43.49% | 37.45% | **3.96%** |
| Fitted benzene susceptibility residual | +18.63σ | +9.91σ | **+0.29σ** |
| Held-out C₆F₆ susceptibility residual | +8.71σ | +7.30σ | **−5.37σ** |

CMHAE-ML improves the copper calibration on the same all-electron grid and
brings the fitted benzene susceptibility within 0.3σ. All three fits reproduce
the fitted benzene NMR shifts to reporting precision. The C₆F₆ error improves
in magnitude and remains above 5σ. The preprint achieved 0.60% wire RMS on its
effective-charge grid. Its objective also included plasma, so the comparison
above uses individual observables.

![NMR shift residuals, susceptibility errors, and copper wire RMS for the preprint and refits](docs/figures/cmhae-ml/benchmark_comparison_preprint_vs_refits.png)

### Aluminium wire prediction

Using the copper-calibrated CMHAE-ML parameters (`k1 = 12.8054 pm`,
`k2 = 7.7011 pm`) for both metals gives these far-field predictions at equal
current and matched wire geometry.

| Wire | Field relative to its Biot–Savart reference |
| --- | ---: |
| Copper | 1.0056 |
| Aluminium | 1.0226 |

CMHAE-ML therefore predicts **about 1.7% more far-field magnetic field per
ampere for aluminium than for copper**. This is an out-of-fit prediction of
the infinite-wire lattice model calibrated on copper and molecular data.

The direct current-normalized profiles give **2.007 T/A for copper** and
**2.041 T/A for aluminium** at 100 nm from the wire axis. Over the farthest
20 samples (273–301 nm), the mean aluminium-to-copper field ratio is 1.01687.

![CMHAE-ML copper and aluminium field magnitudes per ampere and the percentage difference at equal current](docs/figures/cmhae-ml/cmhae_ml_cu_al_equal_current.png)

Generate the [preprint and all-electron wire profiles](fitting/CMHAE-ML/plot_wire_field_allelectron.py)
directly from the parameter values.

```bash
python3 fitting/CMHAE-ML/plot_wire_field_allelectron.py \
  --base 2.700431867,2.683122578 --ae 12.805387747,7.701076871
```

## Published papers

- Sherif Abdulkader Tawfik and Salvy P. Russo, *Magnetic fields from
  microscopic sources: a new quantum-based discrete interaction approach*,
  Physical Chemistry Chemical Physics (PCCP), DOI:
  [10.1039/d6cp01344a](https://doi.org/10.1039/d6cp01344a) — introduces the
  CMH framework implemented in this repository.

Everything else in the codebase (the GPU pipeline, the molecular/DFT
verification scripts, and the relativistic extension) supports work still in
preprint/manuscript form; this list will grow as those are published.
