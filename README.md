# CMH: the current-magnetisation hypothesis

CMH is an alternative to Biot–Savart/Maxwell–Lorentz magnetic induction. Instead of
building the field from a current density, it builds it from pairwise,
relative-motion correlations between charges, smoothed by a finite-range radial
kernel. This repository is the public code release: the CMH field library, the
tools used to test it against Biot–Savart and DFT/TDDFT references, a
Lorentz-covariant extension, and the legacy pipeline behind the earliest CMH
preprint.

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
  `cmh_v2_divergence-free_new-kernel/cdft/cmh_reciprocal_source.py` fixes this
  for molecular calculations by applying CMH's own source rule symmetrically to
  the ionic background (a "reciprocal ion source"), without changing `b(s)`
  itself.
- **Lorentz covariance.** `relativistic/` extends CMH to retarded worldline
  events, so the field a source produces depends on where/when that source
  *was*, not where it is "now" — the standard requirement for a relativistic
  field theory. It also derives the non-relativistic equation of motion under
  CMH ("Eq. 50": `m r̈_i = f_i,ext + e ṙ_i × B_CMH(r_i)`).

## Code

```
cmh/                              canonical CMH kernel + CPU field evaluation
  kernel.py                         b(s), b'(s) — single source of truth
  constants.py                      shared physical/model constants
  b_cmh.py, b_soi.py                divergence-free / original field at a point
  b_soi_parallel.py                 multiprocessing field-map evaluation
  biot_savart.py                    reference Biot–Savart field, for comparison

cmh_v2_divergence-free_new-kernel/  GPU pipeline + CMH-vs-DFT verification
  GSOI.py, GSOI_gpu.py              CPU / torch-accelerated batched field +
                                     lookup-table generation over (κ, a) sweeps
  biot_savart.py                    local Biot–Savart reference for this pipeline
  cdft/                              molecular current-DFT-style CMH analysis
    cmh_molecular_observables.py       near-field CMH-vs-BS suppression, NICS,
                                        bond asymmetry for π-current ring models
    cmh_nonplanar.py                   CMH-vs-BS discrimination for non-planar/
                                        twisted geometries (same current path,
                                        different ionic arrangement)
    cmh_polycyclic.py                  benzene → naphthalene → azulene →
                                        corannulene → annulene-18 aromatic set
    cmh_nv_prediction.py               field values/ratios at NV-center-scale
                                        stand-off distances
    cmh_reciprocal_source.py           the reciprocal-ion-source self-energy fix
    verify_reciprocal_source.py,
    generate_v4_results.py, tests/     verification scripts and pytest suite
  dft/                               Gaussian16 + Octopus TDDFT integration
    extract_g16_to_octopus_xyz.py      optimized-geometry → Octopus structure.xyz
    generate_cmh_qsub_scripts*.py      batch job generation for CMH evaluation
    cmh_octopus.py                     CMH field from an Octopus TDDFT run
    compute_topology_table.py,
    analyze_cmh_bs_ratio.py,
    verify_bs_brute_force.py,
    plot_cmh_cross_section.py          CMH-vs-BS cross-section comparison/plots

relativistic/                      Lorentz-covariant CMH (retarded worldlines)
  cmh_retarded.py                    retarded 4-potential/field, Lorentz utilities
  dynamics.py                       Eq. 50 demonstrations (force map, deflection
                                     scan, angular-momentum evolution)
  test_eq50.py                      pytest regression tests for Eq. 50 behaviour
  figures/                          worldline spacetime-diagram figure script

legacy_nanowire_biotsavart/        earlier, standalone preprint pipeline
  analysis/                         Biot–Savart post-processing of an MD trajectory
  lammps/                           the LAMMPS input/output it post-processes
```

`results/` trees, precomputed lookup tables (`*.pkl`/`*.pt`), and the
Gaussian16/Octopus job outputs used while developing `cmh_v2_divergence-free_new-kernel`
are not committed here — they are large, regenerable from the scripts above, and
not part of the library itself.

## How to use the library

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
(`cmh_v2_divergence-free_new-kernel/GSOI_gpu.py`, requires `torch` + CUDA).

Run the molecular CMH-vs-Biot–Savart comparisons:

```bash
python3 cmh_v2_divergence-free_new-kernel/cdft/cmh_molecular_observables.py
python3 -m pytest cmh_v2_divergence-free_new-kernel/cdft/tests
```

Run the relativistic extension's checks and demonstrations:

```bash
pip install -r relativistic/requirements.txt
python3 -m pytest relativistic/test_eq50.py
python3 relativistic/dynamics.py               # writes app*.pdf figures
python3 relativistic/figures/make_retarded_worldline_figure.py
```

The DFT/TDDFT integration scripts under `cmh_v2_divergence-free_new-kernel/dft/`
expect a local Gaussian16 and/or Octopus installation and are meant to be run
from a job-submission environment (see `dft/g16_opt_b3lyp/README.md` and
`dft/octopus_10p1_samples/README.md`), not as a standalone pip package.

## Published papers

Preprints and manuscripts developing and testing CMH (all: Sherif Abdulkader
Tawfik, Applied Artificial Intelligence Initiative, Deakin University), roughly
in the order the theory was built up:

- *Ab initio calculation of magnetic field induction of nanowires.*
  https://www.researchsquare.com/article/rs-4140529/v1 — the original preprint;
  its supporting code is `legacy_nanowire_biotsavart/`.
- *Motion of a charged particle in its own field: avoiding the ultraviolet
  divergence.*
- *Resolving the self-energy divergence of the current–magnetisation (CMH)
  field by exact multipole decomposition.*
- *Self-consistent current-field model for molecular ring currents within the
  current-magnetization hypothesis* — introduces the molecular/π-current model
  in `cmh_v2_divergence-free_new-kernel/cdft/`.
- *Prediction of the molecular NMR magnetic shielding tensor via the
  current–magnetisation hypothesis.*
- *Reconstructions of laser-driven molecular magnetic fields: a possible
  approach to probe anomalous magnetic signatures.*
- *Lorentz-covariant extension of the current-magnetisation hypothesis via
  retarded worldline events* — introduces `relativistic/`.
- *Current–magnetisation mapping of self-generated Ørsted fields in warm dense
  and ramp-compressed matter.*
- *Too thin to be true: a boundedness test for a replacement induction law near
  current-sheet collapse* — the Harris-sheet boundedness analysis motivating
  the discussion of `κ` above.
- *Apparatus artefacts and unresolved controls in convection-current magnetism
  experiments.*
- *An alternative account of the beam current transformer in the current
  magnetisation hypothesis (CMH) framework.*
- *Does a vacuum electron beam have a magnetic field? A falsification attempt
  driven by large-language-model reasoning*, and the companion methods paper,
  *Iterative LLM critique as a tool for designing discriminating experiments:
  a case study in foundational electrodynamics.*

Most of the above are drafts/preprints rather than final published versions;
check with the author for current status and venue before citing.
