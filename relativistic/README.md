# Relativistic CMH

Reference code for the Lorentz-covariant current-magnetisation hypothesis
(CMH) calculations.

This folder is intended to be distributed under `relativistic/` in the
`sheriftawfikabbas/cmh` repository. It contains only the reusable code,
tests, and figure-generation scripts; paper drafts and LaTeX build products
remain outside this distribution folder.

## Contents

- `cmh_retarded.py` - retarded-worldline CMH field implementation, Lorentz
  utilities, and validation examples.
- `dynamics.py` - numerical demonstrations for the non-relativistic
  Eq. 50 equation of motion.
- `test_eq50.py` - pytest-compatible regression tests for Eq. 50 behavior.
- `figures/make_retarded_worldline_figure.py` - source script for the
  retarded-worldline spacetime figure.
- `requirements.txt` - minimal Python dependencies.

## Setup

From the repository root:

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r relativistic/requirements.txt
```

If the repository already has an active Python environment with NumPy, SciPy,
Matplotlib, and pytest installed, the virtual-environment step is optional.

## Run Checks

```bash
python3 -m pytest relativistic/test_eq50.py
```

The test module can also be run directly:

```bash
python3 relativistic/test_eq50.py
```

## Generate Demonstration Outputs

```bash
python3 relativistic/dynamics.py
python3 relativistic/figures/make_retarded_worldline_figure.py
```

The application script writes `app1_force_map.pdf`,
`app2_deflection_scan.pdf`, and `app3_angular_momentum.pdf` in the current
working directory. The figure script writes `retarded_worldline_events.*`
beside the script in `relativistic/figures/`.
