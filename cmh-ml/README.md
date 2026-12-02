# CMH-ML

Code and data for *From physics-informed machine learning to de-Occamising physics: the case of the
current–magnetisation hypothesis* (PCCP).

CMH-ML computes the magnetic field of moving charges under the current–magnetisation hypothesis (CMH)
and puts it next to the Biot–Savart (BS) field of the same currents. It covers four systems:
**plasmas, wires, graphene nanoribbons and molecules**. You can use any of the paper's four kernels:

| kernel   | what it is                                                                |
|----------|---------------------------------------------------------------------------|
| `CMH-ML` | b = κ/(s+κ), with κ = 1.436 pm fitted to the 30 nm Cu wire                |
| `L1`     | k₁(s+λk₂)/(s+k₂)², fitted to the wire and the benzene NMR shifts          |
| `L2`     | L1 times a learned interior factor; same fit (the paper's main kernel)    |
| `L2'`    | learned factor fitted to the wire and the plasma only                     |

Wherever CMH departs from BS, the departure is a prediction of the theory, not a numerical error.

## Install

```bash
pip install -r requirements.txt      # numpy, scipy, matplotlib, pandas, torch, streamlit
```

Everything runs on a CPU. A GPU only helps the wide-ribbon scan.

## Graphical interface

```bash
streamlit run app.py
```

Each system has its own tab (plasma, wire, ribbon, molecule), plus a tab for the kernels themselves.
Select one or more kernels in the sidebar and set the parameters. Each tab plots the CMH and BS fields
and lists their values in a table.

## Python

```python
import cmhml

k = cmhml.load_kernel("L2")

# Thermal Weibel plasma (n_e in m^-3, temperatures in eV): saturated field of the fastest mode
cmhml.weibel_field(1e24, 150, 80, k)            # {'B_CMH_T': 0.332, 'B_BS_T': 0.329, ...}

# Infinite Cu wire, half-width R lattice columns (0.15 nm each): B_z(x) across the surface
w = cmhml.wire_profile(k, R=30)                 # w['x_nm'], w['Bz_CMH_T'], w['Bz_BS_T']

# Armchair graphene nanoribbon (n_rows = 7 is 0.74 nm wide) carrying 1 uA
r = cmhml.ribbon_field(k, n_rows=7, n_img=200)  # r['far_Bx_CMH_uT'] / r['far_Bx_BS_uT'] -> 1.35

# Benzene ring current in B0 = 10 T: induced field at any points (angstrom)
cmhml.benzene_field(k, [[0, 0, 0], [0, 0, 1.0]])
cmhml.benzene_axis(k)                           # B_z and shielding along the ring axis
cmhml.benzene_map(k, plane="xz")                # field map through the axis
```

## Reproduce the paper's figures

```bash
python paper/reproduce_figures.py               # redraw all figures into images/ from data/ (about a minute)
python paper/reproduce_figures.py --compute     # recompute data/results/ first (CPU; the ribbon takes hours)
python model/gnr_width.py --rows 7 19 43 82 124 163 250 325 --device cuda   # ribbon-width scan (ESI)
python model/gnr_width.py --selftest            # check the ribbon code against the stored 7-AGNR result
```

| figure                        | script                         |
|-------------------------------|--------------------------------|
| `fig_production_wires`        | `make_production_figures.py`   |
| `fig_cmhml_molecule`          | `plot_molecule_l2.py`          |
| `fig_cmhml_stages`            | `plot_stage_scorecard.py`      |
| `fig_cmhml_heatmap`           | `plot_field_maps.py`           |
| `fig_cmhml_consequences`      | `plot_l2_consequences.py`      |
| `fig_gnr_wire`                | `plot_gnr_wire.py`             |
| `fig_gnr_width_L2_vs_BS` (ESI) | `plot_gnr_width_L2_vs_BS.py`  |
| `fig_cmhml_plasma_heatmap` (ESI) | `plot_plasma_heatmap.py`    |

## Layout

```
cmhml/        user API: kernels, plasma, wire, ribbon, molecule
app.py        graphical interface (streamlit)
model/        the CMH model: k rule, correlation potentials, field (correlation*.py, cmh2_molecular.py),
              Cu wire lattice, benzene model, molecular assemblies, graphene ribbon, Weibel plasma,
              learned kernel (kernel_net.py)
paper/        compute and figure scripts of the paper
data/kernels/ fitted kernels L1, L2, L2' (weights + fit record)
data/results/ stored results read by the figure scripts
data/gnr_width/ ribbon-width scan, one file per width
images/       figures written by paper/
```

The kernels were fitted to the Cu wire and to the benzene NMR shifts. The NMR shifts come from
response tables that are too large to ship here. `data/kernels/*.json` stores the full fit record
of each kernel: targets, final values and held-out channels.
