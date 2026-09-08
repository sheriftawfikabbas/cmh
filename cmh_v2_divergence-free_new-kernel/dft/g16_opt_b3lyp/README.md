# Gaussian B3LYP Optimization Inputs

Each molecule folder contains `opt_b3lyp.gjf` using a standardized large basis:
`B3LYP/def2TZVP`.

Run example (inside a molecule folder):
`g16 < opt_b3lyp.gjf > opt.log`

Then export optimized geometry into Octopus `structure.xyz` with:
`python cmh_divergence-free_v1/dft/extract_g16_to_octopus_xyz.py --mapping_csv cmh_divergence-free_v1/dft/g16_octopus_molecule_map.csv`
