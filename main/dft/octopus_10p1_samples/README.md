# Octopus 10.1 Sample Inputs for Current-Density TDDFT

This folder provides several sample molecular/nanostructure setups to generate
`current-*.xsf`, `density-*.xsf`, and `v0-*.xsf` using external excitation.

## Included systems
- `01_long_chain_polyene_C12H14`
- `02_benzene_C6H6`
- `03_naphthalene_C10H8`
- `04_coronene_C24H12` (nanographene-like flake)
- `05_fullerene_C20`

Each system contains:
- `structure.xyz`
- `inp_gs` : ground-state run
- `inp_td` : time-dependent run with external field pulse

## Basic workflow (per system)
1. Ground state:
   - `copy inp_gs inp`
   - `octopus`
2. Time propagation (reuse GS restart data):
   - `copy inp_td inp`
   - `octopus`

## Notes
- Outputs are configured as `OutputFormat = xcrysden` for XSF files.
- `potential` in `%Output` writes local ionic potential as `v0-*` (and other potential parts).
- TD outputs are written every `OutputInterval` steps to `td.Y` subdirectories.
- If you need lighter runs first, increase `Spacing` and/or reduce `TDPropagationTime`.
