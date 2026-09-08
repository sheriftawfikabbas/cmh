#!/usr/bin/env python3
"""
Plot 2D cross-sections of Bx, By, Bz from CMH or Biot-Savart NPZ outputs.

Expected NPZ keys:
- r_m: (N,3) grid point positions in meters
- B_CMH_step_<id> or B_BS_step_<id>: (N,3) vector field for each time step

This version supports stronger visual smoothing by:
1. extracting a 2D plane
2. resampling it onto a denser grid
3. applying Gaussian smoothing to the resampled values
4. plotting with contourf rather than cell-based heatmaps
"""

import argparse
import os
import re
from typing import List, Optional, Tuple

import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import RegularGridInterpolator, RectBivariateSpline
from scipy.ndimage import gaussian_filter

# ── Molecular ball-and-stick helpers ─────────────────────────────────────────

_CPK_COLORS = {
    "H": "#ffffff", "C": "#333333", "N": "#3355cc", "O": "#cc2222",
    "F": "#33cc55", "Cl": "#33cc55", "Br": "#882222", "S": "#ccaa22",
    "P": "#ff8800", "Si": "#bb8855", "I": "#993388",
}
_CPK_EDGE = {"H": "#444444"}

# Covalent radii in Ångström, used for bond detection
_COVALENT_RADII_ANG = {
    "H": 0.31, "C": 0.77, "N": 0.75, "O": 0.73, "F": 0.71,
    "Cl": 0.99, "Br": 1.14, "S": 1.02, "P": 1.06, "Si": 1.11,
}
_DEFAULT_COVAL_RADIUS_ANG = 0.80

# Scatter marker sizes (pts²) tuned for default figsize=(15, 4.8)
_SCATTER_SIZES = {
    "H": 30, "C": 120, "N": 105, "O": 100, "F": 80,
    "Cl": 130, "Br": 150, "S": 140, "P": 135, "Si": 125,
}
_DEFAULT_SCATTER_SIZE = 110


def parse_xyz(path: str) -> Tuple[List[str], np.ndarray]:
    """Parse an XYZ file; return (element_list, coords_in_Angstrom)."""
    with open(path) as fh:
        lines = fh.readlines()
    n_atoms = int(lines[0].strip())
    elements, coords = [], []
    for line in lines[2: 2 + n_atoms]:
        parts = line.split()
        elements.append(parts[0])
        coords.append([float(parts[1]), float(parts[2]), float(parts[3])])
    return elements, np.array(coords)


def _bond_cutoff_ang(e1: str, e2: str, factor: float = 1.3) -> float:
    r1 = _COVALENT_RADII_ANG.get(e1, _DEFAULT_COVAL_RADIUS_ANG)
    r2 = _COVALENT_RADII_ANG.get(e2, _DEFAULT_COVAL_RADIUS_ANG)
    return (r1 + r2) * factor


def compute_bonds(elements: List[str], coords_ang: np.ndarray) -> List[Tuple[int, int]]:
    """Return index pairs (i, j) for atoms within bonding distance."""
    bonds = []
    n = len(elements)
    for i in range(n):
        for j in range(i + 1, n):
            dist = float(np.linalg.norm(coords_ang[i] - coords_ang[j]))
            if dist < _bond_cutoff_ang(elements[i], elements[j]):
                bonds.append((i, j))
    return bonds


def draw_molecule_2d(
    ax: "plt.Axes",
    elements: List[str],
    coords: np.ndarray,
    bonds: List[Tuple[int, int]],
    axis: str,
    used_plane: float,
    plane_tol: float,
    mol_scale: float,
) -> None:
    """Draw a projected ball-and-stick model on top of a 2D field plot.

    coords and used_plane/plane_tol must all be in the same units as the plot axes.
    plane_tol=0 projects all atoms regardless of depth.
    """
    # (horizontal axis col, vertical axis col, perpendicular col)
    ax_cols = {"x": (1, 2, 0), "y": (0, 2, 1), "z": (0, 1, 2)}
    ih, iv, iperp = ax_cols[axis]

    if plane_tol > 0.0:
        visible = set(np.where(np.abs(coords[:, iperp] - used_plane) <= plane_tol)[0].tolist())
    else:
        visible = set(range(len(elements)))

    if not visible:
        return

    # Bonds first so atom circles render on top
    for i, j in bonds:
        if i in visible and j in visible:
            ax.plot(
                [coords[i, ih], coords[j, ih]],
                [coords[i, iv], coords[j, iv]],
                color="#888888", lw=1.5 * mol_scale,
                solid_capstyle="round", zorder=5,
            )

    for aidx in sorted(visible):
        elem = elements[aidx]
        color = _CPK_COLORS.get(elem, "#aaaaaa")
        edgecolor = _CPK_EDGE.get(elem, "#222222")
        size = _SCATTER_SIZES.get(elem, _DEFAULT_SCATTER_SIZE) * mol_scale
        ax.scatter(
            coords[aidx, ih], coords[aidx, iv],
            s=size, c=color, edgecolors=edgecolor,
            linewidths=0.6, zorder=6,
        )


# 90° rotation about y-axis: (x,y,z) → (z,y,−x); vector transforms the same way.
_Ry90 = np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0]], dtype=float)


def rotate_B3_y90(B3: np.ndarray) -> Optional[np.ndarray]:
    """Return B3 rotated 90° about the y-axis, or None when nx != nz."""
    nx, ny, nz = B3.shape[:3]
    if nx != nz:
        return None
    # Map: B3_rot[a,b,c] = Ry @ B3[nx-1-c, b, a]
    # Achieved by: flip x-axis, then transpose spatial axes (2,1,0)
    B3r = B3[::-1, :, :, :].transpose(2, 1, 0, 3).copy()
    # Rotate vector components: (Bx,By,Bz) → (Bz,By,−Bx)
    return np.stack([B3r[..., 2], B3r[..., 1], -B3r[..., 0]], axis=-1)


def _axis_values(vals: np.ndarray, round_decimals: int) -> np.ndarray:
    return np.unique(np.round(vals, decimals=round_decimals))


def infer_grid(r_m: np.ndarray, round_decimals: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    x_vals = _axis_values(r_m[:, 0], round_decimals)
    y_vals = _axis_values(r_m[:, 1], round_decimals)
    z_vals = _axis_values(r_m[:, 2], round_decimals)
    n = x_vals.size * y_vals.size * z_vals.size
    if n != r_m.shape[0]:
        raise ValueError(
            f"Cannot infer regular grid from r_m: nx*ny*nz={n}, N={r_m.shape[0]}. "
            f"Try a different --round_decimals."
        )
    return x_vals, y_vals, z_vals


def step_keys(npz: np.lib.npyio.NpzFile, field_prefix: str) -> List[str]:
    keys = [k for k in npz.files if k.startswith(field_prefix)]
    keys.sort(key=lambda k: int(re.search(r"(\d+)$", k).group(1)) if re.search(r"(\d+)$", k) else k)
    return keys


def detect_field_prefix(npz: np.lib.npyio.NpzFile, mode: str) -> str:
    if mode == "cmh":
        return "B_CMH_step_"
    if mode == "biot":
        return "B_BS_step_"
    has_cmh = any(k.startswith("B_CMH_step_") for k in npz.files)
    has_bs = any(k.startswith("B_BS_step_") for k in npz.files)
    if has_cmh and has_bs:
        return "B_CMH_step_"
    if has_cmh:
        return "B_CMH_step_"
    if has_bs:
        return "B_BS_step_"
    raise KeyError("No B_CMH_step_* or B_BS_step_* keys found in NPZ.")


def pick_plane_index(axis_vals: np.ndarray, plane_value: float = None) -> Tuple[int, float]:
    n = axis_vals.size
    if n == 0:
        raise ValueError("Empty axis values.")
    if plane_value is None:
        idx = n // 2
        return idx, float(axis_vals[idx])
    idx = int(np.argmin(np.abs(axis_vals - plane_value)))
    return idx, float(axis_vals[idx])


def indicative_plane_indices(axis_vals: np.ndarray, count: int) -> List[Tuple[int, float]]:
    n = axis_vals.size
    if n == 0:
        raise ValueError("Empty axis values.")
    if count <= 1:
        idx = n // 2
        return [(idx, float(axis_vals[idx]))]

    count = min(count, n)
    quantiles = np.linspace(0.1, 0.9, count)
    indices = [int(round(q * (n - 1))) for q in quantiles]

    # Very small grids can collapse nearby quantiles onto the same index.
    if len(set(indices)) < count:
        indices = [int(round(i)) for i in np.linspace(0, n - 1, count)]

    unique_indices = []
    for idx in indices:
        idx = max(0, min(n - 1, idx))
        if idx not in unique_indices:
            unique_indices.append(idx)

    return [(idx, float(axis_vals[idx])) for idx in unique_indices]


def build_plane_specs(
    axis_vals: np.ndarray,
    axis: str,
    plane_value: Optional[float],
    plane_values: Optional[List[float]],
    observation_points: int,
    display_offset: float = 0.0,
) -> List[Tuple[int, float]]:
    if plane_value is not None and plane_values is not None:
        raise ValueError("Use either --plane_value or --plane_values, not both.")
    if plane_values is not None:
        if not plane_values:
            raise ValueError("--plane_values requires at least one value.")
        raw_plane_values = [value + display_offset for value in plane_values]
        specs = [pick_plane_index(axis_vals, value) for value in raw_plane_values]
        requested = ", ".join(f"{value:.6e}" for value in plane_values)
        used = ", ".join(f"{axis}={value - display_offset:.6e} m (idx {idx})" for idx, value in specs)
        print(f"[INFO] Requested {axis}-planes [{requested}]; using nearest grid planes: {used}.")
        return specs
    if plane_value is not None:
        idx, used_plane = pick_plane_index(axis_vals, plane_value + display_offset)
        print(
            f"[INFO] Requested plane {axis}={plane_value:.6e} m; "
            f"using nearest grid plane {used_plane - display_offset:.6e} m (index {idx})."
        )
        return [(idx, used_plane)]

    specs = indicative_plane_indices(axis_vals, observation_points)
    used = ", ".join(f"{axis}={value - display_offset:.6e} m (idx {idx})" for idx, value in specs)
    print(f"[INFO] --plane_value not set. Using indicative observation planes: {used}.")
    return specs


def extract_plane(
    B3: np.ndarray, x_vals: np.ndarray, y_vals: np.ndarray, z_vals: np.ndarray, axis: str, idx: int, comp: int
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, str, str]:
    if axis == "z":
        plane = B3[:, :, idx, comp]
        return x_vals, y_vals, plane, "x rel. yz plane (Å)", "y (Å)"
    if axis == "y":
        plane = B3[:, idx, :, comp]
        return x_vals, z_vals, plane, "x rel. yz plane (Å)", "z (Å)"
    plane = B3[idx, :, :, comp]
    return y_vals, z_vals, plane, "y (Å)", "z (Å)"


def _resample_plane(
    axis0: np.ndarray,
    axis1: np.ndarray,
    plane: np.ndarray,
    upsample: int,
    method: str,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    n0 = max(len(axis0), (len(axis0) - 1) * max(1, upsample) + 1)
    n1 = max(len(axis1), (len(axis1) - 1) * max(1, upsample) + 1)
    fine0 = np.linspace(axis0.min(), axis0.max(), n0)
    fine1 = np.linspace(axis1.min(), axis1.max(), n1)

    if method == "cubic" and len(axis0) >= 4 and len(axis1) >= 4:
        spline = RectBivariateSpline(axis0, axis1, plane, kx=3, ky=3)
        fine_plane = spline(fine0, fine1)
    else:
        interp_method = "nearest" if method == "nearest" else "linear"
        interp = RegularGridInterpolator(
            (axis0, axis1), plane, method=interp_method, bounds_error=False, fill_value=None
        )
        F0, F1 = np.meshgrid(fine0, fine1, indexing="ij")
        pts = np.column_stack([F0.ravel(), F1.ravel()])
        fine_plane = interp(pts).reshape(F0.shape)

    return fine0, fine1, fine_plane


def smooth_plane(
    axis0: np.ndarray,
    axis1: np.ndarray,
    plane: np.ndarray,
    upsample: int,
    smooth_sigma: float,
    method: str,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    fine0, fine1, fine_plane = _resample_plane(axis0, axis1, plane, upsample, method)

    if smooth_sigma > 0:
        fine_plane = gaussian_filter(fine_plane, sigma=smooth_sigma, mode="nearest")

    return fine0, fine1, fine_plane


def crop_plane(
    fine0: np.ndarray,
    fine1: np.ndarray,
    fine_plane: np.ndarray,
    lim0,
    lim1,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Slice the upsampled arrays to [lim0, lim1] before plotting so contourf
    never draws fill outside the crop region (avoids sharp rectangular edges)."""
    if lim0 is not None:
        mask0 = (fine0 >= lim0[0]) & (fine0 <= lim0[1])
        fine0 = fine0[mask0]
        fine_plane = fine_plane[mask0, :]
    if lim1 is not None:
        mask1 = (fine1 >= lim1[0]) & (fine1 <= lim1[1])
        fine1 = fine1[mask1]
        fine_plane = fine_plane[:, mask1]
    return fine0, fine1, fine_plane


def normalize_x_for_display(coords_m: np.ndarray, x_origin_m: float) -> np.ndarray:
    coords = coords_m.copy()
    coords[..., 0] -= x_origin_m
    return coords


def display_plane_value(axis: str, used_plane_m: float, x_origin_m: float) -> float:
    if axis == "x":
        return used_plane_m - x_origin_m
    return used_plane_m


def main() -> None:
    ap = argparse.ArgumentParser(description="Plot CMH/Biot-Savart B-field cross sections (Bx, By, Bz) from NPZ.")
    ap.add_argument("--npz", required=True, help="Path to NPZ produced by cmh_octopus.py")
    ap.add_argument(
        "--field",
        choices=["auto", "cmh", "biot"],
        default="auto",
        help="Field family to plot: auto-detect, CMH (B_CMH_step_*), or Biot-Savart (B_BS_step_*).",
    )
    ap.add_argument("--step", default="all", help="Step id (e.g. 0000020) or 'all' (default).")
    ap.add_argument("--axis", choices=["x", "y", "z"], default="z", help="Slicing axis.")
    ap.add_argument(
        "--plane_value",
        type=float,
        default=None,
        help="Plane constant value (in meters) for the selected axis. Uses nearest grid plane.",
    )
    ap.add_argument(
        "--plane_values",
        type=float,
        nargs="+",
        default=None,
        help=(
            "Multiple plane constant values (in meters) for the selected axis. "
            "Each value uses the nearest grid plane."
        ),
    )
    ap.add_argument(
        "--observation_points",
        type=int,
        default=5,
        help=(
            "Number of indicative observation planes to plot when neither --plane_value "
            "nor --plane_values is set. Planes are chosen inside the grid span."
        ),
    )
    ap.add_argument(
        "--round_decimals",
        type=int,
        default=12,
        help="Rounding decimals used to infer grid axes from r_m.",
    )
    ap.add_argument("--cmap", default="RdBu_r", help="Matplotlib colormap.")
    ap.add_argument("--out_dir", default="cmh_cross_sections", help="Output directory for PNG files.")
    ap.add_argument(
        "--interp",
        choices=["nearest", "linear", "cubic"],
        default="cubic",
        help="Resampling method used before smoothing.",
    )
    ap.add_argument(
        "--upsample",
        type=int,
        default=30,
        help="Resampling factor per grid interval before plotting. Larger gives smoother contours.",
    )
    ap.add_argument(
        "--smooth_sigma",
        type=float,
        default=10.0,
        help="Gaussian smoothing sigma on the upsampled 2D slice grid.",
    )
    ap.add_argument(
        "--smooth_sigma_3d",
        type=float,
        default=0.0,
        help=(
            "Gaussian smoothing sigma applied to the full 3D B field (in original grid units) "
            "before slicing. Smooths in all three directions so banding from discrete atom "
            "z-positions is removed. Typical range: 1.5-3.0 grid cells."
        ),
    )
    ap.add_argument(
        "--levels",
        type=int,
        default=200,
        help="Number of contour levels.",
    )
    ap.add_argument("--dpi", type=int, default=300, help="Saved figure DPI.")
    ap.add_argument(
        "--xyz",
        default=None,
        help="Path to XYZ geometry file. When provided, a ball-and-stick model is drawn on each panel.",
    )
    ap.add_argument(
        "--mol_plane_tol",
        type=float,
        default=0.0,
        help=(
            "Show only atoms within this distance (m) of the slice plane. "
            "0 (default) projects all atoms regardless of depth."
        ),
    )
    ap.add_argument(
        "--mol_scale",
        type=float,
        default=1.0,
        help="Scale factor for atom marker size and bond line width (default 1.0).",
    )
    ap.add_argument(
        "--vmax_pct",
        type=float,
        default=100.0,
        help=(
            "Set colour scale to this percentile of |B| values in the slice (e.g. 95). "
            "Useful when near-ion spikes dominate the absolute max and wash out smooth features."
        ),
    )
    ap.add_argument(
        "--vmax_shared",
        action="store_true",
        help=(
            "Use one shared colour scale across Bx, By, Bz (set by the largest component). "
            "Suppresses noise in weak components that would otherwise fill the colour range."
        ),
    )
    ap.add_argument(
        "--lim0",
        type=float,
        nargs=2,
        default=None,
        metavar=("LO", "HI"),
        help="Crop limits (m) for the horizontal in-plane axis (first axis in plot).",
    )
    ap.add_argument(
        "--lim1",
        type=float,
        nargs=2,
        default=None,
        metavar=("LO", "HI"),
        help="Crop limits (m) for the vertical in-plane axis (second axis in plot).",
    )
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)

    with np.load(args.npz) as data:
        if "r_m" not in data:
            raise KeyError("NPZ missing required key: r_m")
        r_m = np.asarray(data["r_m"], dtype=float)
        x_vals, y_vals, z_vals = infer_grid(r_m, args.round_decimals)
        nx, ny, nz = x_vals.size, y_vals.size, z_vals.size

        # Grid center in meters — molecule XYZ (origin-centred) is shifted here.
        # x is displayed relative to this centre, so the central yz plane is x=0.
        grid_center_m = (r_m.max(axis=0) + r_m.min(axis=0)) / 2.0
        x_origin_m = float(grid_center_m[0])

        field_prefix = detect_field_prefix(data, args.field)
        keys = step_keys(data, field_prefix)
        if not keys:
            raise KeyError(f"No {field_prefix}* keys found in NPZ.")
        if args.step != "all":
            sel = f"{field_prefix}{args.step}"
            if sel not in data:
                raise KeyError(f"Step key not found: {sel}")
            keys = [sel]

        # Load molecule geometry if requested
        mol_elements: Optional[List[str]] = None
        mol_coords_m: Optional[np.ndarray] = None
        mol_bonds: List[Tuple[int, int]] = []
        if args.xyz:
            mol_elements, mol_coords_ang = parse_xyz(args.xyz)
            mol_bonds = compute_bonds(mol_elements, mol_coords_ang)
            # Convert Å → m and shift to the NPZ grid coordinate origin
            mol_coords_m = mol_coords_ang * 1e-10 + grid_center_m
            print(f"[INFO] Loaded {len(mol_elements)} atoms and {len(mol_bonds)} bonds from {args.xyz}")

        axis_vals = {"x": x_vals, "y": y_vals, "z": z_vals}[args.axis]
        plane_display_offset = x_origin_m if args.axis == "x" else 0.0
        plane_specs = build_plane_specs(
            axis_vals,
            args.axis,
            args.plane_value,
            args.plane_values,
            args.observation_points,
            plane_display_offset,
        )

        for key in keys:
            B = np.asarray(data[key], dtype=float)
            if B.shape != (r_m.shape[0], 3):
                raise ValueError(f"{key} has shape {B.shape}; expected {(r_m.shape[0], 3)}")
            B3 = B.reshape((nx, ny, nz, 3), order="F")

            if args.smooth_sigma_3d > 0:
                for comp in range(3):
                    B3[..., comp] = gaussian_filter(
                        B3[..., comp], sigma=args.smooth_sigma_3d, mode="nearest"
                    )

            # Rotated variant (90° about y): (x,y,z)→(z,y,−x); None when nx≠nz.
            B3_rot = rotate_B3_y90(B3)
            mol_coords_rot = None
            if mol_coords_m is not None and B3_rot is not None:
                centered = mol_coords_m - grid_center_m
                mol_coords_rot = centered @ _Ry90.T + grid_center_m

            sid = key.replace(field_prefix, "")
            tag = "CMH" if field_prefix == "B_CMH_step_" else "BS"
            crop_label = "_crop" if (args.lim0 or args.lim1) else ""

            variants: List[Tuple] = [(B3, mol_coords_m, "")]
            if B3_rot is not None:
                variants.append((B3_rot, mol_coords_rot, "_rot90y"))

            for B3v, mol_coords_v, rot_suffix in variants:
                for idx, used_plane in plane_specs:
                    fig, axs = plt.subplots(1, 3, figsize=(15, 4.8), constrained_layout=True)

                    # Pre-compute smoothed planes and per-component vmaxes
                    planes = []
                    vmaxes = []
                    for comp in range(3):
                        axis0, axis1, Z2, xlabel, ylabel = extract_plane(
                            B3v, x_vals, y_vals, z_vals, args.axis, idx, comp
                        )
                        fine0, fine1, fineZ = smooth_plane(
                            axis0, axis1, Z2, args.upsample, args.smooth_sigma, args.interp
                        )
                        fine0, fine1, fineZ = crop_plane(fine0, fine1, fineZ, args.lim0, args.lim1)
                        planes.append((fine0, fine1, fineZ, xlabel, ylabel))
                        if args.vmax_pct < 100.0:
                            v = float(np.nanpercentile(np.abs(fineZ), args.vmax_pct))
                        else:
                            v = float(np.nanmax(np.abs(fineZ)))
                        vmaxes.append(v if (np.isfinite(v) and v > 0) else 1.0)

                    if args.vmax_shared:
                        shared = max(vmaxes)
                        vmaxes = [shared] * 3

                    # Convert plane coordinate to Å for axis labels and title.
                    # x-slices are reported relative to the central yz plane.
                    plane_ang = display_plane_value(args.axis, used_plane, x_origin_m) * 1e10
                    mol_tol_ang = args.mol_plane_tol * 1e10

                    for comp, comp_name in enumerate(("Bx", "By", "Bz")):
                        fine0, fine1, fineZ, xlabel, ylabel = planes[comp]
                        vmax = vmaxes[comp]

                        fine0_plot = fine0 - x_origin_m if xlabel.startswith("x rel.") else fine0
                        fine1_plot = fine1 - x_origin_m if ylabel.startswith("x rel.") else fine1

                        # Axes in Å, with x relative to the central yz plane.
                        Xf, Yf = np.meshgrid(fine0_plot * 1e10, fine1_plot * 1e10, indexing="ij")
                        levels = np.linspace(-vmax, vmax, args.levels)

                        cf = axs[comp].contourf(
                            Xf, Yf, fineZ,
                            levels=levels, cmap=args.cmap, extend="both",
                        )
                        axs[comp].set_title(comp_name)
                        axs[comp].set_xlabel(xlabel)
                        axs[comp].set_ylabel(ylabel)
                        fig.colorbar(cf, ax=axs[comp], shrink=0.9)

                        if mol_coords_v is not None:
                            mol_coords_plot = normalize_x_for_display(mol_coords_v, x_origin_m)
                            draw_molecule_2d(
                                axs[comp], mol_elements,
                                mol_coords_plot * 1e10,  # Å, with x relative to yz plane
                                mol_bonds, args.axis,
                                plane_ang, mol_tol_ang, args.mol_scale,
                            )

                    title = f"x = {abs(plane_ang):.0f} Å" if args.axis == "x" else f"{args.axis} = {abs(plane_ang):.3f} Å"
                    # if rot_suffix:
                    #     title += " (rot 90° y)"
                    fig.suptitle(title)
                    out_png = os.path.join(
                        args.out_dir,
                        f"{tag}_{sid}_{args.axis}{plane_ang:.3f}A_BxByBz{crop_label}{rot_suffix}.png",
                    )
                    fig.savefig(out_png, dpi=args.dpi)
                    plt.close(fig)
                    print(f"[OK] Wrote {out_png}")


if __name__ == "__main__":
    main()
