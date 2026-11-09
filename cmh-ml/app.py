"""CMH-ML field explorer.  Run:  streamlit run app.py

Choose a system and a kernel; each tab shows the CMH field next to the Biot-Savart field.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402

import cmhml  # noqa: E402

BS_COL, CMH_COL = "#292929", "#1b9e77"
KCOL = {"CMH-ML": "#1b9e77", "L1": "#7570b3", "L2": "#d95f02", "L2'": "#e7298a"}

st.set_page_config(page_title="CMH-ML field explorer", layout="wide")
st.title("CMH-ML field explorer")
st.caption("Magnetic field of moving charges from the current-magnetisation hypothesis (CMH), "
           "next to the Biot-Savart (BS) field of the same currents. Departures from BS are predictions of CMH.")

with st.sidebar:
    st.header("Kernel")
    chosen = st.multiselect("Kernels to compare", list(cmhml.KERNELS), default=["L2"])
    for n in chosen:
        st.caption(f"**{n}**: {cmhml.DESCRIPTION[n]}")
    if not chosen:
        st.stop()


@st.cache_resource
def kernel(name):
    return cmhml.load_kernel(name)


def figure():
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    ax.grid(alpha=0.25)
    return fig, ax


tab_p, tab_w, tab_r, tab_m, tab_k = st.tabs(["Plasma", "Wire", "Graphene ribbon", "Molecule", "Kernels"])

# ------------------------------------------------------------------ plasma
with tab_p:
    st.subheader("Thermal Weibel plasma: saturated field of the fastest-growing mode")
    c1, c2, c3 = st.columns(3)
    ne = c1.number_input("electron density n_e (m^-3)", value=1.0e24, format="%.3e", min_value=1e18)
    th = c2.number_input("hot temperature (eV)", value=150.0, min_value=1.0)
    tc = c3.number_input("cold temperature (eV)", value=80.0, min_value=0.5)
    if th <= tc:
        st.error("The thermal Weibel branch needs T_hot > T_cold.")
    else:
        rows = [cmhml.weibel_field(ne, th, tc, kernel(n)) for n in chosen]
        df = pd.DataFrame([{"kernel": r["kernel"], "B_CMH (T)": r["B_CMH_T"], "B_BS (T)": r["B_BS_T"],
                            "B_CMH / B_BS": r["ratio"], "mode wavelength (um)": r["wavelength_um"],
                            "CMH range 1/k (um)": r["cmh_range_um"], "saturation time (ps)": r["t_sat_ps"]}
                           for r in rows])
        st.dataframe(df, hide_index=True, width="stretch")
        with st.expander("Scan the density"):
            dens = np.geomspace(ne / 30, ne * 30, 25)
            fig, ax = figure()
            ax.loglog(dens, [cmhml.weibel_field(d, th, tc, kernel(chosen[0]))["B_BS_T"] for d in dens],
                      color=BS_COL, label="Biot-Savart")
            for n in chosen:
                ax.loglog(dens, [cmhml.weibel_field(d, th, tc, kernel(n))["B_CMH_T"] for d in dens], "--",
                          color=KCOL[n], label=f"CMH, {n}")
            ax.set(xlabel="n_e (m$^{-3}$)", ylabel="saturated B (T)")
            ax.legend()
            st.pyplot(fig)

# ------------------------------------------------------------------ wire
with tab_w:
    st.subheader("Infinite Cu wire: B_z across the surface")
    c1, c2 = st.columns(2)
    R = c1.slider("half-width R (lattice columns of 0.15 nm)", 10, 80, 30, step=5)
    NK = c2.select_slider("k-table points", [128, 256, 512], value=256)
    st.caption(f"Half-width {R * 0.15:.2f} nm. The paper's 30 nm wire is R = 200 (shown below from stored data).")
    if st.button("Compute wire profile", key="wire"):
        with st.spinner("building lattice tables ..."):
            res = [cmhml.wire_profile(kernel(n), R=R, NK=NK) for n in chosen]
        fig, ax = figure()
        h = res[0]["halfwidth_nm"]
        ax.plot(res[0]["x_nm"] / h, res[0]["Bz_BS_T"], color=BS_COL, label="Biot-Savart")
        for r in res:
            ax.plot(r["x_nm"] / h, r["Bz_CMH_T"], "--", color=KCOL[r["kernel"]], label=f"CMH, {r['kernel']}")
        ax.set(xlabel="x / half-width (0 = centre, -1 = surface)", ylabel="B_z (T per electron column)")
        ax.legend()
        st.pyplot(fig)
        st.dataframe(pd.DataFrame([{"kernel": r["kernel"], "amplitude vs BS": r["amplitude_vs_BS"],
                                    "shape correlation with BS": r["correlation_with_BS"]} for r in res]),
                     hide_index=True)
    with st.expander("Paper: 30 nm wire (stored)"):
        p = cmhml.paper_wire_profile()
        s = np.max(np.abs(p["Bz_BS_T"]))
        fig, ax = figure()
        x = p["x_nm"] / p["halfwidth_nm"]
        ax.plot(x, p["Bz_BS_T"] / s, color=BS_COL, label="Biot-Savart")
        ax.plot(x, p["Bz_CMH_T"] / s, "--", color=CMH_COL, label="CMH-ML")
        ax.set(xlim=(-3, 0), xlabel="x / half-width", ylabel="B_z / peak |B_z(BS)|")
        ax.legend()
        st.pyplot(fig)

# ------------------------------------------------------------------ ribbon
with tab_r:
    st.subheader("Armchair graphene nanoribbon carrying 1 uA")
    c1, c2, c3 = st.columns(3)
    rows = c1.selectbox("rows (3p+1 family)", [7, 13, 19, 25, 31, 43], index=0)
    nimg = c2.select_slider("periods each side in the k rule", [50, 100, 200, 400, 600], value=100)
    height = c3.selectbox("height above the ribbon (A)", [1.0, 3.0, 10.0], index=1)
    st.caption("Wider ribbons take longer; the paper's widths up to 39.8 nm were run on a GPU "
               "(python model/gnr_width.py). Stored results for all paper widths are under data/gnr_width/.")
    if st.button("Compute ribbon field", key="ribbon"):
        res = []
        for n in chosen:
            with st.spinner(f"{n}: k rule and potentials ..."):
                res.append(cmhml.ribbon_field(kernel(n), n_rows=rows, n_img=nimg))
        r0 = res[0]
        st.write(f"Width {r0['width_nm']:.2f} nm, gap {r0['gap_eV']:.3f} eV")
        fig, ax = figure()
        x = r0["x_nm"] / (r0["width_nm"] / 2)
        ax.plot(x, r0["Bx_BS_uT"][height], color=BS_COL, label="Biot-Savart")
        for r in res:
            ax.plot(x, r["Bx_CMH_uT"][height], "--", color=KCOL[r["kernel"]], label=f"CMH, {r['kernel']}")
        ax.set(xlabel="x / half-width", ylabel=f"B_x at {height:g} A (uT)")
        ax.legend()
        st.pyplot(fig)
        tbl = []
        for r in res:
            for i, z in enumerate(r["far_nm"]):
                tbl.append({"kernel": r["kernel"], "height (nm)": z, "B_x CMH (uT)": r["far_Bx_CMH_uT"][i],
                            "B_x BS (uT)": r["far_Bx_BS_uT"][i],
                            "CMH / BS": r["far_Bx_CMH_uT"][i] / r["far_Bx_BS_uT"][i]})
        st.dataframe(pd.DataFrame(tbl), hide_index=True)

# ------------------------------------------------------------------ molecule
with tab_m:
    st.subheader("Benzene ring current in an applied field B0 along z")
    c1, c2 = st.columns(2)
    B0 = c1.number_input("B0 (T)", value=10.0, min_value=0.1)
    view = c2.radio("view", ["ring axis", "field map"], horizontal=True)
    if view == "ring axis":
        z = np.geomspace(0.05, 20, 80)
        res = [cmhml.benzene_axis(kernel(n), z, B0) for n in chosen]
        fig, ax = figure()
        ax.loglog(z, np.abs(res[0]["sigma_BS_ppm"]), color=BS_COL, label="Biot-Savart")
        for r in res:
            ax.loglog(z, np.abs(r["sigma_CMH_ppm"]), "--", color=KCOL[r["kernel"]], label=f"CMH, {r['kernel']}")
        ax.set(xlabel="height above ring centre (A)", ylabel="|induced B_z| / B0 (ppm)")
        ax.legend()
        st.pyplot(fig)
        st.dataframe(pd.DataFrame([{"kernel": r["kernel"], "B_z/B0 at centre, CMH (ppm)": -r["sigma_CMH_ppm"][0],
                                    "B_z/B0 at centre, BS (ppm)": -r["sigma_BS_ppm"][0],
                                    "CMH / BS at centre": r["Bz_CMH_T"][0] / r["Bz_BS_T"][0]} for r in res]),
                     hide_index=True)
    else:
        plane = st.radio("plane", ["xz (through the axis)", "xy (ring plane)"], horizontal=True)[:2]
        n = st.slider("grid points per side", 21, 81, 41, step=10)
        cols = st.columns(len(chosen) + 1)
        maps = [cmhml.benzene_map(kernel(k), 6.0, n, plane, B0) for k in chosen]
        lim = np.percentile(np.abs(maps[0]["B_BS_T"][..., 2]), 98) / B0 * 1e6
        for col, (title, B) in zip(cols, [("Biot-Savart", maps[0]["B_BS_T"])] +
                                   [(f"CMH, {m['kernel']}", m["B_CMH_T"]) for m in maps]):
            fig, ax = plt.subplots(figsize=(3.2, 3.0))
            a = maps[0]["axis_A"]
            im = ax.pcolormesh(a, a, (B[..., 2] / B0 * 1e6).T, cmap="RdBu_r", vmin=-lim, vmax=lim, shading="auto")
            ax.set(aspect="equal", title=title, xlabel="x (A)", ylabel=("z" if plane == "xz" else "y") + " (A)")
            fig.colorbar(im, ax=ax, label="B_z / B0 (ppm)", shrink=0.8)
            col.pyplot(fig)

# ------------------------------------------------------------------ kernels
with tab_k:
    st.subheader("Kernels b(s) and field coefficients c(s) = -2b' - s b''/2")
    s = np.geomspace(1e-13, 1e-7, 400)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.6))
    for n in chosen:
        k = kernel(n)
        a1.loglog(s * 1e12, k.b_np(s) * s / k.k1, color=KCOL[n], label=n)
        a2.loglog(s * 1e12, np.abs(k.c(s)) * s**2 / k.k1, color=KCOL[n], label=n)
    a1.set(xlabel="s (pm)", ylabel="s b(s) / k1  (-> 1 far away)")
    a2.set(xlabel="s (pm)", ylabel="|c(s)| s$^2$ / k1")
    for a in (a1, a2):
        a.grid(alpha=0.25)
        a.legend()
    st.pyplot(fig)
    st.dataframe(pd.DataFrame([{"kernel": n, "kappa_k (pm)": kernel(n).kappa_k * 1e12, "k1 (pm)": kernel(n).k1 * 1e12,
                                "k2 (pm)": kernel(n).k2 * 1e12, "lambda": kernel(n).lam} for n in chosen]),
                 hide_index=True)
