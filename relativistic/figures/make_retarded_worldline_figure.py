"""
Generate Figure 1 for the Lorentz-covariant CMH paper.

Spacetime diagram showing the retarded electron–ion pairing:
  - electron event x_i(tau_i) on the electron worldline
  - past light cone of the electron event
  - retarded ion event X_j(tau_{j,ret}) where the light cone meets the ion worldline
  - equal-time ion position (marked as NOT used)
  - causal signal from retarded ion event to electron event
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyArrowPatch
import numpy as np
from pathlib import Path

# ── colours ────────────────────────────────────────────────────────────────────
C_EL   = '#c0392b'   # red   – electron / electron worldline
C_ION  = '#1a5276'   # blue  – ion / ion worldline
C_CONE = '#7d3c98'   # purple – light cone
C_EQ   = '#7f8c8d'   # grey  – equal-time reference (not used)
C_SIG  = '#8e44ad'   # purple – causal signal arrow
C_IJ   = '#1e8449'   # green – ell_ij bracket

# ── key spacetime coordinates (natural units: c = 1 on the diagram) ──────────
# Ion worldline:  x_ion(ct) = 1.40 + 0.05*ct  (slow drift to the right)
def x_ion(ct):
    return 1.40 + 0.05 * ct

# Electron worldline: nearly vertical, slight curvature
def x_el(ct):
    return 3.30 + 0.04 * ct + 0.06 * np.sin(0.9 * ct)

# Electron event
CT_E   = 4.0
X_E    = float(x_el(CT_E))        # ≈ 3.59

# Retarded ion event: must lie on past light cone of electron event.
#
#   Past light cone (left branch, ion is to the LEFT of electron):
#     x - ct = X_E - CT_E  (constant)  →  x = (X_E - CT_E) + ct
#
#   Intersection with ion worldline  x_ion(ct) = 1.40 + 0.05*ct :
#     1.40 + 0.05*ct = (X_E - CT_E) + ct
#     (X_E - CT_E - 1.40) = -0.95*ct
#     ct_ret = (1.40 + CT_E - X_E) / 0.95
LC_LEFT = X_E - CT_E              # constant on left past-ray:  x - ct = LC_LEFT
CT_RET  = (1.40 + CT_E - X_E) / 0.95
X_RET   = float(x_ion(CT_RET))   # verify: X_RET - CT_RET ≈ LC_LEFT

# Right past-ray constant (for plotting):  x + ct = X_E + CT_E
LC_RIGHT = X_E + CT_E

# Equal-time ion position (same coordinate time as electron event, NOT used)
CT_EQ  = CT_E
X_EQ   = float(x_ion(CT_EQ))

# ── figure setup ─────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(9, 7.5))
ax.set_xlim(-0.15, 6.0)
ax.set_ylim(-0.5, 7.3)
ax.set_aspect('equal')
ax.axis('off')

# ── axes arrows ───────────────────────────────────────────────────────────────
ax_kw = dict(width=0.012, head_width=0.09, head_length=0.12,
             fc='#222222', ec='#222222', length_includes_head=True)
ax.arrow(-0.1, 0, 5.95, 0, **ax_kw)
ax.arrow(0, -0.4, 0, 7.55, **ax_kw)
ax.text(5.95, -0.25, r'$x$', fontsize=20, ha='center', va='top',
        fontfamily='serif', style='italic')
ax.text(-0.22, 7.2, r'$ct$', fontsize=20, ha='center', va='center', fontfamily='serif')

# ── ion worldline ─────────────────────────────────────────────────────────────
ct_arr = np.linspace(0, 7.0, 400)
ax.plot(x_ion(ct_arr), ct_arr, color=C_ION, lw=3.0, solid_capstyle='round',
        label='Ion worldline', zorder=3)
ax.text(x_ion(6.85) + 0.12, 6.85,
        r'$X_j(\tau_j)$' + '\n(ion)', fontsize=13,
        color=C_ION, va='center', ha='left', fontfamily='serif')

# ── electron worldline ────────────────────────────────────────────────────────
ax.plot(x_el(ct_arr), ct_arr, color=C_EL, lw=3.0, solid_capstyle='round',
        label='Electron worldline', zorder=3)
ax.text(x_el(6.85) + 0.12, 6.85,
        r'$x_i(\tau_i)$' + '\n(electron)', fontsize=13,
        color=C_EL, va='center', ha='left', fontfamily='serif')

# ── past light cone from electron event ──────────────────────────────────────
ct_cone = np.linspace(0, CT_E, 400)
# Left past-ray:  x = LC_LEFT + ct  (goes left-down as ct decreases from CT_E)
x_left  = LC_LEFT + ct_cone
# Right past-ray: x = LC_RIGHT - ct  (goes right-down as ct decreases from CT_E)
x_right = LC_RIGHT - ct_cone
mask_l = (x_left  >= -0.1) & (x_left  <= 5.95)
mask_r = (x_right >= -0.1) & (x_right <= 5.95)

ax.plot(x_left[mask_l],  ct_cone[mask_l],  color=C_CONE, lw=2.0, ls='--',
        alpha=0.85, zorder=2)
ax.plot(x_right[mask_r], ct_cone[mask_r],  color=C_CONE, lw=2.0, ls='--',
        alpha=0.85, zorder=2)

# light-cone label — place it near the right branch (more visible space there)
mid_ct_r = CT_E * 0.35
mid_x_r  = LC_RIGHT - mid_ct_r
ax.text(mid_x_r + 0.55, mid_ct_r - 0.15,
        'Past light cone\n' + r'of $\;x_i(\tau_i)$',
        fontsize=11, color=C_CONE, ha='left', va='center', zorder=4,
        fontfamily='serif',
        bbox=dict(boxstyle='round,pad=0.35', facecolor='white',
                  edgecolor=C_CONE, alpha=0.9, lw=1.2))
ax.annotate('', xy=(mid_x_r + 0.05, mid_ct_r),
            xytext=(mid_x_r + 0.52, mid_ct_r - 0.1),
            arrowprops=dict(arrowstyle='->', color=C_CONE, lw=1.2))

# ── equal-time horizontal reference ──────────────────────────────────────────
ax.plot([0.05, 5.6], [CT_EQ, CT_EQ], color=C_EQ, lw=1.4, ls=':',
        alpha=0.75, zorder=2)
ax.text(5.65, CT_EQ, r'equal-time slice  $ct = ct_i$',
        fontsize=10, color=C_EQ, va='center', ha='left', fontfamily='serif')

# ── equal-time ion position (NOT used) ───────────────────────────────────────
ax.scatter(X_EQ, CT_EQ, s=160, facecolors='white', edgecolors=C_EQ,
           linewidths=2.5, zorder=6)
# cross through open circle
d = 0.085
for sgn in [+1, -1]:
    ax.plot([X_EQ - d, X_EQ + d],
            [CT_EQ + sgn*d, CT_EQ - sgn*d],
            color=C_EQ, lw=2.2, zorder=7)
ax.annotate(
    r'$X_j$ at equal time' + '\n(not used — frame-dependent)',
    xy=(X_EQ, CT_EQ),
    xytext=(X_EQ - 1.45, CT_EQ + 0.60),
    fontsize=11, color=C_EQ, ha='left', fontfamily='serif',
    arrowprops=dict(arrowstyle='->', color=C_EQ, lw=1.3,
                    connectionstyle='arc3,rad=0.25'),
    bbox=dict(boxstyle='round,pad=0.3', facecolor='#f0f0f0',
              edgecolor=C_EQ, alpha=0.9, lw=1.0),
)

# ── causal signal: arrow from retarded ion event to electron event ────────────
# (the 45° slope c·Δt = Δx is self-evident from the light-cone geometry)
ax.annotate('',
    xy=(X_E - 0.09, CT_E - 0.09),
    xytext=(X_RET + 0.09, CT_RET + 0.09),
    arrowprops=dict(arrowstyle='->', color=C_SIG, lw=2.2, mutation_scale=18))
# Minimal label: placed left of the signal midpoint to avoid clutter
mx  = (X_E + X_RET) / 2
mct = (CT_E + CT_RET) / 2
ax.text(mx - 0.15, mct + 0.10,
        r'causal signal',
        fontsize=10, color=C_SIG, ha='right', va='bottom',
        fontfamily='serif')

# ── ℓ_ij: invariant projected distance (horizontal bracket below the events) ─
# In the NR limit ℓ_ij ≈ |x_E − x_j,ret|: show as horizontal arrow
by = CT_RET - 0.55
ax.annotate('', xy=(X_E, by), xytext=(X_RET, by),
            arrowprops=dict(arrowstyle='<->', color=C_IJ, lw=1.5,
                            mutation_scale=14))
for xp in (X_RET, X_E):
    ax.plot([xp, xp], [by - 0.08, by + 0.08], color=C_IJ, lw=1.3)
ax.text((X_E + X_RET) / 2, by - 0.13,
        r'$\ell_{ij}$ — invariant projected distance',
        fontsize=10, color=C_IJ, ha='center', va='top', fontfamily='serif')

# ── key event markers ─────────────────────────────────────────────────────────
# Electron event
ax.scatter(X_E, CT_E, color=C_EL, s=170, zorder=8)
ax.annotate(
    r'$x_i(\tau_i)$  (electron event)',
    xy=(X_E, CT_E),
    xytext=(X_E + 0.35, CT_E + 0.60),
    fontsize=12, color=C_EL, ha='left', fontfamily='serif',
    arrowprops=dict(arrowstyle='->', color=C_EL, lw=1.5),
    bbox=dict(boxstyle='round,pad=0.3', facecolor='white',
              edgecolor=C_EL, alpha=0.92, lw=1.2),
)

# Retarded ion event — annotate to the right to avoid bottom clipping
ax.scatter(X_RET, CT_RET, color=C_ION, s=170, zorder=8)
ax.annotate(
    r'$X_j(\tau_{j,\mathrm{ret}})$  (retarded ion event)',
    xy=(X_RET, CT_RET),
    xytext=(X_RET + 0.6, CT_RET + 0.65),
    fontsize=12, color=C_ION, ha='left', fontfamily='serif',
    arrowprops=dict(arrowstyle='->', color=C_ION, lw=1.5,
                    connectionstyle='arc3,rad=0.25'),
    bbox=dict(boxstyle='round,pad=0.3', facecolor='white',
              edgecolor=C_ION, alpha=0.92, lw=1.2),
)

# ── key definition box (bottom-right corner) ─────────────────────────────────
defn = (r'Retarded pairing condition:' + '\n'
        + r'$[x_i(\tau_i) - X_j(\tau_{j,\mathrm{ret}})]^2 = 0$,' + '\n'
        + r'$x_i^{\,0}(\tau_i) > X_j^{\,0}(\tau_{j,\mathrm{ret}})$')
ax.text(3.2, 0.1, defn,
        fontsize=11, color='#1c1c1c', ha='left', va='bottom',
        fontfamily='serif',
        bbox=dict(boxstyle='round,pad=0.5', facecolor='#eaf4fb',
                  edgecolor='#2980b9', alpha=0.92, lw=1.3))

plt.tight_layout(pad=0.3)
out_base = Path(__file__).resolve().with_name('retarded_worldline_events')
plt.savefig(str(out_base) + '.png', dpi=250, bbox_inches='tight', facecolor='white')
plt.savefig(str(out_base) + '.pdf', dpi=250, bbox_inches='tight', facecolor='white')
plt.savefig(str(out_base) + '.svg',           bbox_inches='tight', facecolor='white')
print(f'Saved  {out_base}.png, {out_base}.pdf  and  {out_base}.svg')
print(f'Key coordinates: X_E={X_E:.3f}, CT_E={CT_E:.1f}, '
      f'X_RET={X_RET:.3f}, CT_RET={CT_RET:.3f}, '
      f'X_EQ={X_EQ:.3f}')
