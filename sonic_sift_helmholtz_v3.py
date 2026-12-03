import csv
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ==============================================================================
# SONIC-SIFT 2D AXISYMMETRIC 40 kHz HELMHOLTZ SOLVER (v3)
# Cylindrical coordinates (r, z): R = 50 mm, L = 180 mm
# Author: Alp Arslan Sayin (ORCID: 0009-0007-4610-0727), 2026
#
# New in v3:
#   1. Exact second-order phase-dispersion audit directly from kh.
#   2. Optional ultra-fine grid check (h = 0.25 mm, ~34.5 PPW) + tracked peak.
#   3. Full Medium-Peak metrics (Ug_peak, P_ac) for Table 2 completeness.
#   4. Dust-loaded bulk attenuation sweep (clean 0.15 vs 1.0 & 5.0 g/m^3).
#   5. Wall/reflector acoustic impedance sensitivity audit (zeta_wall = 120..6000).
#   6. Publication-ready 4-panel 300 DPI figure + CSV summary export.
# ==============================================================================

TRAPZ_FN = getattr(np, "trapezoid", getattr(np, "trapz", None))


def compute_dispersion_metrics(f, h, c0=343.2):
    """Compute exact PPW and leading 2nd-order FD dispersion frequency shift."""
    k0 = 2.0 * np.pi * f / c0
    ppw = (c0 / f) / h
    df_disp = -f * ((k0 * h) ** 2) / 24.0
    return ppw, df_disp


def solve_helmholtz_axisym(
    f=40040.0,
    h=0.0005,
    R=0.050,
    L=0.180,
    c0=343.2,
    rho0=1.204,
    alpha_tot=0.15,
    v0=0.45,
    zeta_wall=120.0,
    zeta_refl=200.0,
    zeta_piezo=60.0,
    zeta_open=1.0
):
    """
    Solve the steady-state 2D axisymmetric Helmholtz equation in (r, z):
        d2p/dr2 + (1/r) dp/dr + d2p/dz2 + kc^2 p = 0,  kc = 2*pi*f/c0 - i*alpha_tot
    using 2nd-order central finite differences and Robin impedance BCs.
    Preserves the exact v2 stencil for bit-for-bit baseline reproducibility.
    """
    Nr = int(round(R / h)) + 1
    Nz = int(round(L / h)) + 1
    r = np.linspace(0.0, R, Nr)
    z = np.linspace(0.0, L, Nz)
    dr = r[1] - r[0]
    dz = z[1] - z[0]

    omega = 2.0 * np.pi * f
    k0 = omega / c0
    kc = k0 - 1j * alpha_tot

    N = Nr * Nz
    rows, cols, vals = [], [], []
    rhs = np.zeros(N, dtype=np.complex128)

    def add(row, col, val):
        rows.append(row)
        cols.append(col)
        vals.append(val)

    def idx(i, j):
        return i * Nz + j

    inv_dr2 = 1.0 / (dr * dr)
    inv_dz2 = 1.0 / (dz * dz)

    for i in range(Nr):
        ri = r[i]
        for j in range(Nz):
            zj = z[j]
            m = idx(i, j)
            diag = kc * kc

            # Radial operator + symmetry axis / outer wall Robin BC
            if i == 0:
                # L'Hopital limit at r = 0: d2p/dr2 + (1/r)dp/dr -> 2*d2p/dr2
                diag += -4.0 * inv_dr2
                add(m, idx(1, j), 4.0 * inv_dr2)
            elif i < Nr - 1:
                c_plus = inv_dr2 + 1.0 / (2.0 * ri * dr)
                c_minus = inv_dr2 - 1.0 / (2.0 * ri * dr)
                diag += -2.0 * inv_dr2
                add(m, idx(i + 1, j), c_plus)
                add(m, idx(i - 1, j), c_minus)
            else:
                # Outer cylindrical wall: lower 15 mm open exhaust band vs sidewall
                zeta_r = zeta_open if zj <= 0.015 else zeta_wall
                gamma_r = 1j * k0 / zeta_r
                diag += -2.0 * inv_dr2 - (2.0 / dr + 1.0 / R) * gamma_r
                add(m, idx(Nr - 2, j), 2.0 * inv_dr2)

            # Axial operator + planar bottom reflector / top crown Robin BC
            if j == 0:
                gamma_b = 1j * k0 / zeta_refl
                diag += -2.0 * inv_dz2 - (2.0 / dz) * gamma_b
                add(m, idx(i, 1), 2.0 * inv_dz2)
            elif j < Nz - 1:
                diag += -2.0 * inv_dz2
                add(m, idx(i, j + 1), inv_dz2)
                add(m, idx(i, j - 1), inv_dz2)
            else:
                # Top crown: intake shaft (r <= 20 mm), annular piezo (22..38 mm), wall
                if ri <= 0.020:
                    gamma_t = 1j * k0 / zeta_open
                    g_t = 0.0
                elif 0.022 <= ri <= 0.038:
                    gamma_t = 1j * k0 / zeta_piezo
                    g_t = 1j * omega * rho0 * v0
                else:
                    gamma_t = 1j * k0 / zeta_wall
                    g_t = 0.0

                diag += -2.0 * inv_dz2 - (2.0 / dz) * gamma_t
                add(m, idx(i, Nz - 2), 2.0 * inv_dz2)
                if g_t != 0.0:
                    rhs[m] += -(2.0 / dz) * g_t

            add(m, m, diag)

    A = sp.coo_matrix((vals, (rows, cols)), shape=(N, N)).tocsc()
    p = spla.spsolve(A, rhs).reshape((Nr, Nz))

    # --- 2D cylindrical volume integration weights (proportional to 2*pi*r dr dz) ---
    wr = np.ones(Nr) * dr
    wr[0] *= 0.5
    wr[-1] *= 0.5
    wz = np.ones(Nz) * dz
    wz[0] *= 0.5
    wz[-1] *= 0.5
    W = (r * wr)[:, None] * wz[None, :]

    p_rms = np.abs(p) / np.sqrt(2.0)
    spl = 20.0 * np.log10(np.maximum(p_rms, 1e-12) / 20e-6)

    p_vol_rms = float(np.sqrt(np.sum(W * (p_rms ** 2)) / np.sum(W)))
    spl_vol_avg = float(20.0 * np.log10(p_vol_rms / 20e-6))
    spl_max = float(np.max(spl))
    p_peak_max = float(np.max(np.abs(p)))

    # --- Acoustic particle velocity Ug from linearized Euler eq ---
    dp_dr, dp_dz = np.gradient(p, dr, dz)
    u_peak_sq = (np.abs(dp_dr) ** 2 + np.abs(dp_dz) ** 2) / ((omega * rho0) ** 2)
    ug_vol_rms = float(np.sqrt(0.5 * np.sum(W * u_peak_sq) / np.sum(W)))
    ug_vol_peak = float(ug_vol_rms * np.sqrt(2.0))

    # --- Radiated acoustic power at piezo ring ---
    ring_mask = (r >= 0.022) & (r <= 0.038)
    p_top = p[ring_mask, -1]
    v_in = v0 - p_top / (zeta_piezo * rho0 * c0)
    intensity_ring = 0.5 * np.real(p_top * np.conj(v_in))
    P_ac = float(TRAPZ_FN(intensity_ring * 2.0 * np.pi * r[ring_mask], r[ring_mask]))

    ppw, df_disp = compute_dispersion_metrics(f, h, c0)

    return {
        "f": float(f), "h": float(h), "alpha_tot": float(alpha_tot),
        "zeta_wall": float(zeta_wall), "zeta_refl": float(zeta_refl),
        "r": r, "z": z, "p": p, "spl": spl,
        "p_vol_rms": p_vol_rms, "p_peak_max": p_peak_max,
        "spl_avg": spl_vol_avg, "spl_max": spl_max,
        "ug_vol_rms": ug_vol_rms, "ug_vol_peak": ug_vol_peak,
        "P_ac": P_ac, "N_nodes": N, "ppw": float(ppw), "df_disp": float(df_disp)
    }


def export_summary_csv(records, filename="helmholtz_v3_summary.csv"):
    """Save all tabular simulation audit metrics to CSV for reproducibility."""
    fieldnames = [
        "study", "label", "f_kHz", "h_mm", "N_nodes", "PPW", "df_disp_Hz",
        "alpha_Np_m", "zeta_wall", "zeta_refl", "SPL_avg_dB", "SPL_max_dB",
        "p_vol_rms_Pa", "p_peak_max_Pa", "Ug_rms_m_s", "Ug_peak_m_s", "P_ac_W"
    ]
    with open(filename, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in records:
            writer.writerow(row)
    print(f"Saved audit table CSV: {filename}")


def make_record(study, label, res):
    """Format a solver result dictionary into a clean CSV row."""
    return {
        "study": study,
        "label": label,
        "f_kHz": f"{res['f'] / 1e3:.4f}",
        "h_mm": f"{res['h'] * 1e3:.2f}",
        "N_nodes": res["N_nodes"],
        "PPW": f"{res['ppw']:.2f}",
        "df_disp_Hz": f"{res['df_disp']:.1f}",
        "alpha_Np_m": f"{res['alpha_tot']:.3f}",
        "zeta_wall": f"{res['zeta_wall']:.1f}",
        "zeta_refl": f"{res['zeta_refl']:.1f}",
        "SPL_avg_dB": f"{res['spl_avg']:.2f}",
        "SPL_max_dB": f"{res['spl_max']:.2f}",
        "p_vol_rms_Pa": f"{res['p_vol_rms']:.2f}",
        "p_peak_max_Pa": f"{res['p_peak_max']:.1f}",
        "Ug_rms_m_s": f"{res['ug_vol_rms']:.3f}",
        "Ug_peak_m_s": f"{res['ug_vol_peak']:.3f}",
        "P_ac_W": f"{res['P_ac']:.3f}",
    }


def main():
    t_start = time.time()
    summary_records = []

    # ==========================================================================
    # 1. MESH-REFINEMENT AUDIT AT FIXED 40.04 kHz BASELINE
    # ==========================================================================
    print("=== 1. MESH-REFINEMENT AUDIT (f = 40.04 kHz baseline, clean air) ===")
    mesh_sizes = [0.0010, 0.0005, 0.00035, 0.00025]
    mesh_results = {}
    for h in mesh_sizes:
        try:
            t0 = time.time()
            res = solve_helmholtz_axisym(f=40040.0, h=h, alpha_tot=0.15)
            dt = time.time() - t0
            mesh_results[h] = res
            summary_records.append(make_record("mesh_40.04kHz", f"h={h*1e3:.2f}mm", res))
            print(
                f"h={h*1e3:4.2f} mm ({res['ppw']:5.2f} PPW, N={res['N_nodes']:6d}, "
                f"df_disp={res['df_disp']:6.1f} Hz) | SPL_avg={res['spl_avg']:6.2f} dB | "
                f"SPL_max={res['spl_max']:6.2f} dB | Ug_peak={res['ug_vol_peak']:4.2f} m/s | "
                f"P_ac={res['P_ac']:5.3f} W | t={dt:.2f}s"
            )
        except MemoryError:
            print(f"[WARN] Skipping h={h*1e3:.2f} mm due to MemoryError.")

    # ==========================================================================
    # 2. FREQUENCY SWEEP (39.50 - 40.50 kHz, h = 0.50 mm): CLEAN vs. DUST-LOADED
    # ==========================================================================
    print("\n=== 2. FREQUENCY SWEEP (39.50 - 40.50 kHz, h = 0.50 mm) ===")
    freqs = np.linspace(39500.0, 40500.0, 41)
    spl_clean_avg, spl_clean_max = [], []
    spl_dust_avg, spl_dust_max = [], []
    sweep_clean_objs = []

    for f_test in freqs:
        r_clean = solve_helmholtz_axisym(f=f_test, h=0.0005, alpha_tot=0.15)
        r_dust = solve_helmholtz_axisym(f=f_test, h=0.0005, alpha_tot=0.56)
        sweep_clean_objs.append(r_clean)
        spl_clean_avg.append(r_clean["spl_avg"])
        spl_clean_max.append(r_clean["spl_max"])
        spl_dust_avg.append(r_dust["spl_avg"])
        spl_dust_max.append(r_dust["spl_max"])

    best_idx_med = int(np.argmax(spl_clean_avg))
    med_peak = sweep_clean_objs[best_idx_med]
    f_res_med = med_peak["f"]
    summary_records.append(make_record("tracked_peak", "Medium_Peak_0.50mm", med_peak))
    print(
        f"Medium Peak (h=0.50 mm): f={f_res_med/1e3:.3f} kHz ({med_peak['ppw']:.2f} PPW, "
        f"df_disp={med_peak['df_disp']:.1f} Hz) | SPL_avg={med_peak['spl_avg']:.2f} dB | "
        f"SPL_max={med_peak['spl_max']:.2f} dB | Ug_peak={med_peak['ug_vol_peak']:.2f} m/s | "
        f"P_ac={med_peak['P_ac']:.3f} W"
    )

    # ==========================================================================
    # 3. TRACKED PEAK VERIFICATION AT FINE (0.35 mm) & ULTRA-FINE (0.25 mm)
    # ==========================================================================
    print("\n=== 3. TRACKED RESONANCE PEAK REFINEMENT (h = 0.35 mm & 0.25 mm) ===")
    f_fine_grid = np.linspace(f_res_med - 80.0, f_res_med + 80.0, 9)
    best_fine = None
    for f_loc in f_fine_grid:
        r_loc = solve_helmholtz_axisym(f=f_loc, h=0.00035, alpha_tot=0.15)
        if best_fine is None or r_loc["spl_avg"] > best_fine["spl_avg"]:
            best_fine = r_loc

    f_res_fine = best_fine["f"]
    summary_records.append(make_record("tracked_peak", "Fine_Peak_0.35mm", best_fine))
    print(
        f"Fine Peak   (h=0.35 mm): f={f_res_fine/1e3:.3f} kHz ({best_fine['ppw']:.2f} PPW, "
        f"df_disp={best_fine['df_disp']:.1f} Hz) | SPL_avg={best_fine['spl_avg']:.2f} dB | "
        f"SPL_max={best_fine['spl_max']:.2f} dB | p_rms={best_fine['p_vol_rms']:.1f} Pa | "
        f"Ug_rms={best_fine['ug_vol_rms']:.2f} m/s (peak={best_fine['ug_vol_peak']:.2f} m/s) | "
        f"P_ac={best_fine['P_ac']:.3f} W"
    )

    best_ufine = None
    if 0.00025 in mesh_results:
        try:
            # Dispersion decreases by ~52 Hz from 0.35 mm to 0.25 mm; scan [f_fine-20, f_fine+100]
            f_ufine_grid = np.linspace(f_res_fine - 20.0, f_res_fine + 100.0, 7)
            for f_loc in f_ufine_grid:
                r_loc = solve_helmholtz_axisym(f=f_loc, h=0.00025, alpha_tot=0.15)
                if best_ufine is None or r_loc["spl_avg"] > best_ufine["spl_avg"]:
                    best_ufine = r_loc
            summary_records.append(make_record("tracked_peak", "UltraFine_Peak_0.25mm", best_ufine))
            print(
                f"UltraFine   (h=0.25 mm): f={best_ufine['f']/1e3:.3f} kHz ({best_ufine['ppw']:.2f} PPW, "
                f"df_disp={best_ufine['df_disp']:.1f} Hz) | SPL_avg={best_ufine['spl_avg']:.2f} dB | "
                f"SPL_max={best_ufine['spl_max']:.2f} dB | Ug_peak={best_ufine['ug_vol_peak']:.2f} m/s | "
                f"P_ac={best_ufine['P_ac']:.3f} W"
            )
        except MemoryError:
            print("[WARN] Ultra-fine peak sweep skipped due to MemoryError.")

    # ==========================================================================
    # 4. DUST-LOADED ACOUSTIC ATTENUATION AUDIT (h = 0.35 mm at f_res_fine)
    # ==========================================================================
    print(f"\n=== 4. PARTICULATE ATTENUATION AUDIT (h = 0.35 mm, f = {f_res_fine/1e3:.3f} kHz) ===")
    dust_cases = [
        ("Clean_Air_0g_m3", 0.150),
        ("Moderate_Dust_1g_m3", 0.232),   # 0.15 + 0.41 * (1/5)
        ("HighLoad_Dust_5g_m3", 0.560),   # 0.15 + 0.41
    ]
    dust_results = {}
    for lbl, alpha_val in dust_cases:
        res_d = solve_helmholtz_axisym(f=f_res_fine, h=0.00035, alpha_tot=alpha_val)
        dust_results[lbl] = res_d
        summary_records.append(make_record("dust_attenuation", lbl, res_d))
        delta_spl = res_d["spl_avg"] - dust_results["Clean_Air_0g_m3"]["spl_avg"]
        print(
            f"{lbl:22s} (alpha={alpha_val:.3f} Np/m) | SPL_avg={res_d['spl_avg']:6.2f} dB "
            f"({delta_spl:+5.2f} dB) | SPL_max={res_d['spl_max']:6.2f} dB | "
            f"Ug_rms={res_d['ug_vol_rms']:4.2f} m/s | P_ac={res_d['P_ac']:5.3f} W"
        )

    # ==========================================================================
    # 5. WALL & REFLECTOR IMPEDANCE SENSITIVITY AUDIT (h = 0.35 mm at f_res_fine)
    # ==========================================================================
    print(f"\n=== 5. BOUNDARY IMPEDANCE SENSITIVITY (h = 0.35 mm, f = {f_res_fine/1e3:.3f} kHz) ===")
    impedance_cases = [
        ("Baseline_Lumped_120_200", 120.0, 200.0),
        ("LowLoss_Wall_500_1000", 500.0, 1000.0),
        ("Rigid_Wall_1000_2000", 1000.0, 2000.0),
        ("Bulk_PC_6000_6000", 6000.0, 6000.0),
    ]
    imp_results = []
    for lbl, zw, zr in impedance_cases:
        res_z = solve_helmholtz_axisym(
            f=f_res_fine, h=0.00035, alpha_tot=0.15, zeta_wall=zw, zeta_refl=zr
        )
        imp_results.append((lbl, zw, zr, res_z))
        summary_records.append(make_record("impedance_sensitivity", lbl, res_z))
        delta_z = res_z["spl_avg"] - best_fine["spl_avg"]
        print(
            f"{lbl:25s} (zw={zw:6.0f}, zr={zr:6.0f}) | SPL_avg={res_z['spl_avg']:6.2f} dB "
            f"({delta_z:+5.2f} dB) | SPL_max={res_z['spl_max']:6.2f} dB | "
            f"p_max={res_z['p_peak_max']:6.0f} Pa | P_ac={res_z['P_ac']:5.3f} W"
        )

    # Also test High-Load Dust + Rigid Bulk PC combined (shows open-port vs dust dominance)
    res_dust_rigid = solve_helmholtz_axisym(
        f=f_res_fine, h=0.00035, alpha_tot=0.56, zeta_wall=6000.0, zeta_refl=6000.0
    )
    summary_records.append(make_record("combined_check", "Dust5g_BulkPC6000", res_dust_rigid))
    print(
        f"{'Dust5g_BulkPC6000':25s} (alpha=0.56, zw=6000) | SPL_avg={res_dust_rigid['spl_avg']:6.2f} dB | "
        f"SPL_max={res_dust_rigid['spl_max']:6.2f} dB | P_ac={res_dust_rigid['P_ac']:5.3f} W"
    )

    # Export CSV summary
    export_summary_csv(summary_records, "helmholtz_v3_summary.csv")

    # ==========================================================================
    # 6. GENERATE PUBLICATION-READY 300 DPI FIGURES
    # ==========================================================================
    r_mm = best_fine["r"] * 1e3
    z_mm = best_fine["z"] * 1e3
    spl_half = best_fine["spl"]
    r_full = np.concatenate((-r_mm[:0:-1], r_mm))
    spl_full = np.vstack((spl_half[:0:-1, :], spl_half))

    # --- Figure A: 4-Panel Comprehensive Audit Figure ---
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.6), dpi=300)

    # Panel (a): 2D Spatial SPL Contour Map
    ax = axes[0, 0]
    im = ax.pcolormesh(
        r_full, z_mm, spl_full.T, shading="auto", cmap="inferno",
        vmin=115.0, vmax=best_fine["spl_max"]
    )
    ax.set_title(f"(a) 2D Spatial SPL Field ({f_res_fine/1e3:.3f} kHz, Clean Air)", fontsize=10, fontweight="bold")
    ax.set_xlabel("Radial Position r (mm)")
    ax.set_ylabel("Axial Position z (mm)")
    # Annotate physical ports on contour map
    ax.plot([-38, -22], [179.5, 179.5], color="cyan", lw=2.5, label="Piezo Ring")
    ax.plot([22, 38], [179.5, 179.5], color="cyan", lw=2.5)
    ax.plot([-20, 20], [179.5, 179.5], color="lime", lw=2.0, ls="--", label="Open Intake")
    ax.plot([-49.5, -49.5], [0, 15], color="white", lw=2.5, ls=":", label="Exhaust Band")
    ax.plot([49.5, 49.5], [0, 15], color="white", lw=2.5, ls=":")
    ax.legend(loc="lower right", fontsize=7.5, framealpha=0.85)
    plt.colorbar(im, ax=ax, label="SPL (dB re 20 µPa)")

    # Panel (b): Clean vs. Dust-Loaded Frequency Sweep
    ax = axes[0, 1]
    ax.plot(freqs / 1e3, spl_clean_max, "--", lw=1.2, color="#c0392b", label="Clean Peak SPL ($\\alpha=0.15$)")
    ax.plot(freqs / 1e3, spl_clean_avg, "-o", ms=2.8, lw=1.5, color="#1f4e79", label="Clean Vol-Avg SPL ($\\alpha=0.15$)")
    ax.plot(freqs / 1e3, spl_dust_max, ":", lw=1.2, color="#e67e22", label="Dust 5 g/m³ Peak SPL ($\\alpha=0.56$)")
    ax.plot(freqs / 1e3, spl_dust_avg, "-s", ms=2.5, lw=1.5, color="#27ae60", label="Dust 5 g/m³ Vol-Avg SPL ($\\alpha=0.56$)")
    ax.axvline(f_res_fine / 1e3, color="black", ls=":", lw=1.0)
    ax.text(
        f_res_fine / 1e3 + 0.015, 146.8,
        f"Fine peak\n({f_res_fine/1e3:.3f} kHz)",
        fontsize=7.0, color="black", va="center",
        bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85)
    )
    ax.set_title("(b) Frequency Sweep: Clean Air vs. 5.0 g/m³ Dust", fontsize=10, fontweight="bold")
    ax.set_xlabel("Driving Frequency f (kHz)")
    ax.set_ylabel("Sound Pressure Level (dB)")
    ax.grid(True, ls="--", alpha=0.4)
    # Place legend in the open 142-151 dB middle-right gap so the 40.15 kHz trough stays fully visible
    ax.legend(fontsize=7.2, loc="center right", bbox_to_anchor=(0.99, 0.48), framealpha=0.92)

    # Panel (c): Axial Pressure Profile Clean vs Dust
    ax = axes[1, 0]
    p_clean_c = np.abs(best_fine["p"][0, :])
    p_dust_c = np.abs(dust_results["HighLoad_Dust_5g_m3"]["p"][0, :])
    idx_r30 = int(np.argmin(np.abs(r_mm - 30.0)))
    p_clean_r30 = np.abs(best_fine["p"][idx_r30, :])
    ax.plot(z_mm, p_clean_c, lw=1.1, color="#1f4e79", label="Centerline r=0 mm (Clean)")
    ax.plot(z_mm, p_dust_c, lw=1.1, color="#27ae60", alpha=0.85, label="Centerline r=0 mm (Dust 5 g/m³)")
    ax.plot(z_mm, p_clean_r30, lw=0.95, color="#c0392b", alpha=0.75, label="Piezo Axis r=30 mm (Clean)")
    ax.set_title("(c) Axial Pressure Amplitude |p(r, z)| at Resonance", fontsize=10, fontweight="bold")
    ax.set_xlabel("Axial Position z (mm)")
    ax.set_ylabel("Acoustic Pressure Amplitude |p| (Pa)")
    ax.grid(True, ls="--", alpha=0.4)
    ax.legend(fontsize=7.5)

    # Panel (d): Wall-Impedance & Dust Sensitivity Summary
    ax = axes[1, 1]
    x_labels = [
        "Baseline\n($\\zeta_w$=120)",
        "Low-Loss\n($\\zeta_w$=500)",
        "Rigid\n($\\zeta_w$=1000)",
        "Bulk PC\n($\\zeta_w$=6000)",
        "Dust 5g/m³\n($\\zeta_w$=120)",
        "Dust 5g/m³\n($\\zeta_w$=6000)",
    ]
    bar_objs = [
        imp_results[0][3], imp_results[1][3], imp_results[2][3],
        imp_results[3][3], dust_results["HighLoad_Dust_5g_m3"], res_dust_rigid
    ]
    vals_avg = [o["spl_avg"] for o in bar_objs]
    vals_max = [o["spl_max"] for o in bar_objs]
    x_pos = np.arange(len(x_labels))
    w_bar = 0.36
    b1 = ax.bar(x_pos - w_bar / 2, vals_avg, width=w_bar, color="#1f4e79", label="Volume-Avg SPL")
    b2 = ax.bar(x_pos + w_bar / 2, vals_max, width=w_bar, color="#c0392b", alpha=0.85, label="Peak Focal SPL")
    for bars in (b1, b2):
        for b in bars:
            hv = b.get_height()
            ax.text(b.get_x() + b.get_width() / 2, hv + 0.5, f"{hv:.1f}", ha="center", va="bottom", fontsize=6.5)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(x_labels, fontsize=7.5)
    ax.set_ylim(130, max(vals_max) + 6.0)
    ax.set_ylabel("SPL (dB re 20 µPa)")
    ax.set_title("(d) Wall-Impedance & Dust Attenuation Sensitivity", fontsize=10, fontweight="bold")
    ax.grid(True, axis="y", ls="--", alpha=0.4)
    ax.legend(fontsize=7.5, loc="upper right")

    plt.tight_layout()
    plt.savefig("sonic_sift_helmholtz_2d_v3.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved 300 DPI 4-panel figure: sonic_sift_helmholtz_2d_v3.png")

    # --- Figure B: Standalone Compact 2D Contour for Direct Manuscript Embedding ---
    fig_c, ax_c = plt.subplots(figsize=(5.4, 5.8), dpi=300)
    im_c = ax_c.pcolormesh(
        r_full, z_mm, spl_full.T, shading="auto", cmap="inferno",
        vmin=115.0, vmax=best_fine["spl_max"]
    )
    ax_c.set_title(
        f"2D Axisymmetric SPL Contour ($f={f_res_fine/1e3:.3f}$ kHz, $h=0.35$ mm)",
        fontsize=9.5, fontweight="bold"
    )
    ax_c.set_xlabel("Radial Position r (mm)")
    ax_c.set_ylabel("Axial Position z (mm)")
    plt.colorbar(im_c, ax=ax_c, label="SPL (dB re 20 µPa)")
    plt.tight_layout()
    plt.savefig("sonic_sift_spl_contour_v3.png", dpi=300, bbox_inches="tight")
    plt.close(fig_c)
    print("Saved 300 DPI standalone contour: sonic_sift_spl_contour_v3.png")
    print(f"\nAll v3 audits completed in {time.time() - t_start:.1f} s.")


if __name__ == "__main__":
    main()