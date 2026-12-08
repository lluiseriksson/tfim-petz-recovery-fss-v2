#!/usr/bin/env python3
"""
plot_figures_v2.py — Publication-grade vector figures for ARR-2026-0MHWPSFFX696C8KW v2.
Generates 4 two-panel PDF + 300-DPI PNG figures from results/tfim_petz_fss_v2_results.json
and results/zero_float_certificate_v2.json.
"""

import json
import math
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from tfim_petz_fss_v2 import majorana_cov_and_spectrum, majorana_cmi
RES_FILE = ROOT / "results" / "tfim_petz_fss_v2_results.json"
CERT_FILE = ROOT / "results" / "zero_float_certificate_v2.json"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.8,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "axes.linewidth": 0.9,
    "lines.linewidth": 1.7,
    "lines.markersize": 5.2,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.06,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

C_BLUE = "#1b4f72"
C_RED = "#b03a2e"
C_TEAL = "#117864"
C_AMBER = "#b9770e"
C_PURPLE = "#6c3483"
C_GRAY = "#566573"


def save_both(fig, stem: str):
    fig.savefig(FIG_DIR / f"{stem}.pdf")
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=300)
    plt.close(fig)
    print(f"Saved {stem}.pdf and {stem}.png")


def make_fig1(data, cert):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.0))
    fig.subplots_adjust(wspace=0.30)

    # Panel (a): Forensic v1 Spin-ED CPTP Petz sweep at N=8, 9 (beta=12)
    f_petz = {r["N"]: r for r in data["v1_forensic_spin_ed_petz"]}
    for N, col, ls in [(8, C_BLUE, "--"), (9, C_RED, "-")]:
        sw = f_petz[N]["sweep"]
        hxs = sorted(float(k) for k in sw.keys())
        y3 = [sw[f"{h:.2f}"]["d_petz_3e3"] for h in hxs]
        y5 = [sw[f"{h:.2f}"]["d_petz_5e3"] for h in hxs]
        ax1.plot(hxs, y3, color=col, linestyle=ls, marker="o", ms=3.8,
                 label=rf"$N={N},\ \varepsilon=3\times 10^{{-3}}$")
        ax1.plot(hxs, y5, color=col, linestyle=":" if N == 8 else "-.", marker="s", ms=3.4,
                 alpha=0.82, label=rf"$N={N},\ \varepsilon=5\times 10^{{-3}}$")

    # Mark v1 reported N=9 values
    ax1.scatter([0.94], [5.7280], marker="*", s=110, color="#17202a", zorder=6,
                label=r"v1 Table 1 ($N=9,\ 3\times 10^{-3}$: 5.728)")
    ax1.axhline(5.0, color=C_BLUE, lw=0.8, ls=":", alpha=0.45)
    ax1.axhline(6.0, color=C_RED, lw=0.8, ls=":", alpha=0.45)
    ax1.text(1.135, 5.06, r"$w_{\max}(N=8)=5$", fontsize=7.6, color=C_BLUE, ha="right")
    ax1.text(1.135, 6.06, r"$w_{\max}(N=9)=6$", fontsize=7.6, color=C_RED, ha="right")
    ax1.axvline(1.0, color=C_GRAY, lw=0.9, ls="--", alpha=0.6)
    ax1.set_xlabel(r"Transverse field $h_x$")
    ax1.set_ylabel(r"Petz recovery distance $d_{\mathrm{eff}}(\varepsilon)$")
    ax1.set_title(r"(a) Exact Spin-ED CPTP Petz forensic audit ($\beta=12$)")
    ax1.set_xlim(0.79, 1.15)
    ax1.set_ylim(2.2, 6.45)
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92, ncol=1, fontsize=7.6)

    # Panel (b): Zero-float certified Z2 doublet thermal mixing at hx=0.80, beta=12
    f_cmi = data["v1_forensic_cmi_beta12"]
    Ns = [r["N"] for r in f_cmi]
    bdt = [r["beta_Delta_tun_080"] for r in f_cmi]
    podd = [r["odd_parity_weight_080"] for r in f_cmi]

    # Zero-float certified subset N=8..12
    Ns_zf = [8, 9, 10, 11, 12]
    bdt_zf = [float(cert["suite_B"]["tunneling_hx080"][f"N{n}_hx080"]["beta_Delta_tun_dec"]) for n in Ns_zf]
    podd_zf = [float(cert["suite_B"]["tunneling_hx080"][f"N{n}_hx080"]["p_odd_dec"]) for n in Ns_zf]

    ax2.plot(Ns, bdt, color=C_BLUE, marker="o", label=r"$\beta\Delta_{\mathrm{tun}}(N)$ (JW Majorana)")
    ax2.scatter(Ns_zf, bdt_zf, facecolors="none", edgecolors="#17202a", s=78, lw=1.3, zorder=5,
                label="Zero-float Sylvester/Temple ($N=8\u201312$)")
    ax2.axhline(1.0, color=C_GRAY, ls="--", lw=1.0)
    ax2.axvspan(9.0, 10.0, color=C_AMBER, alpha=0.14)
    ax2.text(9.5, 0.44, r"$\beta\Delta_{\mathrm{tun}}=1$" + "\ncrossover", fontsize=7.6,
             color="#7e5109", ha="center", va="center")
    ax2.set_xlabel(r"Chain length $N$ ($h_x = 0.80,\ \beta = 12$)")
    ax2.set_ylabel(r"Thermal doublet ratio $\beta\Delta_{\mathrm{tun}}(N)$", color=C_BLUE)
    ax2.tick_params(axis="y", labelcolor=C_BLUE)
    ax2.set_xticks(Ns)
    ax2.set_ylim(0.25, 1.78)
    ax2.grid(True, alpha=0.25, lw=0.6)

    ax2b = ax2.twinx()
    ax2b.plot(Ns, podd, color=C_RED, linestyle="--", marker="s",
              label=r"Odd-parity weight $p_-(N)$")
    ax2b.scatter(Ns_zf, podd_zf, facecolors="none", edgecolors=C_RED, s=74, lw=1.1, zorder=5)
    ax2b.set_ylabel(r"Odd-parity weight $p_- = (1+e^{\beta\Delta_{\mathrm{tun}}})^{-1}$", color=C_RED)
    ax2b.tick_params(axis="y", labelcolor=C_RED)
    ax2b.set_ylim(0.10, 0.56)

    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2b.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="upper right", frameon=True, framealpha=0.92, fontsize=7.4)
    ax2.set_title(r"(b) $\mathbb{Z}_2$ doublet thermal-mixing crossover at $h_x=0.80$")

    save_both(fig, "fig1_v1_forensic_doublet")


def make_fig2(data):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.0))
    fig.subplots_adjust(wspace=0.30)

    # Panel (a): 5-octave thermal saturation at fixed beta=12, hx=1.0
    ts = data["thermal_saturation_beta12"]
    Ns = np.array([r["N"] for r in ts], dtype=float)
    d_rem_3 = np.array([r["d_rem_3e3"] for r in ts])
    d_f2_3 = np.array([r["d_f2_3e3"] for r in ts])
    d_f2_14 = np.array([r["d_f2_1e4"] for r in ts])

    ax1.plot(Ns, d_rem_3, color=C_RED, marker="o", label=r"$d_{\mathrm{rem}}(3\times 10^{-3})\to 13.971$")
    ax1.plot(Ns, d_f2_3, color=C_BLUE, marker="s", label=r"$d_{\mathrm{f2}}(3\times 10^{-3})\to 10.731$")
    ax1.plot(Ns, d_f2_14, color=C_TEAL, marker="^", ls="--", label=r"$d_{\mathrm{f2}}(10^{-4})\to 23.471$")
    ax1.set_xscale("log")
    ax1.set_xticks([12, 16, 24, 32, 48, 64, 96, 128, 192, 256])
    ax1.set_xticklabels(["12", "16", "24", "32", "48", "64", "96", "128", "192", "256"], fontsize=8.0)
    ax1.xaxis.set_minor_formatter(NullFormatter())
    ax1.set_xlabel(r"Chain length $N$ (fixed $\beta = 12,\ h_x = 1.0$)")
    ax1.set_ylabel(r"CMI recovery length $d_{\mathrm{eff}}^{\mathrm{CMI}}(\varepsilon; N)$")
    ax1.set_ylim(5.5, 29.0)
    ax1.grid(True, alpha=0.25, lw=0.6)

    # Secondary axis: local exponent kappa_loc for d_rem(3e-3)
    k_Ns = [r["N"] for r in ts if "kappa_local_d_rem_3e3" in r]
    k_vals = [r["kappa_local_d_rem_3e3"] for r in ts if "kappa_local_d_rem_3e3" in r]
    ax1b = ax1.twinx()
    ax1b.plot(k_Ns, k_vals, color=C_AMBER, ls=":", marker="D", ms=4.2,
              label=r"$\kappa_{\mathrm{loc}}(d_{\mathrm{rem}}, 3\times 10^{-3}) \to 0$")
    ax1b.axhline(0.0, color=C_AMBER, lw=0.8, ls=":", alpha=0.6)
    ax1b.set_ylabel(r"Local exponent $\kappa_{\mathrm{loc}}(N)$", color=C_AMBER)
    ax1b.tick_params(axis="y", labelcolor=C_AMBER)
    ax1b.set_ylim(-0.12, 1.25)

    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1b.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="center right", frameon=True, framealpha=0.92, fontsize=7.6)
    ax1.set_title(r"(a) Fixed-$\beta=12$ thermal saturation over 5 octaves")

    # Panel (b): Critical N=256 CMI profile: fixed beta=12 exponential vs T=0 fixed-block algebraic
    ts256 = [r for r in ts if r["N"] == 256][0]
    G_th, _ = majorana_cov_and_spectrum(256, 1.0, 12.0)
    w_th = np.array([2, 3, 4, 6, 8, 10, 12, 16, 20, 24, 28, 32, 40, 48], dtype=float)
    i_th = np.array([majorana_cmi(G_th, 2, int(w), 2, a_start=0) for w in w_th], dtype=float)
    mask_th = i_th > 1e-8

    prof_t0 = data["fixed2_t0_profile_N256"]
    w_t0 = np.array([p["w"] for p in prof_t0], dtype=float)
    i_t0_edge = np.array([p["cmi_edge"] for p in prof_t0], dtype=float)
    i_t0_bulk = np.array([p["cmi_bulk"] for p in prof_t0], dtype=float)

    ax2.loglog(w_t0, i_t0_edge, color=C_BLUE, marker="o",
               label=rf"$T=0$ edge ($|A|=|C|=2$, $\alpha_I={data['fixed2_t0_exponents']['alpha_edge']:.3f}$)")
    ax2.loglog(w_t0, i_t0_bulk, color=C_TEAL, marker="s", ls="--",
               label=rf"$T=0$ bulk ($|A|=|C|=2$, $\alpha_I={data['fixed2_t0_exponents']['alpha_bulk']:.3f}$)")
    ax2.loglog(w_th[mask_th], i_th[mask_th], color=C_RED, marker="^",
               label=rf"$\beta=12$ thermal ($\xi_{{\mathrm{{th}}}}={ts256['xi_th_fit']:.3f},\ \beta/\pi=3.820$)")

    # Reference power law w^-1.65
    w_ref = np.array([8.0, 64.0])
    ax2.loglog(w_ref, 0.25 * (w_ref / 8.0) ** (-1.65), color=C_GRAY, ls=":", lw=1.1,
               label=r"Algebraic guide $\propto w^{-1.65}$")
    ax2.axhline(3e-3, color="#17202a", lw=0.8, ls="-.", alpha=0.6)
    ax2.text(2.2, 3.6e-3, r"$\varepsilon=3\times 10^{-3}$", fontsize=7.6, color="#17202a")
    ax2.set_xticks([2, 4, 8, 16, 32, 64])
    ax2.set_xticklabels(["2", "4", "8", "16", "32", "64"])
    ax2.xaxis.set_minor_formatter(NullFormatter())
    ax2.set_xlabel(r"Collar width $w$ ($N = 256,\ h_x = 1.0,\ |A|=|C|=2$)")
    ax2.set_ylabel(r"Conditional mutual information $I(A:C\mid B)$")
    ax2.set_xlim(1.8, 75)
    ax2.set_ylim(1e-7, 2.5e-1)
    ax2.grid(True, which="major", alpha=0.25, lw=0.6)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.5)
    ax2.set_title(r"(b) Thermal exponential vs. $T=0$ fixed-block CFT decay")

    save_both(fig, "fig2_thermal_saturation")


def make_fig3(data):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.0))
    fig.subplots_adjust(wspace=0.30)

    cf = data["conformal_fss"]
    fits = data["fss_fits"]

    # Panel (a): Conformal proportional-block d_eff / N vs N across T=0, beta=N, beta=0.5N
    Ns_t0 = np.array([r["N"] for r in cf["T0"]], dtype=float)
    Ns_b1 = np.array([r["N"] for r in cf["beta_N"]], dtype=float)
    Ns_b05 = np.array([r["N"] for r in cf["beta_05N"]], dtype=float)

    ax1.plot(Ns_b1, [r["d_peak_over_N"] for r in cf["beta_N"]], color=C_RED, marker="o",
             label=rf"$\beta=N$ peak ($3\times 10^{{-3}}$), $\kappa={fits['beta_N']['kappa_peak']:.4f}$")
    ax1.plot(Ns_b1, [r["d_over_N_3e3"] for r in cf["beta_N"]], color=C_RED, marker="s", ls="--", alpha=0.82,
             label=rf"$\beta=N$ crit ($3\times 10^{{-3}}$), $\kappa={fits['beta_N']['kappa_crit_3e3']:.4f}$")
    ax1.plot(Ns_b05, [r["d_peak_over_N"] for r in cf["beta_05N"]], color=C_TEAL, marker="^",
             label=rf"$\beta=0.5N$ peak ($3\times 10^{{-3}}$), $\kappa={fits['beta_05N']['kappa_peak']:.4f}$")
    ax1.plot(Ns_t0, [r["d_over_N_1e2"] for r in cf["T0"]], color=C_BLUE, marker="D", ls="-.",
             label=rf"$T=0$ crit ($10^{{-2}}$), $\kappa={fits['T0']['kappa_crit_1e2']:.4f}$")
    ax1.plot(Ns_b1, [r["d_over_N_1e2"] for r in cf["beta_N"]], color=C_PURPLE, marker="v", ls=":",
             label=rf"$\beta=N$ crit ($10^{{-2}}$), $\kappa={fits['beta_N']['kappa_crit_1e2']:.4f}$")

    ax1.set_xscale("log")
    ax1.set_xticks([16, 32, 48, 64, 96, 128, 192, 256])
    ax1.set_xticklabels(["16", "32", "48", "64", "96", "128", "192", "256"], fontsize=8.2)
    ax1.xaxis.set_minor_formatter(NullFormatter())
    ax1.set_xlabel("Chain length $N$ ($|A|=|C|=N/16$, 100% uncensored)")
    ax1.set_ylabel(r"Normalized CMI length $d_{\mathrm{eff}}^{\mathrm{CMI}}(\varepsilon; N)/N$")
    ax1.set_ylim(0.24, 0.74)
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="upper center", frameon=True, framealpha=0.94, fontsize=6.5, ncol=2,
               columnspacing=0.65, handlelength=1.8, handletextpad=0.45)
    ax1.set_title(r"(a) Universal conformal $\kappa \to 1$ scaling across thresholds")

    # Panel (b): Sub-grid peak shift |1 - hx*(N)| vs N -> Ising nu = 1
    rows_t0 = [r for r in cf["T0"] if r["N"] >= 32]
    rows_b1 = [r for r in cf["beta_N"] if r["N"] >= 32]
    rows_b05 = [r for r in cf["beta_05N"] if r["N"] >= 32]
    N_p = np.array([r["N"] for r in rows_b1], dtype=float)
    sh_t0 = np.array([r["one_minus_hx_star"] for r in rows_t0], dtype=float)
    sh_b1 = np.array([r["one_minus_hx_star"] for r in rows_b1], dtype=float)
    sh_b05 = np.array([r["one_minus_hx_star"] for r in rows_b05], dtype=float)

    ax2.loglog(N_p, sh_t0, color=C_BLUE, marker="D", ls="-.",
               label=rf"$T=0$ sub-grid peak ($\nu_{{\mathrm{{eff}}}}={fits['T0']['nu_eff']:.3f}$)")
    ax2.loglog(N_p, sh_b1, color=C_RED, marker="o",
               label=rf"$\beta=N$ sub-grid peak ($\nu_{{\mathrm{{eff}}}}={fits['beta_N']['nu_eff']:.3f}$)")
    ax2.loglog(N_p, sh_b05, color=C_TEAL, marker="^", ls="--",
               label=rf"$\beta=0.5N$ sub-grid peak ($\nu_{{\mathrm{{eff}}}}={fits['beta_05N']['nu_eff']:.3f}$)")

    # Exact nu = 1 reference line anchored at N=256 beta=N
    A_ref = 256.0 * sh_b1[-1]
    ax2.loglog(N_p, A_ref / N_p, color="#17202a", ls=":", lw=1.25,
               label=rf"Exact 1D Ising $\nu=1$ ($A/N,\ A={A_ref:.3f}$)")

    ax2.set_xticks([32, 48, 64, 96, 128, 192, 256])
    ax2.set_xticklabels(["32", "48", "64", "96", "128", "192", "256"], fontsize=8.2)
    ax2.xaxis.set_minor_formatter(NullFormatter())
    ax2.set_xlabel(r"Chain length $N$ ($\varepsilon = 10^{-2}$ for $T=0$; $3\times 10^{-3}$ for $\beta$)")
    ax2.set_ylabel(r"Pseudocritical shift $|1 - h_x^*(N)|$")
    ax2.set_ylim(2.2e-3, 6.2e-2)
    ax2.grid(True, which="major", alpha=0.25, lw=0.6)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.2)
    ax2.set_title(r"(b) Pseudocritical peak shift recovering 1D Ising $\nu=1$")

    # Inset showing N*(1 - hx*) convergence to O(1) constants
    axin = ax2.inset_axes([0.58, 0.62, 0.38, 0.33])
    axin.plot(N_p, N_p * sh_t0, color=C_BLUE, marker="D", ms=2.8, lw=1.2, ls="-.")
    axin.plot(N_p, N_p * sh_b1, color=C_RED, marker="o", ms=3.0, lw=1.2)
    axin.plot(N_p, N_p * sh_b05, color=C_TEAL, marker="^", ms=3.0, lw=1.2, ls="--")
    axin.set_xscale("log")
    axin.set_xticks([32, 64, 128, 256])
    axin.set_xticklabels(["32", "64", "128", "256"], fontsize=6.6)
    axin.xaxis.set_minor_formatter(NullFormatter())
    axin.tick_params(axis="y", labelsize=6.6)
    axin.set_ylabel(r"$N(1-h_x^*)$", fontsize=7.0)
    axin.set_ylim(0.55, 1.55)
    axin.grid(True, alpha=0.25, lw=0.5)

    save_both(fig, "fig3_conformal_fss_nu")


def make_fig4(data):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.0))
    fig.subplots_adjust(wspace=0.30)

    # Panel (a): Full FSS data collapse d_eff / N vs u = (hx - 1)*N
    cc = data["collapse_curves"]
    ca = data["collapse_audit"]
    styles = {
        "32": (C_AMBER, ":", "o"),
        "64": (C_TEAL, "-.", "s"),
        "128": (C_BLUE, "--", "^"),
        "256": (C_RED, "-", None),
    }
    for key in ["32", "64", "128", "256"]:
        col, ls, mk = styles[key]
        rows = cc[key]
        u = [r["u"] for r in rows]
        y_b1 = [r["d_over_N_betaN_3e3"] for r in rows]
        y_b05 = [r["d_over_N_beta05N_3e3"] for r in rows]
        ax1.plot(u, y_b1, color=col, ls=ls, marker=mk, ms=3.2, markevery=3,
                 lw=2.0 if key == "256" else 1.35, label=rf"$N={key}$ ($\beta=N$)")
        ax1.plot(u, y_b05, color=col, ls=ls, marker=mk, ms=2.8, markevery=4,
                 lw=1.7 if key == "256" else 1.15, alpha=0.68)

    ax1.axvline(0.0, color=C_GRAY, ls="--", lw=0.9, alpha=0.7)
    ax1.text(-5.85, 0.585, r"$\beta=N$ ($\Delta_{128,256}=2.88\times 10^{-3}$)",
             fontsize=7.8, color=C_RED, bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="none", alpha=0.88))
    ax1.text(-0.55, 0.215, r"$\beta=0.5N$ ($\Delta_{128,256}=1.96\times 10^{-3}$)",
             fontsize=7.8, color=C_BLUE, bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="none", alpha=0.88))
    ax1.set_xlabel(r"Scaling variable $u = (h_x - 1)N$")
    ax1.set_ylabel(r"Scaled CMI length $d_{\mathrm{eff}}^{\mathrm{CMI}}(3\times 10^{-3}; N)/N$")
    ax1.set_xlim(-6.2, 4.2)
    ax1.set_ylim(0.18, 0.64)
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.8)
    ax1.set_title(" (a) Exact FSS data collapse ($N=32\u2013256,\\ \\nu=1$)".strip())

    # Panel (b): Machine-precision Spin-ED vs Majorana cross-check & JRSWW ratio E_rec / I
    xc = data["crosscheck_spin_ed_vs_majorana"]
    xc8 = [r for r in xc if r["N"] == 8]
    xc10 = [r for r in xc if r["N"] == 10]

    hxs8 = [r["hx"] for r in xc8]
    ax2.plot(hxs8, [r["E_rec_over_cmi"] for r in xc8], color=C_BLUE, marker="o",
             label=r"$N=8$: $E_{\mathrm{rec}}/I(A:C\mid B)$ (Spin-ED)")
    ax2.plot([r["hx"] for r in xc10], [r["E_rec_over_cmi"] for r in xc10], color=C_RED, marker="s", ls="--",
             label=r"$N=10$: $E_{\mathrm{rec}}/I(A:C\mid B)$ (Spin-ED)")
    ax2.axhline(1.0, color="#17202a", ls=":", lw=1.0, alpha=0.7)
    ax2.text(0.81, 0.365, r"JRSWW envelope $E_{\mathrm{rec}} \leq I$ satisfied ($10/10$)",
             fontsize=7.8, color="#17202a")
    ax2.set_xlabel(r"Transverse field $h_x$ ($\beta = 12,\ |A|=|C|=2$)")
    ax2.set_ylabel(r"Petz-to-CMI ratio $E_{\mathrm{rec}}/I(A:C\mid B)$", color=C_BLUE)
    ax2.tick_params(axis="y", labelcolor=C_BLUE)
    ax2.set_ylim(0.14, 0.40)
    ax2.grid(True, alpha=0.25, lw=0.6)

    ax2b = ax2.twinx()
    ax2b.semilogy(hxs8, [max(r["abs_cmi_diff"], 1e-17) for r in xc8], color=C_TEAL, marker="^", ls=":",
                  label=r"$N=8$: $|\Delta I_{\mathrm{ED-JW}}|$")
    ax2b.semilogy([r["hx"] for r in xc10], [max(r["abs_cmi_diff"], 1e-17) for r in xc10],
                  color=C_AMBER, marker="v", ls="-.", label=r"$N=10$: $|\Delta I_{\mathrm{ED-JW}}|$")
    ax2b.set_ylabel(r"Spin-ED vs. Majorana $|\Delta I|$", color=C_TEAL)
    ax2b.tick_params(axis="y", labelcolor=C_TEAL)
    ax2b.set_ylim(1e-16, 1e-12)

    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2b.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="lower right", frameon=True, framealpha=0.92, fontsize=7.4)
    ax2.set_title(r"(b) Spin-ED vs. Majorana audit ($|\Delta I|\leq 2.15\times 10^{-14}$)")

    save_both(fig, "fig4_collapse_and_crosscheck")


def main():
    with open(RES_FILE, "r", encoding="utf-8") as f:
        data = json.load(f)
    with open(CERT_FILE, "r", encoding="utf-8") as f:
        cert = json.load(f)
    make_fig1(data, cert)
    make_fig2(data)
    make_fig3(data)
    make_fig4(data)


if __name__ == "__main__":
    main()
