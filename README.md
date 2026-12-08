# Finite-Size Scaling of Petz Recovery and Conditional Mutual Information Lengths in the Transverse-Field Ising Model (`ARR-2026-0MHWPSFFX696C8KW` v2)

[![CI](https://github.com/lluiseriksson/tfim-petz-recovery-fss-v2/actions/workflows/ci.yml/badge.svg)](https://github.com/lluiseriksson/tfim-petz-recovery-fss-v2/actions/workflows/ci.yml)

Verification artifacts, standalone Mathlib-free Lean 4.36.0 proofs, pure-stdlib zero-float rational/interval certificates, 5-octave Spin-ED & Majorana-JW benchmarks ($N \in [8, 256]$), vector figures, and LaTeX source for:

> **Lluis Eriksson**, *Finite-Size Scaling of Petz Recovery and Conditional Mutual Information Lengths in the Transverse-Field Ising Model: Thermal Saturation, $\mathbb{Z}_2$ Tunneling Crossover, and Exact Conformal Collapse*, AIRR Record [`ARR-2026-0MHWPSFFX696C8KW`](https://airr.science/papers/ARR-2026-0MHWPSFFX696C8KW/) (v2, 2026).

## Main Scientific Results (v2 Resolution of v1)

1. **Exact Forensic Audit of v1 & $\mathbb{Z}_2$ Doublet Thermal-Mixing Mechanism:**
   - Direct full-Hilbert-space Spin-ED CPTP Petz infidelity ($E_{\mathrm{rec}} = 1 - F$) reproduces v1's $N=9$ peak (`5.7266` vs v1 `5.7280` at $\varepsilon = 3\times 10^{-3}$) and baselines (`5.3050` vs `5.31`; `4.6552` vs `4.66`), and directly reproduces v1 Remark 3.1's off-critical $N=9 \to 10$ drop at $h_x = 0.80, \varepsilon = 5\times 10^{-3}$ (`4.6552 -> 4.5406` vs v1 `4.66 -> 4.54`).
   - Exact zero-float Sylvester $LDL^\top$ + Temple + 88-bit exponential enclosures prove that at $h_x = 0.80, \beta = 12$, the dimensionless tunneling ratio $\beta \Delta_{\mathrm{tun}}(N)$ crosses unity strictly between $N=9$ (`1.2225`) and $N=10$ (`0.9628`), driving the ground-doublet odd-parity weight $p_-$ from `0.1733` ($N=8$) to `0.3533` ($N=12$).
2. **5-Octave Refutation of Fixed-$\beta$ Power-Law Scaling ($N = 12 \to 256$):**
   - At fixed $\beta = 12, h_x = 1.0$, $d_{\mathrm{rem}}^{\mathrm{CMI}}(3\times 10^{-3})$ saturates completely to `13.97053` and $d_{\mathrm{f2}}^{\mathrm{CMI}}(3\times 10^{-3})$ to `10.73081`, with $|\kappa_{\mathrm{loc}}(N)| < 3\times 10^{-11}$ for $N \ge 128$, governed by the thermal CMI decay length $\xi_{\mathrm{th}} = 3.7735 \approx \beta/\pi = 3.8197$ (half the covariance length $\xi_G = 2\beta/\pi$), which by JRSWW ($1 - F \le 1 - e^{-I} \le I$) forces $d_{\mathrm{eff}}^{\mathrm{Petz}}$ to saturate as well.
   - Even at $T=0$, fixed-block ($|A|=|C|=2$) CMI decays algebraically ($I(w) \sim w^{-1.601}$ edge, $w^{-1.702}$ bulk on $w \in [6, 24]$), forcing $N$-independent saturation.
3. **Uncensored Conformal Proportional-Block CMI FSS ($|A|=|C|=N/16$, $N = 16 \to 256$):**
   - Scaling block lengths proportionally to $N$ and using the exact first-crossing definition removes geometric confounding, fixed-block saturation, and pure-chain $w \to w_{\max}$ boundary rebounds, making **100% of critical crossings and interior peaks uncensored** across all three scaling protocols:
     - $T = 0$: $\kappa_{\mathrm{crit}} = 0.9789$ (`2e-2`), $0.9762$ (`1e-2`), $0.9721$ (`6e-3`) ($R^2 > 0.99994$), $\kappa_{\mathrm{peak}}(10^{-2}) = 0.9610$, $\nu_{\mathrm{eff}} = 0.983$ (local $128\to 256$: $\nu_{\mathrm{loc}} = 0.992$).
     - Quantum-critical $\beta = N$: $\kappa_{\mathrm{crit}} = 0.9819$ (`1e-2`), $0.9836$ (`5e-3`), $0.9856$ (`3e-3`), $\kappa_{\mathrm{peak}} = 0.9895$, $\nu_{\mathrm{eff}} = 1.042$ (local $128\to 256$: $\nu_{\mathrm{loc}} = 1.018$).
     - Quantum-critical $\beta = 0.5N$: $\kappa_{\mathrm{crit}} = 0.9905$ (`3e-3`), $\kappa_{\mathrm{peak}} = 0.9925$, $\nu_{\mathrm{eff}} = 1.081$.
   - Full FSS data collapse $d_{\mathrm{eff}}^{\mathrm{CMI}}/N$ vs $u = (h_x - 1)N \in [-6, 4]$ agrees between $N=128$ and $N=256$ to within `4.23e-3` ($T=0$), `2.88e-3` ($\beta=N$), and `1.96e-3` ($\beta=0.5N$).

## Verification Pillars

- **Lean 4.36.0 (`lean/TfimPetzFssV2.lean`, `lean/AuditAxioms.lean`):** 18 public theorems, `-DwarningAsError=true`, `0 sorry`, zero external dependencies (Mathlib-free).
- **Pure-stdlib Zero-Float Verifier (`scripts/verify_tfim_petz_fss_v2.py`):** `ZERO_FLOAT_AST_CLEAN` (`0` float/complex literals, `0` `float()` calls, `0` banned imports), Sylvester $LDL^\top$ + Temple 12-digit enclosures, Davis--Kahan-propagated explicit $8\times 8$ 3-qubit CPTP Petz without midpoint collapse, and `24/24` genuine red-team mutation tests (`MASTER_SHA256 = b757c97d81437fc11d4713d7d9ff4f357f47faa43abe21ee821a14f1e863f024`).
- **Spin-ED vs. Majorana-JW Benchmark (`scripts/tfim_petz_fss_v2.py`):** Machine-precision agreement (`max |dCMI| = 2.15e-14`, `max |dGap| = 5.27e-15`) and `10/10` JRSWW satisfaction.

## Reproduction

```bash
# 1. Lean 4.36.0 formalization & verbatim axiom audit
cd lean && lean -DwarningAsError=true -o TfimPetzFssV2.olean TfimPetzFssV2.lean && LEAN_PATH=. lean -DwarningAsError=true AuditAxioms.lean && cd ..

# 2. Pure-stdlib zero-float rational/interval certificate
python3 scripts/verify_tfim_petz_fss_v2.py

# 3. Full 5-octave Spin-ED + Majorana-JW FSS benchmark (~304 s) & figures
python3 scripts/tfim_petz_fss_v2.py
python3 scripts/plot_figures_v2.py

# 4. Automated verification tests
pytest -v
```
