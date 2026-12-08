"""
pytest verification suite for ARR-2026-0MHWPSFFX696C8KW v2
(Finite-Size Scaling of Petz Recovery and Conditional Mutual Information Lengths
 in the Transverse-Field Ising Model).
"""

import hashlib
import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES_PATH = ROOT / "results" / "tfim_petz_fss_v2_results.json"
CERT_PATH = ROOT / "results" / "zero_float_certificate_v2.json"
LEAN_PATH = ROOT / "lean" / "TfimPetzFssV2.lean"


def _load_no_bom(path: Path):
    raw = path.read_bytes()
    assert not raw.startswith(b"\xef\xbb\xbf"), f"UTF-8 BOM detected in {path.name}"
    return json.loads(raw.decode("utf-8"))


def test_json_artifacts_bom_free_and_present():
    res = _load_no_bom(RES_PATH)
    cert = _load_no_bom(CERT_PATH)
    assert res["metadata"]["paper_id"] == "ARR-2026-0MHWPSFFX696C8KW"
    assert res["metadata"]["version"] == "v2"
    assert cert["paper_id"] == "ARR-2026-0MHWPSFFX696C8KW"
    assert cert["all_pass"] is True


def test_zero_float_certificate_ast_sylvester_petz_sha_and_red_team():
    cert = _load_no_bom(CERT_PATH)
    assert cert["ast_audit"]["status"] == "ZERO_FLOAT_AST_CLEAN"
    assert cert["ast_audit"]["float_calls"] == 0
    assert cert["ast_audit"]["float_literals"] == 0
    assert cert["ast_audit"]["banned_imports"] == []
    assert cert["suite_D_red_team"]["caught"] == 24
    assert cert["suite_D_red_team"]["total"] == 24
    assert cert["suite_D_red_team"]["pass"] is True

    # Cryptographic MASTER_SHA256 verification
    expected_sha = cert["master_sha256"]
    body = {k: v for k, v in cert.items() if k != "master_sha256"}
    recomputed = hashlib.sha256(
        json.dumps(body, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    assert recomputed == expected_sha

    # Suite B: Z2 doublet crossover beta * Delta_tun crosses 1 between N=9 and N=10
    tun = cert["suite_B"]["tunneling_hx080"]
    bdt9 = float(tun["N9_hx080"]["beta_Delta_tun_dec"])
    bdt10 = float(tun["N10_hx080"]["beta_Delta_tun_dec"])
    assert bdt9 > 1.0 > bdt10
    assert cert["suite_B"]["p_odd_monotone_N8_to_N12"] is True

    # Suite C: Davis-Kahan-propagated explicit 8x8 3-qubit CPTP Petz recovery
    for key in ("petz_N3_hx080", "petz_N3_hx100"):
        c = cert["suite_C"][key]
        assert c["pass"] is True
        assert c["dk_propagated"] is True
        assert c["rhoBC_sqrt_verified_4x4"] is True
        assert c["tr_sigma_contains_one"] is True
        assert c["E_rec_bounds_ok"] is True
        assert c["sylvester_inertia"] == [1, 0, 7]


def test_spin_ed_vs_majorana_machine_precision_and_jrsww():
    res = _load_no_bom(RES_PATH)
    xc = res["crosscheck_spin_ed_vs_majorana"]
    assert len(xc) == 10
    max_cmi = max(r["abs_cmi_diff"] for r in xc)
    max_gap = max(r["abs_gap_diff"] for r in xc)
    assert max_cmi < 1e-13
    assert max_gap < 1e-14
    assert all(r["jrsww_ok_f2"] for r in xc)
    assert all(abs(r["tr_sigma_f2"] - 1.0) < 1e-12 for r in xc)


def test_v1_forensic_reproduction_and_beta12_thermal_saturation():
    res = _load_no_bom(RES_PATH)
    f9 = [r for r in res["v1_forensic_spin_ed_petz"] if r["N"] == 9][0]
    assert abs(f9["d_max_petz_3e3"] - 5.7280) < 0.005
    assert abs(f9["d_base080_petz_3e3"] - 5.31) < 0.01
    assert abs(f9["d_base080_petz_5e3"] - 4.66) < 0.01

    # Direct Spin-ED CPTP Petz reproduction of v1 Remark 3.1 N=9->10 drop at hx=0.80, eps=5e-3
    f10 = res["v1_forensic_petz_N10_base080"]
    assert abs(f10["d_petz_5e3"] - 4.54) < 0.01
    assert f10["d_petz_5e3"] < f9["d_base080_petz_5e3"]

    ts = res["thermal_saturation_beta12"]
    row256 = [r for r in ts if r["N"] == 256][0]
    assert abs(row256["kappa_local_d_rem_3e3"]) < 3e-11
    assert abs(row256["kappa_local_d_f2_3e3"]) < 3e-11
    assert abs(row256["xi_th_fit"] - 12.0 / math.pi) < 0.06


def test_conformal_fss_uncensored_kappa_one_nu_one_and_collapse():
    res = _load_no_bom(RES_PATH)
    fits = res["fss_fits"]
    for reg in ("beta_N", "beta_05N"):
        f = fits[reg]
        assert f["all_uncensored_1e2"] is True
        assert f["all_uncensored_5e3"] is True
        assert f["all_uncensored_3e3"] is True
        assert f["all_peaks_uncensored"] is True
        assert 0.97 < f["kappa_crit_3e3"] < 1.00
        assert 0.98 < f["kappa_peak"] < 1.00
        assert 0.95 < f["nu_eff"] < 1.12

    f0 = fits["T0"]
    assert f0["all_uncensored_1e2"] is True
    assert f0["all_peaks_uncensored"] is True
    assert 0.97 < f0["kappa_crit_1e2"] < 1.00
    assert 0.95 < f0["nu_eff"] < 1.05

    ca = res["collapse_audit"]
    assert ca["max_diff_128_256_T0"] < 5e-3
    assert ca["max_diff_128_256_betaN"] < 5e-3
    assert ca["max_diff_128_256_beta05N"] < 5e-3


def test_lean_source_has_zero_sorry_and_18_public_theorems():
    src = LEAN_PATH.read_text(encoding="utf-8")
    code_only = re.sub(r"/-.*?-/", "", src, flags=re.S)
    code_only = re.sub(r"--.*", "", code_only)
    assert "sorry" not in code_only
    assert "axiom " not in code_only
    public_thms = re.findall(r"^theorem ", code_only, flags=re.M)
    assert len(public_thms) == 18
