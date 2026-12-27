#!/usr/bin/env python3
"""Independent verifier for PC-1357: Inverse Mpemba effect across first-order phase transitions."""
if not __debug__:
    import sys
    sys.stderr.write("Optimized Python (-O / -OO) is refused\n")
    sys.exit(1)

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import flint
import mpmath as mp
import numpy as np
import scipy.linalg as la
import sympy as sp

REPO = Path(__file__).resolve().parent


def check_manifest(repo: Path) -> int:
    mpath = repo / "manifest.json"
    if not mpath.exists():
        raise ValueError("manifest.json missing")
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    if manifest.get("schema") != "pc-manifest/1":
        raise ValueError(f"bad manifest schema: {manifest.get('schema')}")
    if manifest.get("problem") != "PC-001357":
        raise ValueError(f"bad manifest problem: {manifest.get('problem')}")
    files = manifest.get("files")
    if not isinstance(files, dict) or not files:
        raise ValueError("manifest files map missing or empty")

    actual = set()
    for p in sorted(repo.rglob("*")):
        if not p.is_file():
            continue
        rel = str(p.relative_to(repo))
        if ".git" in p.parts or rel == "manifest.json":
            continue
        if p.suffix == ".pyc" or "__pycache__" in p.parts:
            raise ValueError(f"forbidden bytecode artifact present: {rel}")
        actual.add(rel)

    listed = set(files.keys())
    extra = sorted(actual - listed)
    missing = sorted(listed - actual)
    if extra:
        raise ValueError(f"unlisted file in repo: {extra[0]}")
    if missing:
        raise ValueError(f"missing manifest file: {missing[0]}")

    for rel, meta in sorted(files.items()):
        raw = (repo / rel).read_bytes()
        if len(raw) != meta["bytes"]:
            raise ValueError(f"manifest byte mismatch for {rel}: {len(raw)} != {meta['bytes']}")
        digest = hashlib.sha256(raw).hexdigest()
        if digest != meta["sha256"]:
            raise ValueError(f"manifest sha256 mismatch for {rel}")
    return len(files)


def compare_json_nums(a, b, path="root", abs_tol=1e-10, rel_tol=1e-9):
    if isinstance(a, bool) or isinstance(b, bool):
        if a != b:
            raise ValueError(f"C++ live mismatch at {path}: {a} != {b}")
        return
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if math.isnan(a) or math.isnan(b):
            raise ValueError(f"C++ live NaN at {path}")
        diff = abs(float(a) - float(b))
        scale = max(1.0, abs(float(a)), abs(float(b)))
        # Tolerate tiny cross-host libm differences for MC vs exact spectra
        tol = max(abs_tol, rel_tol * scale)
        if diff > tol:
            raise ValueError(f"C++ live numeric mismatch at {path}: {a} vs {b} (diff={diff:.3e})")
        return
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            raise ValueError(f"C++ live length mismatch at {path}: {len(a)} != {len(b)}")
        for i, (x, y) in enumerate(zip(a, b)):
            compare_json_nums(x, y, f"{path}[{i}]", abs_tol=abs_tol, rel_tol=rel_tol)
        return
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a.keys()) != set(b.keys()):
            raise ValueError(f"C++ live key mismatch at {path}")
        for k in sorted(a.keys()):
            compare_json_nums(a[k], b[k], f"{path}.{k}", abs_tol=abs_tol, rel_tol=rel_tol)
        return
    if a != b:
        raise ValueError(f"C++ live value mismatch at {path}: {a!r} != {b!r}")


def run_cpp_live_check(repo: Path, stored_cpp: dict) -> bool:
    src = repo / "cpp" / "mpemba_fo_solver.cpp"
    if not src.exists():
        raise ValueError("cpp/mpemba_fo_solver.cpp missing")
    with tempfile.TemporaryDirectory(prefix="pc1357_cpp_") as td:
        exe = Path(td) / "mpemba_fo_solver"
        comp = subprocess.run(
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror", str(src), "-o", str(exe)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        if comp.returncode != 0:
            raise ValueError(f"C++17 compile failed: {comp.stderr[:400]}")
        run = subprocess.run(
            [str(exe)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        if run.returncode != 0:
            raise ValueError(f"C++17 execution failed: {run.stderr[:400]}")
        live_cpp = json.loads(run.stdout)
    compare_json_nums(live_cpp, stored_cpp, abs_tol=1e-10, rel_tol=1e-9)
    return True


def verify_no_hardcoded_audit_booleans(obj, path="certificates"):
    forbidden = {"verified", "confirmed", "is_verified", "is_confirmed", "passed_audit"}
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k.lower() in forbidden:
                raise ValueError(f"forbidden hardcoded boolean key {k!r} at {path}")
            verify_no_hardcoded_audit_booleans(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, item in enumerate(obj):
            verify_no_hardcoded_audit_booleans(item, f"{path}[{i}]")


def run_verification(certs: dict, cpp: dict, check_manifest_flag: bool = False, run_cpp_live: bool = False) -> dict:
    assert __debug__, "asserts must be active"
    flint.ctx.dps = 80
    mp.mp.dps = 80

    if certs.get("schema") != "pc-1357-certs/1":
        raise ValueError(f"bad certs schema: {certs.get('schema')}")
    verify_no_hardcoded_audit_booleans(certs)

    manifest_ok = 0
    if check_manifest_flag:
        manifest_ok = check_manifest(REPO)

    cpp_live_ok = False
    if run_cpp_live:
        cpp_live_ok = run_cpp_live_check(REPO, cpp)

    # --- Theorem 1: Finite-bath Kramers no-go & retrograde reversal ---
    t1 = certs["theorem1_finite_bath"]
    T, a, b, c = sp.symbols("T a b c", positive=True)
    dU_expr = sp.simplify(-T**2 * sp.diff((a - b * T + c * T**2) / T, T))
    if sp.simplify(dU_expr - (a - c * T**2)) != 0:
        raise ValueError("Theorem 1 symbolic dU identity failed")
    Cs_v, Cm_v, Cb_v = flint.arb("1"), flint.arb("1"), flint.arb("20")
    Tc_v, Tw_v, Tb_v = flint.arb("1.2"), flint.arb("1.5"), flint.arb("2.0")
    Tec = (Cs_v * Tc_v + Cb_v * Tb_v) / (Cm_v + Cb_v)
    Tew = (Cs_v * Tw_v + Cb_v * Tb_v) / (Cm_v + Cb_v)
    if not (Tec < Tew):
        raise ValueError("Theorem 1 finite-bath ordering violated")
    std_ratio = ((flint.arb("4") - Tew) / Tew).exp() / ((flint.arb("4") - Tec) / Tec).exp()
    ret_ratio = ((flint.arb("1") - 4 * Tew + Tew**2) / Tew).exp() / ((flint.arb("1") - 4 * Tec + Tec**2) / Tec).exp()
    if abs(std_ratio - flint.arb(t1["std_barrier_tau_warm_over_cold"])) > flint.arb("1e-18"):
        raise ValueError("Theorem 1 std_barrier ratio mismatch")
    if abs(ret_ratio - flint.arb(t1["retrograde_barrier_tau_warm_over_cold"])) > flint.arb("1e-18"):
        raise ValueError("Theorem 1 retrograde_barrier ratio mismatch")
    if not (std_ratio < 1 and ret_ratio > 1):
        raise ValueError("Theorem 1 no-go/reversal signs violated")
    cb_crit = flint.arb(t1["Cb_crit_for_R0_exp008"])
    tec_c = (Cs_v * Tc_v + cb_crit * Tb_v) / (Cm_v + cb_crit)
    tew_c = (Cs_v * Tw_v + cb_crit * Tb_v) / (Cm_v + cb_crit)
    if abs(flint.arb("4") / tec_c - flint.arb("4") / tew_c - flint.arb("0.08")) > flint.arb("1e-18"):
        raise ValueError("Theorem 1 Cb_crit residual too large")

    # --- Theorem 2: D_KL quadratic expansion, Pinsker/chi2, 3-state T_SM & thermomajorization ---
    t2 = certs["theorem2_dkl_and_parity"]
    if t2["sympy_dkl_linear_coeff"] != "0":
        raise ValueError("Theorem 2 linear D_KL coefficient must be 0")
    p1, p2, p3, v1, v2, eps = sp.symbols("p1 p2 p3 v1 v2 eps", real=True)
    v3 = -v1 - v2
    ser = sp.series(
        (p1 + eps * v1) * sp.log((p1 + eps * v1) / p1)
        + (p2 + eps * v2) * sp.log((p2 + eps * v2) / p2)
        + (p3 + eps * v3) * sp.log((p3 + eps * v3) / p3),
        eps, 0, 3
    ).removeO()
    if sp.simplify(ser.coeff(eps, 1)) != 0:
        raise ValueError("Theorem 2 SymPy linear D_KL term nonzero")
    if sp.simplify(ser.coeff(eps, 2) - sp.Rational(1, 2) * (v1**2 / p1 + v2**2 / p2 + v3**2 / p3)) != 0:
        raise ValueError("Theorem 2 SymPy quadratic D_KL term mismatch")
    for tk in ["t=3", "t=10"]:
        dc = t2["dkl_checks"][tk]
        dkl_v = flint.arb(dc["dkl_true"])
        plhs = flint.arb(dc["pinsker_lhs"])
        crhs = flint.arb(dc["chi2_rhs"])
        if not (plhs <= dkl_v <= crhs):
            raise ValueError(f"Theorem 2 Pinsker/chi2 bound violated at {tk}")
        if flint.arb(dc["eq30_printed_linear_rhs"]) > flint.arb("1e-70"):
            raise ValueError(f"Theorem 2 Eq.(30) linear sum not zero at {tk}")
    # Independently recompute 3-state a2(0.30), a2(0.78), and T_SM in 80-dps mpmath
    E3 = [mp.mpf("0"), mp.mpf("0.1"), mp.mpf("1")]
    B3 = [[mp.mpf("0"), mp.mpf("2"), mp.mpf("1.01")], [mp.mpf("2"), mp.mpf("0"), mp.mpf("10")], [mp.mpf("1.01"), mp.mpf("10"), mp.mpf("0")]]
    Tb3 = mp.mpf("10")
    ws3 = [mp.exp(-e / Tb3) for e in E3]
    pi3 = [w / sum(ws3) for w in ws3]
    W3 = [[mp.mpf("0")] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            if i != j:
                W3[i][j] = mp.exp(-(B3[i][j] - E3[j]) / Tb3)
    for j in range(3):
        W3[j][j] = -(W3[(j + 1) % 3][j] + W3[(j + 2) % 3][j])
    S3 = mp.matrix([[W3[i][j] * mp.sqrt(pi3[j] / pi3[i]) for j in range(3)] for i in range(3)])
    ev3, evec3 = mp.eigh(S3)
    ord3 = sorted(range(3), key=lambda k: -ev3[k])
    s2 = [evec3[i, ord3[1]] for i in range(3)]
    u2 = [s2[i] / mp.sqrt(pi3[i]) for i in range(3)]
    v2 = [s2[i] * mp.sqrt(pi3[i]) for i in range(3)]

    def a2_3(T0):
        w = [mp.exp(-e / T0) for e in E3]
        return sum((w[i] / sum(w)) * u2[i] for i in range(3))

    if a2_3(mp.mpf("0.02")) < 0:
        s2 = [-x for x in s2]; u2 = [-x for x in u2]; v2 = [-x for x in v2]
    tsm3 = mp.mpf(t2["three_state_T_sm"])
    if abs(a2_3(tsm3)) > mp.mpf("1e-18"):
        raise ValueError("Theorem 2 3-state T_SM residual too large")
    if abs(abs(a2_3(mp.mpf("0.30"))) - abs(mp.mpf(t2["a2_030"]))) > mp.mpf("1e-15"):
        raise ValueError("Theorem 2 a2_030 mismatch")
    if abs(abs(a2_3(mp.mpf("0.78"))) - abs(mp.mpf(t2["a2_078"]))) > mp.mpf("1e-15"):
        raise ValueError("Theorem 2 a2_078 mismatch")
    if not (abs(a2_3(mp.mpf("0.30"))) > abs(a2_3(mp.mpf("0.78")))):
        raise ValueError("Theorem 2 Lu-Raz parameter discrepancy failed")
    # Recompute thermomajorization for (0.05, 0.78)
    r_fs = abs(a2_3(mp.mpf("0.05")) / a2_3(mp.mpf("0.78")))
    tm_live = True
    for z in [v2[i] / pi3[i] for i in range(3)]:
        l_ = sum(abs(r_fs * v2[i] - z * pi3[i]) for i in range(3))
        m_ = sum(abs(v2[i] - z * pi3[i]) for i in range(3))
        u_ = sum(abs((1 / r_fs) * v2[i] - z * pi3[i]) for i in range(3))
        if not (l_ <= m_ <= u_):
            tm_live = False
    if tm_live != t2["thermomajorization_005_vs_078"]:
        raise ValueError("Theorem 2 thermomajorization flag mismatch")

    # --- Theorem 3: Canonical thresholds, BW-S coexistence/barrier/metastability, 150-dps finite-N ---
    t3 = certs["theorem3_canonical_and_bws"]
    if t3["bc_tricritical_beta_J"] != 3:
        raise ValueError("Theorem 3 BC tricritical beta*J must be 3")
    if t3["beg_k_min_over_J_sympy"] != "-1/5":
        raise ValueError("Theorem 3 BEG Landau k_min must be -1/5")
    dtc_ref = flint.arb(2).log() * flint.arb(2) / flint.arb(3)
    if abs(flint.arb(t3["bc_tricritical_Delta_over_J_arb"]) - dtc_ref) > flint.arb("1e-20"):
        raise ValueError("Theorem 3 BC tricritical Delta/J mismatch")
    for q_int in [3, 4, 5, 10]:
        pe = t3["mf_potts_exact"][f"q={q_int}"]
        q = flint.arb(q_int)
        bt_ref = flint.arb(2) * (q - 1) / (q - 2) * (q - 1).log()
        if abs(flint.arb(pe["beta_t_J"]) - bt_ref) > flint.arb("1e-18"):
            raise ValueError(f"Theorem 3 MF Potts beta_t mismatch for q={q_int}")
        if flint.arb(pe["f_diff_err"]) > flint.arb("1e-60"):
            raise ValueError(f"Theorem 3 MF Potts free-energy error too large for q={q_int}")
    # Check BW-S Arb coexistence
    Tt_arb = flint.arb(t3["bws_arb_Tt"])
    if not (flint.arb("0.14") < Tt_arb < flint.arb("0.17")):
        raise ValueError("Theorem 3 BW-S T_t out of range")
    if not (flint.arb(t3["bws_arb_latent_heat"]) > flint.arb("0.5")):
        raise ValueError("Theorem 3 BW-S latent heat not strictly > 0.5")
    if not (flint.arb(t3["bws_arb_barrier_height"]) > 0):
        raise ValueError("Theorem 3 BW-S barrier height must be positive")
    if not (flint.arb(t3["bws_arb_min_beta_excess"]) > 0):
        raise ValueError("Theorem 3 BW-S beta branch must be strictly metastable")
    # Verify BW-S 150-dps finite-N zeros strictly below T_t
    bws_fn = t3["bws_exact_150dps_finite_N"]
    if len(bws_fn) != 3 or [r["N"] for r in bws_fn] != [4, 6, 8]:
        raise ValueError("Theorem 3 BW-S finite-N list must cover N=4,6,8")
    for r in bws_fn:
        if float(r["a2_002"]) * float(r["a2_0145"]) >= 0.0:
            raise ValueError(f"Theorem 3 BW-S N={r['N']} missing sign flip")
        if not (0.04 < float(r["T_sm"]) < float(Tt_arb.mid())):
            raise ValueError(f"Theorem 3 BW-S N={r['N']} T_sm not below T_t")

    # --- Theorem 4: C++17 spectral, FP, canonical spin, and MC checks ---
    bws_mf = cpp["bws_mf"]
    if abs(bws_mf["Tt"] - float(Tt_arb.mid())) > 1e-6:
        raise ValueError("Theorem 4 C++ BW-S T_t disagrees with Arb")
    if not (0.04 < bws_mf["T_sm_nl"] < bws_mf["Tt"] < bws_mf["Tb"]):
        raise ValueError("Theorem 4 BW-S nonlinear T_sm ordering violated")
    if bws_mf["rk4_dt_err"] > 1e-6:
        raise ValueError("Theorem 4 BW-S RK4 dt-refinement error too large")
    for nm in ["t_l1", "t_kl", "t_chi2"]:
        if bws_mf["strong_cross_vs_0148"][nm] <= 0.0:
            raise ValueError(f"Theorem 4 BW-S strong crossing missing for {nm}")
    if bws_mf["cold005_cross_vs_0148"]["t_l1"] <= 0.0:
        raise ValueError("Theorem 4 BW-S weak inverse crossing missing")

    # Check BW-A FSS detailed balance, residual, orthogonality, and independent SciPy N=12 match
    bwa_fss = cpp["bwa_fss"]
    if len(bwa_fss) != 7:
        raise ValueError("Theorem 4 BW-A FSS must contain 7 system sizes")
    for r in bwa_fss:
        if r["max_db_err"] > 1e-12:
            raise ValueError(f"Theorem 4 BW-A N={r['N']} DB error too large: {r['max_db_err']}")
        if r["max_res"] > 1e-11:
            raise ValueError(f"Theorem 4 BW-A N={r['N']} eig residual too large: {r['max_res']}")
        if r["max_orth"] > 1e-11:
            raise ValueError(f"Theorem 4 BW-A N={r['N']} eig orthogonality too large: {r['max_orth']}")
    # Independent SciPy N=12 check
    E_sp = np.array([0.0, 0.22, 0.60]); g_sp = np.array([1.0, 3.0, 30.0]); J_a = 0.80
    B_a = np.array([[0.0, 2.0, 0.8], [2.0, 0.0, 3.0], [0.8, 3.0, 0.0]])
    G_a = float(g_sp.sum()); lg_a = np.log(g_sp); N12 = 12; Tb_a = 0.70
    sts, imap, ld, En = [], {}, [], []
    lgN = math.lgamma(N12 + 1)
    for a_ in range(N12 + 1):
        for b_ in range(N12 + 1 - a_):
            c_ = N12 - a_ - b_
            imap[(a_, b_, c_)] = len(sts); sts.append((a_, b_, c_))
            ld.append(lgN - math.lgamma(a_ + 1) - math.lgamma(b_ + 1) - math.lgamma(c_ + 1) + a_ * lg_a[0] + b_ * lg_a[1] + c_ * lg_a[2])
            En.append(E_sp[0] * a_ + E_sp[1] * b_ + E_sp[2] * c_ - 0.5 * J_a * (a_ * a_ + b_ * b_ + c_ * c_) / N12)
    M12 = len(sts); S12 = np.zeros((M12, M12))
    for k, (a_, b_, c_) in enumerate(sts):
        cnt = [a_, b_, c_]
        for sf in range(3):
            if cnt[sf] == 0: continue
            for st in range(3):
                if st == sf: continue
                nc = [a_, b_, c_]; nc[sf] -= 1; nc[st] += 1
                k2 = imap[tuple(nc)]; dE = En[k2] - En[k]
                rf = (cnt[sf] / N12) * (g_sp[st] / G_a) * math.exp(-B_a[sf, st] / Tb_a - 0.5 * dE / Tb_a)
                rb = (nc[st] / N12) * (g_sp[sf] / G_a) * math.exp(-B_a[st, sf] / Tb_a + 0.5 * dE / Tb_a)
                S12[k2, k] = math.sqrt(rf * rb); S12[k, k] -= rf
    ev12 = np.sort(la.eigvalsh(S12))[::-1]
    bwa12 = next(r for r in bwa_fss if r["N"] == 12)
    diff_lam2 = abs(N12 * float(ev12[1]) - bwa12["N_lam2"])
    if diff_lam2 > 1e-11:
        raise ValueError(f"Theorem 4 SciPy vs C++ BW-A N=12 mismatch: {diff_lam2}")

    # FP checks
    if cpp["fp_monotone_control"]["has_zero"]:
        raise ValueError("Theorem 4 FP monotone control violated No-Go")
    if cpp["fp_monotone_control"]["max_res"] > 1e-10:
        raise ValueError("Theorem 4 FP monotone residual too large")
    fp_tw = cpp["fp_triple_well"]
    fp_cross_rows = [r for r in fp_tw if r["B12"] == 2.2 and r["Tb"] == 0.40]
    if len(fp_cross_rows) != 1 or not fp_cross_rows[0]["has_zero"]:
        raise ValueError("Theorem 4 FP triple-well B12=2.2 Tb=0.40 strong zero missing")
    for k in ["t_l1", "t_kl", "t_chi2"]:
        if fp_cross_rows[0][k] <= 0.0:
            raise ValueError(f"Theorem 4 FP triple-well missing {k} crossing")
    fp_max_res = max(r["max_res"] for r in fp_tw)
    if fp_max_res > 1e-10:
        raise ValueError(f"Theorem 4 FP max residual too large: {fp_max_res}")
    # Check canonical spin models: report exact count dynamically
    cspin = cpp["canonical_spin"]
    if len(cspin) != 16:
        raise ValueError("Theorem 4 canonical spin count mismatch")
    cspin_all_mono = all(r["mono_below_Tt"] for r in cspin)
    cspin_zeros = sum(1 for r in cspin if r["zero_below_Tt"])
    cspin_max_res = max(r["max_res"] for r in cspin)
    if cspin_max_res > 1e-10:
        raise ValueError("Theorem 4 canonical spin residual too large")

    # Check MC BW-S CTMC confirms inverse Mpemba ordering at late times (t=220 or 320)
    mc = cpp["mc_bws_ctmc"]
    if not (mc["N24_l1c"][-1] < mc["N24_l1w"][-1] and mc["N48_l1c"][-1] < mc["N48_l1w"][-1]):
        raise ValueError("Theorem 4 MC BW-S CTMC failed to show late-time inverse Mpemba")
    if not (mc["ode_l1c"][-1] < mc["ode_l1w"][-1]):
        raise ValueError("Theorem 4 ODE BW-S failed to show late-time inverse Mpemba")

    # --- Theorem 5: Primary-source audit (dynamic discrepancy checks) ---
    t5 = certs["theorem5_audit"]
    checks = t5["checked_by_calculation"]
    manual = t5["manual_reading_only"]
    if len(checks) != t5["n_checked"] or len(manual) != t5["n_manual"]:
        raise ValueError("Theorem 5 audit count mismatch")
    if len(checks) != 7 or len(manual) != 7:
        raise ValueError("Theorem 5 expected 7 checked_by_calculation and 7 manual_reading_only")
    for ch in checks:
        if ch["kind"] != "checked_by_calculation":
            raise ValueError(f"Theorem 5 bad audit kind: {ch['kind']}")
        err_key = "relative_error" if "relative_error" in ch else "abs_diff"
        dyn_flag = bool(float(ch[err_key]) > float(ch["tolerance"]))
        if dyn_flag != ch["discrepancy_detected"]:
            raise ValueError(f"Theorem 5 audit flag mismatch for {ch['id']}")
    n_disc = sum(1 for ch in checks if ch["discrepancy_detected"])
    if n_disc != t5["n_discrepancies"]:
        raise ValueError("Theorem 5 discrepancy count mismatch")

    bws_pd = bws_mf["phase_diagram"]
    fp_zeros = sum(1 for r in fp_tw if r["has_zero"])
    p10 = cpp["mc_2d_potts10_L16"]
    bc2d = cpp["mc_2d_blume_capel_L16"]
    return {
        "audit_checked_by_calculation": len(checks),
        "audit_discrepancies_flagged": n_disc,
        "audit_manual_reading_only": len(manual),
        "bc2d_e_crossed": bool(bc2d["e_crossed"]),
        "bc_tricritical_Delta_over_J": round(float(dtc_ref.mid()), 10),
        "beg_k_min_over_J": -0.2,
        "bwa_N12_scipy_diff": round(diff_lam2, 16),
        "bwa_max_db_err": max(r["max_db_err"] for r in bwa_fss),
        "bwa_max_res": max(r["max_res"] for r in bwa_fss),
        "bwa_window_slope": round(certs["theorem4_crosschecks"]["bwa_window_power_law_slope"], 6),
        "bws_Tt": round(bws_mf["Tt"], 10),
        "bws_T_sm_nl": round(bws_mf["T_sm_nl"], 10),
        "bws_barrier_height": round(float(flint.arb(t3["bws_arb_barrier_height"]).mid()), 10),
        "bws_latent_heat": round(float(flint.arb(t3["bws_arb_latent_heat"]).mid()), 10),
        "bws_min_beta_excess": round(float(flint.arb(t3["bws_arb_min_beta_excess"]).mid()), 10),
        "bws_pd_inv_hits": sum(1 for r in bws_pd if r["has_inv"]),
        "bws_pd_total": len(bws_pd),
        "bws_pd_zero_hits": sum(1 for r in bws_pd if r["T_sm_lin"] > 0),
        "bws_rk4_dt_err": bws_mf["rk4_dt_err"],
        "bws_strong_t_kl": round(bws_mf["strong_cross_vs_0148"]["t_kl"], 4),
        "bws_strong_t_l1": round(bws_mf["strong_cross_vs_0148"]["t_l1"], 4),
        "canonical_spin_all_mono": cspin_all_mono,
        "canonical_spin_runs": len(cspin),
        "canonical_spin_zeros": cspin_zeros,
        "cpp_live_recompiled": cpp_live_ok,
        "fp_max_res": fp_max_res,
        "fp_monotone_has_zero": bool(cpp["fp_monotone_control"]["has_zero"]),
        "fp_triple_well_runs": len(fp_tw),
        "fp_triple_well_zeros": fp_zeros,
        "lu_raz_T_sm": round(float(tsm3), 10),
        "manifest_files_ok": manifest_ok,
        "mc_bws_N24_late_inv": bool(mc["N24_l1c"][-1] < mc["N24_l1w"][-1]),
        "mc_bws_N48_late_inv": bool(mc["N48_l1c"][-1] < mc["N48_l1w"][-1]),
        "potts10_2d_e_crossed": bool(p10["e_crossed"]),
        "t1_retro_ratio": round(float(ret_ratio.mid()), 10),
        "t1_std_ratio": round(float(std_ratio.mid()), 10),
        "t2_thermomajorization": bool(tm_live),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check-manifest", action="store_true")
    parser.add_argument("--run-cpp-live", action="store_true")
    args = parser.parse_args()
    certs = json.loads((REPO / "data" / "certificates.json").read_text(encoding="utf-8"))
    cpp = json.loads((REPO / "data" / "cpp_results.json").read_text(encoding="utf-8"))
    summary = run_verification(certs, cpp, check_manifest_flag=args.check_manifest, run_cpp_live=args.run_cpp_live)
    print("PC-1357 VERIFICATION PASSED")
    for k in sorted(summary):
        print(f"  {k}: {summary[k]}")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
