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
import scipy.sparse as sp_sp
import scipy.sparse.linalg as spla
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

    if certs.get("schema") != "pc-1357-certs/2":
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
    # Theorem 1(c) capacity-crossing uniqueness condition
    Cb_s, Cm_s, Cs_s, Tc_s, Tw_s, Tb_s = sp.symbols("C_b C_m C_s T_c T_w T_b", positive=True)
    pen_cb = sp.simplify(a * (1 / ((Cs_s * Tc_s + Cb_s * Tb_s) / (Cm_s + Cb_s)) - 1 / ((Cs_s * Tw_s + Cb_s * Tb_s) / (Cm_s + Cb_s))))
    pen_0 = sp.simplify(pen_cb.subs(Cb_s, 0))
    if sp.simplify(pen_0 - Cm_s * a * (Tw_s - Tc_s) / (Cs_s * Tc_s * Tw_s)) != 0:
        raise ValueError("Theorem 1(c) pen(0) identity failed")
    pen_0_w = Cm_v * flint.arb("4") * (Tw_v - Tc_v) / (Cs_v * Tc_v * Tw_v)
    mono_w = Cm_v * Tb_v * (Tc_v + Tw_v) - Cs_v * Tc_v * Tw_v
    uniq_live = bool(mono_w > 0 and flint.arb("0") < flint.arb("0.08") < pen_0_w)
    if uniq_live != t1["unique_crossing_guaranteed"]:
        raise ValueError("Theorem 1(c) unique_crossing_guaranteed mismatch")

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
        eps, 0, 4
    ).removeO()
    if sp.simplify(ser.coeff(eps, 1)) != 0:
        raise ValueError("Theorem 2 SymPy linear D_KL term nonzero")
    if sp.simplify(ser.coeff(eps, 2) - sp.Rational(1, 2) * (v1**2 / p1 + v2**2 / p2 + v3**2 / p3)) != 0:
        raise ValueError("Theorem 2 SymPy quadratic D_KL term mismatch")
    if sp.simplify(ser.coeff(eps, 3) + sp.Rational(1, 6) * (v1**3 / p1**2 + v2**3 / p2**2 + v3**3 / p3**2)) != 0:
        raise ValueError("Theorem 2 SymPy cubic D_KL term mismatch")
    if mp.mpf(t2["reversible_cross_23"]) > mp.mpf("1e-70"):
        raise ValueError("Theorem 2 reversible orthogonality failed")
    for tk in ["t=3", "t=10"]:
        dc = t2["dkl_checks"][tk]
        dkl_v = flint.arb(dc["dkl_true"])
        plhs = flint.arb(dc["pinsker_lhs"])
        crhs = flint.arb(dc["chi2_rhs"])
        if not (plhs <= dkl_v <= crhs):
            raise ValueError(f"Theorem 2 Pinsker/chi2 bound violated at {tk}")
        if flint.arb(dc["eq30_printed_linear_rhs"]) > flint.arb("1e-70"):
            raise ValueError(f"Theorem 2 Eq.(30) linear sum not zero at {tk}")
        q2_v = flint.arb(dc["corrected_quadratic_lead"])
        c3_v = flint.arb(dc["cubic_lead"])
        q3_v = flint.arb(dc["quad_mode3"])
        if abs((dkl_v - q2_v - c3_v - q3_v) - flint.arb(dc["rem_after_quad2_cubic_quad3"])) > flint.arb("1e-25"):
            raise ValueError(f"Theorem 2 cubic remainder decomposition mismatch at {tk}")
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
    # Recompute SIGNED thermomajorization with exact equality tolerance for (0.05, 0.78) and counterexample
    eq_tol = mp.mpf("1e-65")
    z_ratios = [v2[i] / pi3[i] for i in range(3)]
    z_min, z_max = min(z_ratios), max(z_ratios)

    def check_tm_signed(r_val):
        bps = sorted(set(z_ratios + [r_val * z for z in z_ratios]))
        d1 = max(sum(abs(r_val * v2[i] - z * pi3[i]) for i in range(3)) - sum(abs(v2[i] - z * pi3[i]) for i in range(3)) for z in bps)
        d2 = max(sum(abs(v2[i] - z * pi3[i]) for i in range(3)) - sum(abs((1 / r_val) * v2[i] - z * pi3[i]) for i in range(3)) for z in bps)
        return bool(d1 <= eq_tol and d2 <= eq_tol), d1

    r_signed_005_078 = a2_3(mp.mpf("0.05")) / a2_3(mp.mpf("0.78"))
    tm_live, _ = check_tm_signed(r_signed_005_078)
    if not (r_signed_005_078 < 0):
        raise ValueError("Theorem 2 signed amplitude ratio must be negative")
    if tm_live != t2["thermomajorization_005_vs_078"]:
        raise ValueError("Theorem 2 thermomajorization flag mismatch")
    if not tm_live:
        raise ValueError("Theorem 2 signed thermomajorization (0.05, 0.78) must be True")

    cex = t2["thermomajorization_signed_counterexample"]
    r_cex = a2_3(mp.mpf("0.02")) / a2_3(mp.mpf(cex["Th"]))
    tm_cex_live, _ = check_tm_signed(r_cex)
    tm_cex_abs, _ = check_tm_signed(abs(r_cex))
    if tm_cex_live != cex["weak_holds"] or tm_cex_live is not False:
        raise ValueError("Theorem 2 signed thermomajorization counterexample mismatch")
    if tm_cex_abs != cex["unsigned_would_pass"] or tm_cex_abs is not True:
        raise ValueError("Theorem 2 unsigned thermomajorization check mismatch")

    # --- Theorem 3: Canonical thresholds, BW-S coexistence/spinodal/saddle/MFPT, 150-dps finite-N ---
    t3 = certs["theorem3_canonical_and_bws"]
    if t3["bc_tricritical_beta_J"] != 3:
        raise ValueError("Theorem 3 BC tricritical beta*J must be 3")
    # Independently re-derive BEG quartic coefficient directly from f(m, q)
    m_s, q_s, b_s, J_s, K_s, D_s, q0_s, q2_s = sp.symbols("m q beta J K Delta q0 q2", real=True)
    f_beg = (
        -J_s * m_s**2 / 2 - K_s * q_s**2 / 2 + D_s * q_s
        + (1 / b_s) * ((q_s + m_s) / 2 * sp.log((q_s + m_s) / 2) + (q_s - m_s) / 2 * sp.log((q_s - m_s) / 2) + (1 - q_s) * sp.log(1 - q_s))
    )
    fq_m2 = sp.simplify(sp.series(sp.diff(f_beg, q_s).subs(q_s, q0_s + q2_s * m_s**2), m_s, 0, 4).removeO().coeff(m_s, 2))
    q2_crit = sp.simplify(sp.solve(fq_m2, q2_s)[0].subs(b_s, 1 / (J_s * q0_s)))
    c4_ex = sp.factor(sp.series(sp.diff(f_beg, m_s).subs(q_s, q0_s + q2_crit * m_s**2).subs(b_s, 1 / (J_s * q0_s)), m_s, 0, 5).removeO().coeff(m_s, 3) / 4)
    k_var = sp.symbols("k", real=True)
    c4_fac = sp.simplify((3 * q0_s - 1) - 2 * (K_s / J_s) * (1 - q0_s))
    if sp.simplify(c4_ex - (J_s / (24 * q0_s**2)) * c4_fac / (1 - (K_s / J_s) * (1 - q0_s))) != 0:
        raise ValueError("Theorem 3 BEG c4 formula mismatch")
    if sp.solve(sp.Eq(c4_fac.subs({K_s: k_var * J_s, q0_s: 0}), 0), k_var)[0] != sp.Rational(-1, 2):
        raise ValueError("Theorem 3 BEG k_min symbolic derivation failed")
    if t3["beg_k_min_over_J_sympy"] != "-1/2":
        raise ValueError("Theorem 3 BEG Landau k_min must be -1/2")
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
    # Check BW-S Arb coexistence, true spinodal, strict convexity at T=1.50, and saddle S1 vs straight-path upper bound
    Tt_arb = flint.arb(t3["bws_arb_Tt"])
    if not (flint.arb("0.14") < Tt_arb < flint.arb("0.17")):
        raise ValueError("Theorem 3 BW-S T_t out of range")
    if not (flint.arb(t3["bws_arb_latent_heat"]) > flint.arb("0.5")):
        raise ValueError("Theorem 3 BW-S latent heat not strictly > 0.5")
    T_sp_beta = float(t3["bws_arb_T_sp_beta"])
    if not (0.15 < T_sp_beta < 0.17):
        raise ValueError("Theorem 3 BW-S beta spinodal out of range")
    if not (t3["bws_strict_convex_T_ge_J"] is True and float(t3["bws_T150_hess_min_eig"]) > 1.0):
        raise ValueError("Theorem 3 BW-S strict convexity check at T=1.50 failed")
    if not (flint.arb(t3["bws_arb_min_beta_excess_metastable"]) > 0):
        raise ValueError("Theorem 3 BW-S beta branch must be strictly metastable on (0, T_sp_beta)")
    df_s1 = flint.arb(t3["bws_arb_saddle_S1"]["df"])
    df_sp_up = flint.arb(t3["bws_arb_straight_path_upper"])
    if not (df_s1 > 0 and df_s1 < df_sp_up):
        raise ValueError("Theorem 3 BW-S saddle barrier must lie strictly below straight-path upper bound")
    if not (flint.arb(t3["bws_arb_saddle_S1"]["eigs"][0]) < 0 < flint.arb(t3["bws_arb_saddle_S1"]["eigs"][1])):
        raise ValueError("Theorem 3 BW-S saddle S1 must have index 1")
    # Independently recompute BW-S exact backward-Kolmogorov MFPT at N=24, 48 for p3 >= 0.50
    E_bws = np.array([0.0, 0.22, 1.30]); g_bws = np.array([1.0, 4.0, 5000.0]); J_bws = 0.50
    B_bws = np.array([[0.0, 2.0, 0.6], [2.0, 0.0, 3.2], [0.6, 3.2, 0.0]])
    G_bws = float(g_bws.sum()); lg_bws = np.log(g_bws)

    def live_bws_mfpt_05(N_val: int):
        sts, imap, ld, En = [], {}, [], []
        lgN = math.lgamma(N_val + 1)
        for a_ in range(N_val + 1):
            for b_ in range(N_val + 1 - a_):
                c_ = N_val - a_ - b_
                imap[(a_, b_)] = len(sts); sts.append((a_, b_, c_))
                ld.append(lgN - math.lgamma(a_ + 1) - math.lgamma(b_ + 1) - math.lgamma(c_ + 1) + a_ * lg_bws[0] + b_ * lg_bws[1] + c_ * lg_bws[2])
                En.append(E_bws[0] * a_ + E_bws[1] * b_ + E_bws[2] * c_ - 0.5 * J_bws * (a_ * a_ + b_ * b_ + c_ * c_) / N_val)
        ld, En = np.array(ld), np.array(En); M_ = len(sts)
        tgt = np.array([c_ / N_val >= 0.5 - 1e-12 for (_, _, c_) in sts])
        nt = np.where(~tgt)[0]; nt_m = {int(k): i for i, k in enumerate(nt)}
        rows, cols, vals = [], [], []
        for k in nt:
            a_, b_, c_ = sts[k]; cnt = [a_, b_, c_]; i = nt_m[int(k)]; diag = 0.0
            for sf in range(3):
                if cnt[sf] == 0: continue
                for st in range(3):
                    if st == sf: continue
                    nc = [a_, b_, c_]; nc[sf] -= 1; nc[st] += 1; k2 = imap[(nc[0], nc[1])]
                    dE = En[k2] - En[k]
                    r = cnt[sf] * (g_bws[st] / G_bws) * math.exp(-B_bws[sf, st] / 0.60 - 0.5 * dE / 0.60)
                    diag -= r
                    if not tgt[k2]:
                        rows.append(i); cols.append(nt_m[k2]); vals.append(r)
            rows.append(i); cols.append(i); vals.append(diag)
        Q = sp_sp.csc_matrix((vals, (rows, cols)), shape=(len(nt), len(nt)))
        tau = np.zeros(M_); tau[nt] = spla.spsolve(Q, -np.ones(len(nt)))
        def pi_at(T0):
            lp = ld - En / T0; lp -= lp.max(); w = np.exp(lp); return w / w.sum()
        return float(pi_at(0.085) @ tau), float(pi_at(0.148) @ tau)

    mf24_c, mf24_w = live_bws_mfpt_05(24)
    mf48_c, mf48_w = live_bws_mfpt_05(48)
    s24 = t3["bws_exact_mfpt"]["N24"]["thresholds"]["p3>=0.50"]
    s48 = t3["bws_exact_mfpt"]["N48"]["thresholds"]["p3>=0.50"]
    if max(abs(mf24_c - s24["mfpt_c"]), abs(mf24_w - s24["mfpt_w"])) > 1e-8:
        raise ValueError("Theorem 3 BW-S N=24 MFPT mismatch")
    if max(abs(mf48_c - s48["mfpt_c"]), abs(mf48_w - s48["mfpt_w"])) > 1e-8:
        raise ValueError("Theorem 3 BW-S N=48 MFPT mismatch")
    if not (mf24_c < mf24_w and mf48_c < mf48_w):
        raise ValueError("Theorem 3 BW-S MFPT cold-faster ordering failed")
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

    # Check BW-A FSS detailed balance, residual, orthogonality, collapse at N=26, and independent SciPy N=12 & N=26 match
    bwa_fss = cpp["bwa_fss"]
    if len(bwa_fss) != 11 or [r["N"] for r in bwa_fss] != [6, 8, 10, 12, 16, 20, 22, 24, 25, 26, 28]:
        raise ValueError("Theorem 4 BW-A FSS must contain 11 system sizes (6..28)")
    for r in bwa_fss:
        if r["max_db_err"] > 1e-12:
            raise ValueError(f"Theorem 4 BW-A N={r['N']} DB error too large: {r['max_db_err']}")
        if r["max_res"] > 1e-11:
            raise ValueError(f"Theorem 4 BW-A N={r['N']} eig residual too large: {r['max_res']}")
        if r["max_orth"] > 1e-11:
            raise ValueError(f"Theorem 4 BW-A N={r['N']} eig orthogonality too large: {r['max_orth']}")
    bwa25 = next(r for r in bwa_fss if r["N"] == 25)
    bwa26 = next(r for r in bwa_fss if r["N"] == 26)
    bwa28 = next(r for r in bwa_fss if r["N"] == 28)
    if not bwa25["has_double_zero"] or bwa25["min_a2_near_coex"] >= 0.0:
        raise ValueError("Theorem 4 BW-A N=25 must still have double zero")
    if bwa26["has_double_zero"] or bwa26["min_a2_near_coex"] <= 0.0:
        raise ValueError("Theorem 4 BW-A N=26 double zero must collapse")
    if bwa28["has_double_zero"] or bwa28["min_a2_near_coex"] <= 0.0:
        raise ValueError("Theorem 4 BW-A N=28 double zero must stay collapsed")

    # Independent SciPy N=12 and N=26 checks (log-space overlap ratio)
    E_sp = np.array([0.0, 0.22, 0.60]); g_sp = np.array([1.0, 3.0, 30.0]); J_a = 0.80
    B_a = np.array([[0.0, 2.0, 0.8], [2.0, 0.0, 3.0], [0.8, 3.0, 0.0]])
    G_a = float(g_sp.sum()); lg_a = np.log(g_sp); Tb_a = 0.70

    def scipy_bwa_check(Nv: int):
        sts, imap, ld, En = [], {}, [], []
        lgN = math.lgamma(Nv + 1)
        for a_ in range(Nv + 1):
            for b_ in range(Nv + 1 - a_):
                c_ = Nv - a_ - b_
                imap[(a_, b_, c_)] = len(sts); sts.append((a_, b_, c_))
                ld.append(lgN - math.lgamma(a_ + 1) - math.lgamma(b_ + 1) - math.lgamma(c_ + 1) + a_ * lg_a[0] + b_ * lg_a[1] + c_ * lg_a[2])
                En.append(E_sp[0] * a_ + E_sp[1] * b_ + E_sp[2] * c_ - 0.5 * J_a * (a_ * a_ + b_ * b_ + c_ * c_) / Nv)
        ld, En = np.array(ld), np.array(En); M_ = len(sts); S_ = np.zeros((M_, M_))
        lp = ld - En / Tb_a; lp_s = lp - lp.max(); lZ = math.log(float(np.exp(lp_s).sum()))
        for k, (a_, b_, c_) in enumerate(sts):
            cnt = [a_, b_, c_]
            for sf in range(3):
                if cnt[sf] == 0: continue
                for st in range(3):
                    if st == sf: continue
                    nc = [a_, b_, c_]; nc[sf] -= 1; nc[st] += 1
                    k2 = imap[tuple(nc)]; dE = En[k2] - En[k]
                    rf = (cnt[sf] / Nv) * (g_sp[st] / G_a) * math.exp(-B_a[sf, st] / Tb_a - 0.5 * dE / Tb_a)
                    rb = (nc[st] / Nv) * (g_sp[sf] / G_a) * math.exp(-B_a[st, sf] / Tb_a + 0.5 * dE / Tb_a)
                    S_[k2, k] = math.sqrt(rf * rb); S_[k, k] -= rf
        ev_, evec_ = la.eigh(S_); o_ = np.argsort(-ev_); ev_, evec_ = ev_[o_], evec_[:, o_]
        s2_ = evec_[:, 1]
        if s2_[imap[(Nv, 0, 0)]] < 0: s2_ = -s2_
        def a2_of(T0):
            l0 = ld - En / T0; l0_s = l0 - l0.max(); lZ0 = math.log(float(np.exp(l0_s).sum()))
            lr = (l0_s - lZ0) - 0.5 * (lp_s - lZ)
            return float(np.sum(np.exp(np.clip(lr, -700, 700)) * s2_))
        min_coex = min(a2_of(float(T)) for T in np.linspace(0.14, 0.22, 81))
        return float(Nv * ev_[1]), min_coex

    l2_12, _ = scipy_bwa_check(12)
    bwa12 = next(r for r in bwa_fss if r["N"] == 12)
    diff_lam2 = abs(l2_12 - bwa12["N_lam2"])
    if diff_lam2 > 1e-11:
        raise ValueError(f"Theorem 4 SciPy vs C++ BW-A N=12 mismatch: {diff_lam2}")
    l2_26, min26_sp = scipy_bwa_check(26)
    if abs(l2_26 - bwa26["N_lam2"]) > 1e-10 or min26_sp <= 0.0:
        raise ValueError("Theorem 4 SciPy vs C++ BW-A N=26 collapse mismatch")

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

    # Check MC BW-S CTMC confirms inverse Mpemba ordering at late times (t=320) AND matches exact MFPT (p3>=0.5) within 5 SE
    mc = cpp["mc_bws_ctmc"]
    if not (mc["N24_l1c"][-1] < mc["N24_l1w"][-1] and mc["N48_l1c"][-1] < mc["N48_l1w"][-1]):
        raise ValueError("Theorem 4 MC BW-S CTMC failed to show late-time inverse Mpemba")
    if not (mc["ode_l1c"][-1] < mc["ode_l1w"][-1]):
        raise ValueError("Theorem 4 ODE BW-S failed to show late-time inverse Mpemba")
    for label, fpt_c, mf_ex in [("N24", mc["N24_fpt"], s24), ("N48", mc["N48_fpt"], s48)]:
        if abs(fpt_c["mfpt_05_c"] - mf_ex["mfpt_c"]) > 5.0 * fpt_c["se_05_c"]:
            raise ValueError(f"Theorem 4 {label} CTMC cold MFPT disagrees with exact solve")
        if abs(fpt_c["mfpt_05_w"] - mf_ex["mfpt_w"]) > 5.0 * fpt_c["se_05_w"]:
            raise ValueError(f"Theorem 4 {label} CTMC warm MFPT disagrees with exact solve")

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
        "beg_k_min_over_J": -0.5,
        "bwa_N12_scipy_diff": round(diff_lam2, 16),
        "bwa_N25_double_zero": bool(bwa25["has_double_zero"]),
        "bwa_N26_double_zero": bool(bwa26["has_double_zero"]),
        "bwa_max_db_err": max(r["max_db_err"] for r in bwa_fss),
        "bwa_max_res": max(r["max_res"] for r in bwa_fss),
        "bws_T_sm_nl": round(bws_mf["T_sm_nl"], 10),
        "bws_T_sp_beta": round(T_sp_beta, 10),
        "bws_Tt": round(bws_mf["Tt"], 10),
        "bws_latent_heat": round(float(flint.arb(t3["bws_arb_latent_heat"]).mid()), 10),
        "bws_mfpt_05_N24_c": round(mf24_c, 6),
        "bws_mfpt_05_N24_w": round(mf24_w, 6),
        "bws_mfpt_05_N48_c": round(mf48_c, 6),
        "bws_mfpt_05_N48_w": round(mf48_w, 6),
        "bws_ode_hit_05_c": round(bws_mf["ode_p3_hit_times"]["cold"][0], 5),
        "bws_ode_hit_05_w": round(bws_mf["ode_p3_hit_times"]["warm"][0], 5),
        "bws_pd_inv_hits": sum(1 for r in bws_pd if r["has_inv"]),
        "bws_pd_total": len(bws_pd),
        "bws_pd_zero_hits": sum(1 for r in bws_pd if r["T_sm_lin"] > 0),
        "bws_rk4_dt_err": bws_mf["rk4_dt_err"],
        "bws_saddle_barrier": round(float(df_s1.mid()), 10),
        "bws_straight_path_upper": round(float(df_sp_up.mid()), 10),
        "bws_strict_convex_T_ge_J": bool(t3["bws_strict_convex_T_ge_J"]),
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
        "t1_unique_cb_guaranteed": bool(uniq_live),
        "t2_tm_005_078_signed": bool(tm_live),
        "t2_tm_neg_cex_weak": bool(tm_cex_live),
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
