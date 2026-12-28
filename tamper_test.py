#!/usr/bin/env python3
"""28 adversarial tamper tests for PC-1357 (every test mutates real data/code/manifest)."""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent


def rebuild_manifest(root: Path) -> None:
    files = {}
    for p in sorted(root.rglob("*")):
        if not p.is_file() or ".git" in p.parts or p.name == "manifest.json":
            continue
        if p.suffix == ".pyc" or "__pycache__" in p.parts:
            continue
        raw = p.read_bytes()
        files[str(p.relative_to(root))] = {"bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()}
    data = {"schema": "pc-manifest/1", "problem": "PC-001357", "files": files}
    (root / "manifest.json").write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def run_verify(root: Path, flags=None, opt=False, env_extra=None):
    cmd = ["python3", "-B"]
    if opt:
        cmd.append("-O")
    cmd.append(str(root / "verify.py"))
    if flags:
        cmd.extend(flags)
    env = os.environ.copy()
    if env_extra:
        env.update(env_extra)
    return subprocess.run(cmd, cwd=str(root), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)


def edit_json(path: Path, fn):
    d = json.loads(path.read_text(encoding="utf-8"))
    fn(d)
    path.write_text(json.dumps(d, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def main():
    tests = []

    def add(name, mutate, expect_substr, flags=None, opt=False, re_manifest=False, env_extra=None):
        tests.append((name, mutate, expect_substr, flags or ["--check-manifest"], opt, re_manifest, env_extra))

    # 1. -O refusal
    add("01_python_O_refused", lambda r: None, "Optimized Python (-O / -OO) is refused", flags=[], opt=True)
    # 2. manifest missing
    add("02_manifest_missing", lambda r: (r / "manifest.json").unlink(), "manifest.json missing")
    # 3. manifest bad schema
    add("03_manifest_bad_schema", lambda r: edit_json(r / "manifest.json", lambda d: d.__setitem__("schema", "bad/0")), "bad manifest schema")
    # 4. manifest bad problem id
    add("04_manifest_bad_problem", lambda r: edit_json(r / "manifest.json", lambda d: d.__setitem__("problem", "PC-999999")), "bad manifest problem")
    # 5. manifest unlisted extra file
    add("05_manifest_extra_file", lambda r: (r / "extra_sneaky.txt").write_text("x"), "unlisted file in repo")
    # 6. manifest missing file
    add("06_manifest_missing_file", lambda r: (r / "README.md").unlink() if (r / "README.md").exists() else (r / "sources.md").unlink(), "missing manifest file")
    # 7. manifest sha256 tamper
    add("07_manifest_sha256_tamper", lambda r: (r / "data" / "certificates.json").write_text((r / "data" / "certificates.json").read_text() + "\n"), "manifest byte mismatch")
    # 8. manifest wrong hash same byte count
    add("08_manifest_same_len_hash_tamper", lambda r: edit_json(r / "manifest.json", lambda d: d["files"]["verify.sh"].__setitem__("sha256", "0" * 64)), "manifest sha256 mismatch")
    # 9. hardcoded boolean key injected in certificates
    add("09_hardcoded_verified_key", lambda r: edit_json(r / "data" / "certificates.json", lambda d: d.__setitem__("verified", True)), "forbidden hardcoded boolean key", re_manifest=True)
    # 10. Theorem 1 std ratio tampered
    add("10_t1_std_ratio_tamper", lambda r: edit_json(r / "data" / "certificates.json", lambda d: d["theorem1_finite_bath"].__setitem__("std_barrier_tau_warm_over_cold", "1.25")), "Theorem 1 std_barrier ratio mismatch", re_manifest=True)
    # 11. Theorem 1 Cb_crit tampered
    add("11_t1_cb_crit_tamper", lambda r: edit_json(r / "data" / "certificates.json", lambda d: d["theorem1_finite_bath"].__setitem__("Cb_crit_for_R0_exp008", "9.99")), "Theorem 1 Cb_crit residual too large", re_manifest=True)
    # 12. Theorem 2 D_KL linear coeff tampered
    add("12_t2_dkl_linear_tamper", lambda r: edit_json(r / "data" / "certificates.json", lambda d: d["theorem2_dkl_and_parity"].__setitem__("sympy_dkl_linear_coeff", "v1")), "Theorem 2 linear D_KL coefficient must be 0", re_manifest=True)
    # 13. Theorem 2 3-state T_SM tampered
    add("13_t2_tsm_tamper", lambda r: edit_json(r / "data" / "certificates.json", lambda d: d["theorem2_dkl_and_parity"].__setitem__("three_state_T_sm", "0.30")), "Theorem 2 3-state T_SM residual too large", re_manifest=True)
    # 14. Theorem 2 thermomajorization flipped
    add("14_t2_thermomaj_tamper", lambda r: edit_json(r / "data" / "certificates.json", lambda d: d["theorem2_dkl_and_parity"].__setitem__("thermomajorization_005_vs_078", not d["theorem2_dkl_and_parity"]["thermomajorization_005_vs_078"])), "Theorem 2 thermomajorization flag mismatch", re_manifest=True)
    # 15. Theorem 3 BC tricritical beta*J tampered
    add("15_t3_bc_tricrit_tamper", lambda r: edit_json(r / "data" / "certificates.json", lambda d: d["theorem3_canonical_and_bws"].__setitem__("bc_tricritical_beta_J", 4)), "Theorem 3 BC tricritical beta*J must be 3", re_manifest=True)
    # 16. Theorem 3 BEG k_min tampered (must be -1/2, NOT legacy -1/5)
    add("16_t3_beg_kmin_tamper", lambda r: edit_json(r / "data" / "certificates.json", lambda d: d["theorem3_canonical_and_bws"].__setitem__("beg_k_min_over_J_sympy", "-1/5")), "Theorem 3 BEG Landau k_min must be -1/2", re_manifest=True)
    # 17. Theorem 3 BW-S beta metastability broken
    add("17_t3_bws_metastab_tamper", lambda r: edit_json(r / "data" / "certificates.json", lambda d: d["theorem3_canonical_and_bws"].__setitem__("bws_arb_min_beta_excess_metastable", "-0.01")), "Theorem 3 BW-S beta branch must be strictly metastable", re_manifest=True)
    # 18. Theorem 4 BW-A N=12 eigenvalue tampered
    add("18_t4_bwa12_eig_tamper", lambda r: edit_json(r / "data" / "cpp_results.json", lambda d: next(x for x in d["bwa_fss"] if x["N"] == 12).__setitem__("N_lam2", -0.12345)), "Theorem 4 SciPy vs C++ BW-A N=12 mismatch", re_manifest=True)
    # 19. Theorem 4 FP monotone No-Go broken
    add("19_t4_fp_mono_tamper", lambda r: edit_json(r / "data" / "cpp_results.json", lambda d: d["fp_monotone_control"].__setitem__("has_zero", True)), "Theorem 4 FP monotone control violated No-Go", re_manifest=True)
    # 20. Theorem 4 MC BW-S ordering flipped
    add("20_t4_mc_bws_flip", lambda r: edit_json(r / "data" / "cpp_results.json", lambda d: d["mc_bws_ctmc"]["N24_l1c"].__setitem__(-1, 9.9)), "Theorem 4 MC BW-S CTMC failed", re_manifest=True)
    # 21. Theorem 5 audit discrepancy flag flipped
    add("21_t5_audit_flag_flip", lambda r: edit_json(r / "data" / "certificates.json", lambda d: d["theorem5_audit"]["checked_by_calculation"][0].__setitem__("discrepancy_detected", False)), "Theorem 5 audit flag mismatch", re_manifest=True)
    # 22. Forbidden .pyc artifact detected
    add("22_pyc_forbidden", lambda r: (r / "stale.pyc").write_bytes(b"pyc"), "forbidden bytecode artifact present")
    # 23. PYTHONOPTIMIZE=1 refusal
    add("23_pythonoptimize_refused", lambda r: None, "Optimized Python (-O / -OO) is refused", flags=[], env_extra={"PYTHONOPTIMIZE": "1"})
    # 24. Theorem 2 signed thermomajorization counterexample flipped
    add("24_t2_tm_cex_flip", lambda r: edit_json(r / "data" / "certificates.json", lambda d: d["theorem2_dkl_and_parity"]["thermomajorization_signed_counterexample"].__setitem__("weak_holds", True)), "Theorem 2 signed thermomajorization counterexample mismatch", re_manifest=True)
    # 25. Theorem 3 BW-S spinodal tampered to bogus 1.50
    add("25_t3_bws_spinodal_tamper", lambda r: edit_json(r / "data" / "certificates.json", lambda d: d["theorem3_canonical_and_bws"].__setitem__("bws_arb_T_sp_beta", "1.50")), "Theorem 3 BW-S beta spinodal out of range", re_manifest=True)
    # 26. Theorem 3 BW-S saddle barrier replaced with straight-path upper bound
    add("26_t3_bws_saddle_tamper", lambda r: edit_json(r / "data" / "certificates.json", lambda d: d["theorem3_canonical_and_bws"]["bws_arb_saddle_S1"].__setitem__("df", "0.025")), "Theorem 3 BW-S saddle barrier must lie strictly below straight-path upper bound", re_manifest=True)
    # 27. Theorem 3 BW-S exact N=24 MFPT tampered
    add("27_t3_bws_mfpt_tamper", lambda r: edit_json(r / "data" / "certificates.json", lambda d: d["theorem3_canonical_and_bws"]["bws_exact_mfpt"]["N24"]["thresholds"]["p3>=0.50"].__setitem__("mfpt_w", 3.0)), "Theorem 3 BW-S N=24 MFPT mismatch", re_manifest=True)
    # 28. Theorem 4 BW-A N=26 collapse flipped
    add("28_t4_bwa26_collapse_flip", lambda r: edit_json(r / "data" / "cpp_results.json", lambda d: next(x for x in d["bwa_fss"] if x["N"] == 26).__setitem__("has_double_zero", True)), "Theorem 4 BW-A N=26 double zero must collapse", re_manifest=True)

    passed = 0
    for name, mutate, expect_substr, flags, opt, re_manifest, env_extra in tests:
        with tempfile.TemporaryDirectory(prefix=f"pc1357_t_{name}_") as td:
            root = Path(td) / "repo"
            shutil.copytree(REPO, root, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))
            mutate(root)
            if re_manifest:
                rebuild_manifest(root)
            res = run_verify(root, flags=flags, opt=opt, env_extra=env_extra)
            if res.returncode == 0:
                print(f"FAIL {name}: unexpectedly exited 0")
                sys.exit(1)
            combined = (res.stdout or "") + (res.stderr or "")
            if expect_substr not in combined:
                print(f"FAIL {name}: missing {expect_substr!r}; got:\n{combined[:500]}")
                sys.exit(1)
            passed += 1
            print(f"REJECTED {name}")
    print(f"TAMPER_TESTS_REJECTED={passed}/{len(tests)}")


if __name__ == "__main__":
    main()
