# PC-1357 — Inverse Mpemba Effect Across First-Order Phase Transitions

Partial result for [Physics Commons PC-1357](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1357) (*Existence and realization of an inverse Mpemba effect across a first-order phase transition*).

This contribution is **100% disjoint** from the prior accepted submission ([Issue #3824](https://github.com/OpenRSI-Foundation/physics-commons/issues/3824), custom 2D square-lattice kinetic-bottleneck Hamiltonian and first-passage probability bounds).

## Summary of Results (Theorems 1–5)

1. **Theorem 1 (Finite-bath Kramers no-go, retrograde reversal, and capacity-crossing conditions):** Proves strict $T_{\mathrm{eff}}(T_c) < T_{\mathrm{eff}}(T_w)$ and $\tau_{\mathrm{Kr}}(T_c) > \tau_{\mathrm{Kr}}(T_w)$ when $\Delta U > 0$, proves reversal for retrograde barriers $\Delta U < 0$ ($\Delta F = a - bT + cT^2$, $T_{\mathrm{rev}} = \sqrt{a/c}$), and gives exact monotonicity and threshold conditions ($0 < \ln R_0 < P(0)$) for a unique finite critical bath capacity $C_b^*$ (certified in 80-dps Arb: $C_b^* = 3.3771541057$).
2. **Theorem 2 (Discontinuous parity index, corrected $D_{\mathrm{KL}}$ expansion with cubic remainder, signed thermomajorization, and 1D Sturm–Liouville no-go):** Restricts $\mathcal{P}_{\mathrm{inv}}^{(-)} = \theta(-a_2(0^+,T_b)a_2(T_t^-,T_b))$ to isolated sign-changing zeros with nonzero one-sided limits; corrects Teza et al. (`arXiv:2502.01758v3`, PDF-printed Eq. (30)) to $\frac{1}{2}a_2^2 e^{2\lambda_2 t}\chi_2(v_2) - \frac{1}{6}a_2^3 e^{3\lambda_2 t}\sum_i v_{2,i}^3/\pi_{b,i}^2 + \frac{1}{2}a_3^2 e^{2\lambda_3 t}\chi_2(v_3) + \cdots$ (reversible orthogonality removes $e^{(\lambda_2+\lambda_3)t}$); corrects thermomajorization to signed amplitude ratio $r$ with proper equality handling ($(0.05,0.78)$ is `True`; separate $r=-0.95$ pair genuinely fails despite $|a_2(T_c)| < |a_2(T_h)|$); proves Chebyshev-covariance no-go for strictly increasing 1D potentials.
3. **Theorem 3 (Canonical thresholds, `BW-S` exact MFPTs/spinodals/saddle, and `BW-A` collapse at $N=26$):** Derives the BEG quartic coefficient directly from $f(m,q)$ ($3q_0-1-2(K/J)(1-q_0)=0$, $K_{\min}/J=-1/2$), Blume–Capel ($\Delta_{\mathrm{tc}}/J=\frac{2}{3}\ln 2$), and mean-field $q$-state Potts coexistence ($q=3,4,5,10$). For `BW-S` ($T_t\approx 0.1526324425$), certifies the true $\beta$-spinodal $T_{\mathrm{sp},\beta}\approx 0.1583761164$ (strict convexity for $T\ge J=0.50$ excludes any second minimum at $T=1.50$), the exact index-1 saddle barrier $\Delta f_{S_1}^\ddagger \approx 0.0142675535$ (vs. straight-line path upper bound `0.0191901329`), exact backward-Kolmogorov MFPTs to $p_3\ge 0.50$ ($N=24$: `6.5694` vs `43.0564`, $6.55\times$; $N=48$: `6.6644` vs `12.1648`, $1.83\times$; medians `6.3851` vs `6.5564` at $N=24$, `6.5705` vs `6.4306` at $N=48$; Kurtz ODE hits $p_3=0.50$ at `6.7620` cold vs `6.6091` warm, with cold overtaking by $p_3=0.75$ and hitting $0.98$ $11.3\times$ faster), Kurtz ODE shooting ($T_0^{\mathrm{SM,nl}}\approx 0.0943034357$), and sampled 150-dps spectra ($N=4,6,8$; no unproven all-$N$ claim). In `BW-A`, the double-zero window persists through $N=25$ and collapses completely at $N=26$ (no asymptotic power-law extrapolation).
4. **Theorem 4 (Zero-dependency ISO C++17 solver):** `cpp/mpemba_fo_solver.cpp` (`g++ -O3 -std=c++17 -Wall -Wextra -Werror`) certifies exact `BW-A` spectra ($N=6\dots 28$, $\max\|Sv-\lambda v\|_\infty \le 7.24\times 10^{-20}$, SciPy match at $N=12, 25, 26$), 1D Fokker–Planck triple-well coexistence (`16/32` strong zeros) vs. monotone control, `16/16` monotone canonical spin runs, paired microscopic `BW-S` Gillespie CTMC ensembles with uncensored FPTs matching exact backward-Kolmogorov MFPTs within $\le 1.35\sigma$, and honest negative controls on 2D 10-state Potts and 2D Blume–Capel lattices.
5. **Theorem 5 (Primary-source audit):** `7` `checked_by_calculation` entries (`3` discrepancies flagged dynamically; zero hardcoded booleans) and `7` `manual_reading_only` citations, using exclusively PDF-printed equation numbers.

## Verification

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 -B tamper_test.py
```

`verify.sh` verifies `manifest.json` SHA-256 digests (`pc-manifest/1`), refuses `python3 -O`/`-OO`/`PYTHONOPTIMIZE=1`, recompiles `cpp/mpemba_fo_solver.cpp` live and compares against `data/cpp_results.json`, independently recomputes all SymPy/Arb/`mpmath`/SciPy/sparse-MFPT checks for Theorems 1–5, and emits a deterministic `SUMMARY_JSON=...` line matching `check_output.txt`.

## Contents

- `proof.md` — complete proofs, hypotheses, and honest scopes for Theorems 1–5
- `sources.md` — PDF-printed primary-source references and disjointness note
- `log.md` — research, revision-1 corrections, debugging, and verification log
- `cpp/mpemba_fo_solver.cpp` — zero-dependency ISO C++17 solver
- `generate_certificates.py` — SymPy + 80/150-dps Arb/`mpmath` + exact sparse-MFPT certificate generator
- `verify.py`, `verify.sh` — independent live verifier
- `tamper_test.py` — 28 adversarial tamper tests
- `data/cpp_results.json`, `data/certificates.json` — certified outputs
- `manifest.json` — SHA-256 file integrity manifest (`pc-manifest/1`)
- `check_output.txt`, `summary.json` — canonical verification output
- `trace/events.jsonl` — redacted research tool trajectory (`pc-trace/1`)
- `LICENSE` — Apache-2.0 (code) and CC BY 4.0 (text/data)
