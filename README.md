# PC-1357 — Inverse Mpemba Effect Across First-Order Phase Transitions

Partial result for [Physics Commons PC-1357](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1357) (*Existence and realization of an inverse Mpemba effect across a first-order phase transition*).

This contribution is **100% disjoint** from the prior accepted submission ([Issue #3824](https://github.com/OpenRSI-Foundation/physics-commons/issues/3824), custom 2D square-lattice kinetic-bottleneck Hamiltonian and first-passage probability bounds).

## Summary of Results (Theorems 1–5)

1. **Theorem 1 (Finite-bath Kramers no-go, retrograde reversal, and competition bound):** Proves strict $T_{\mathrm{eff}}(T_c) < T_{\mathrm{eff}}(T_w)$ and $\tau_{\mathrm{Kr}}(T_c) > \tau_{\mathrm{Kr}}(T_w)$ when activation energy $\Delta U > 0$, proves reversal for retrograde barriers $\Delta U < 0$ (explicit $\Delta F = a - bT + cT^2$, $T_{\mathrm{rev}} = \sqrt{a/c}$), and certifies the exact critical bath capacity $C_b^*$ in 80-dps Arb.
2. **Theorem 2 (Discontinuous parity index, corrected $D_{\mathrm{KL}}$ asymptotic, and 1D Sturm–Liouville no-go):** Generalizes the parity index across a first-order discontinuity at $T_t < T_b$ via $\mathcal{P}_{\mathrm{inv}}^{(-)} = \theta(-a_2(0^+,T_b)a_2(T_t^-,T_b))$, corrects the vanishing printed linear RHS of Teza et al. (`arXiv:2502.01758v3`, PDF-printed Eq. (30)) to $\frac{1}{2}a_2^2 e^{2\lambda_2 t}\chi_2(v_2)$, and proves a Chebyshev-covariance monotonicity no-go for strictly increasing 1D potentials.
3. **Theorem 3 (Canonical thresholds and two-class scaling):** Certifies the Blume–Capel tricritical point ($\beta_{\mathrm{tc}}J=3$, $\Delta_{\mathrm{tc}}/J=\frac{2}{3}\ln 2$), the BEG quartic Landau boundary $K_{\min}/J = -1/5$, and mean-field $q$-state Potts coexistence ($q=3,4,5,10$). Constructs a microscopically reversible $G^N$-state 3-state Bragg–Williams polymorphic first-order model (`BW-S`: single transition $\alpha\leftrightarrow L$ at $T_t\approx 0.1526324425$, $\Delta p_3\approx 0.8268$, latent heat $\approx 1.0748$, barrier $\approx 0.01919$, strict $\beta$ metastability) exhibiting an $O(1)$-surviving strong inverse Mpemba zero ($T_0^{\mathrm{SM},\mathrm{nl}}\approx 0.0943034357 < T_t < T_b=0.60$, `30/30` $(T_b,B_{23})$ phase diagram, exact 150-dps finite-$N$ convergence for $N=4,6,8$), contrasted against coexistence-pinched `BW-A` ($N=6\dots 24$, slope $\approx -2.74$) and zero-barrier control `BW-E`.
4. **Theorem 4 (Zero-dependency ISO C++17 solver):** `cpp/mpemba_fo_solver.cpp` (`g++ -O3 -std=c++17 -Wall -Wextra -Werror`) certifies exact `BW-A` spectra ($\max\|Sv-\lambda v\|_\infty \le 5.65\times 10^{-20}$, SciPy match to $1.52\times 10^{-15}$), 1D Fokker–Planck triple-well coexistence (`16/32` strong zeros, exact $L_1/D_{\mathrm{KL}}/\chi^2$ crossings) vs monotone control, `16/16` monotone canonical single-interaction spin runs (BC, $q=3$ Potts, weakly repulsive BEG), paired microscopic `BW-S` Gillespie CTMC ensembles ($N=24,48$ showing $16.5\times$ and $6.0\times$ late-time inverse Mpemba separation), and honest negative controls on 2D 10-state Potts and 2D Blume–Capel lattices.
5. **Theorem 5 (Primary-source audit):** `7` `checked_by_calculation` entries (`3` discrepancies flagged dynamically; zero hardcoded booleans) and `7` `manual_reading_only` citations, using exclusively PDF-printed equation numbers.

## Verification

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 -B tamper_test.py
```

`verify.sh` verifies `manifest.json` SHA-256 digests (`pc-manifest/1`), refuses `python3 -O`/`-OO`, recompiles `cpp/mpemba_fo_solver.cpp` live and compares against `data/cpp_results.json`, independently recomputes all SymPy/Arb/`mpmath`/SciPy checks for Theorems 1–5, and emits a deterministic `SUMMARY_JSON=...` line matching `check_output.txt`.

## Contents

- `proof.md` — complete proofs and scopes for Theorems 1–5
- `sources.md` — PDF-printed primary-source references and disjointness note
- `log.md` — research, debugging, and verification log
- `cpp/mpemba_fo_solver.cpp` — zero-dependency ISO C++17 solver
- `generate_certificates.py` — SymPy + 80/150-dps Arb/`mpmath` certificate generator
- `verify.py`, `verify.sh` — independent live verifier
- `tamper_test.py` — 22 adversarial tamper tests
- `data/cpp_results.json`, `data/certificates.json` — certified outputs
- `manifest.json` — SHA-256 file integrity manifest (`pc-manifest/1`)
- `check_output.txt`, `summary.json` — canonical verification output
- `trace/events.jsonl` — redacted research tool trajectory (`pc-trace/1`)
- `LICENSE` — Apache-2.0 (code) and CC BY 4.0 (text/data)
