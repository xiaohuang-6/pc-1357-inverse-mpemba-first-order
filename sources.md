# Primary Sources and Audit — PC-1357

All PDF-printed equation numbers below were read directly from the downloaded PDF files (never from renumbered HTML views). No third-party PDFs or `.tex` sources are redistributed in this repository.

## `checked_by_calculation` (7 checks; zero hardcoded booleans)

1. **Teza et al. (`arXiv:2502.01758v3`, Sec. 2.1.4, PDF-printed Eq. (30), pp. 23–24; HTML Eq. (31))**
   - Printed RHS expands $\lim_{t\to\infty} D_{\mathrm{KL}}[\vec{p}(t),\vec{\pi}(T_b)] = \lim_{t\to\infty}\sum_i (a_2 e^{\lambda_2 t}(\vec{v}_2)_i + a_3 e^{\lambda_3 t}(\vec{v}_3)_i)$.
   - By probability conservation $\sum_i (\vec{v}_k)_i = 0$ for all $k\ge 2$, the printed RHS vanishes identically (verified to $<10^{-70}$ in 80-dps `mpmath`). The true leading asymptotic is the quadratic Fisher–$\chi^2$ term $\frac{1}{2}a_2^2 e^{2\lambda_2 t}\sum_i (\vec{v}_2)_i^2/\pi_i(T_b)$. **Discrepancy flagged dynamically.**

2. **Lu & Raz (`arXiv:1609.05271v1`, PDF p. 7) & Teza et al. (`arXiv:2502.01758v3`, Sec. 2.1.5, PDF p. 24)**
   - Both print the three-state Arrhenius example $E=(0,0.1,1)$, $B_{12}=2, B_{13}=1.01, B_{23}=10$, $T_b=10$, claiming an inverse Mpemba crossing for $T_c=0.30, T_h=0.78$ (Teza et al. Sec. 2.1.5 also prints $\vec{\pi}(T_h)$ twice instead of $\vec{\pi}(T_c)$).
   - 80-dps `mpmath` evaluation under $W_{ij}=\Gamma e^{-(B_{ij}-E_j)/T_b}$ (and all 6 barrier permutations and 6 alternative rate rules checked separately) yields $|a_2(0.30)| > |a_2(0.78)|$ and no $L_1$ or $D_{\mathrm{KL}}$ crossing. A genuine strong inverse Mpemba zero exists at $T_{\mathrm{SM}}\approx 0.0550109730$, and e.g. $(T_c=0.05, T_h=0.78)$ crosses cleanly in both $L_1$ and $D_{\mathrm{KL}}$. **Discrepancy flagged dynamically.**

3. **Teza et al. (`arXiv:2502.01758v3`, Sec. 3.1, PDF-printed Eq. (71), pp. 42–43)**
   - States the metastable state at $K=-0.95, J=-1, I=1, \beta=1.5385$ lies at $m=0, u=0.815$ for $\mathcal{H} = -\frac{K}{2}\sum(-1)^i\sigma_i - \frac{J}{2N}(\sum\sigma_i)^2 - \frac{I}{4N^3}(\sum\sigma_i)^4$.
   - At $m=0$, exact minimization gives $u^* = \tanh(\beta K/2) \approx -0.6235$ (and even $\tanh(\beta |K|) \approx 0.8980$ without the $1/2$). **Discrepancy flagged dynamically.**

4. **Teza et al. (`arXiv:2502.01758v3`, Sec. 2.1.6, PDF-printed Eqs. (38)–(40), pp. 27–28)**
   - Parity index formulas $\mathcal{P}(\mathcal{I}_M^{\mathrm{inv}}) = \theta(\partial_{T_0} a_2|_{T_b}\, a_2(0,T_b))$ and $\mathcal{P}(\mathcal{I}_M^{\mathrm{dir}}) = \theta(-\partial_{T_0} a_2|_{T_b}\, a_2(\infty,T_b))$ (noting the printed missing subscript `2` on `a(T_0,T_b)` in Eqs. (39)–(40)) tested in 80-dps `mpmath` on the 3-state Arrhenius model: yields $\mathcal{P}(\mathcal{I}_M^{\mathrm{inv}})=1$ (1 zero at $0.05501$) and $\mathcal{P}(\mathcal{I}_M^{\mathrm{dir}})=0$ (0 zeros on $(10,\infty)$). Exact match.

5. **Mean-field Blume–Capel tricritical point**
   - SymPy + 80-dps Arb verification of $\beta_{\mathrm{tc}} J = 3$, $\Delta_{\mathrm{tc}}/J = \frac{2}{3}\ln 2 \approx 0.4620981204$. Exact match.

6. **2D $q=10$ Potts self-dual coexistence temperature (Baxter 1973)**
   - 80-dps Arb verification of $(e^{1/T_t}-1)^2 = q = 10$ at $T_t = 1/\ln(1+\sqrt{10}) \approx 0.7012315679$. Residual $<10^{-50}$. Exact match.

7. **Mean-field $q$-state Potts exact coexistence ($q=3,4,5,10$)**
   - 80-dps Arb verification of $\beta_t J = \frac{2(q-1)}{q-2}\ln(q-1)$, $m_* = \frac{q-2}{q-1}$, $F(m_*)-F(0)=0$, $F'(m_*)=0$, and latent heat $\Delta e = \frac{J(q-2)^2}{2q(q-1)}$. Residual $<10^{-70}$. Exact match.

## `manual_reading_only` (7 citations)

1. G. Teza, J. Bechhoefer, A. Lasanta, O. Raz, and M. Vucelja, *Speedups in nonequilibrium thermal relaxation: Mpemba and related effects*, Phys. Rep. (2025), https://arxiv.org/abs/2502.01758v3 (PDF + HTML opened; Secs. 2.1.4–2.1.6, 3.1, 3.3, 7.1.3, 9.3).
2. Z. Lu and O. Raz, *Nonequilibrium thermodynamics of the Markovian Mpemba effect and its inverse*, Proc. Natl. Acad. Sci. USA **114**, 5083–5088 (2017), https://arxiv.org/abs/1609.05271v1 (PDF opened, p. 7).
3. I. Klich, O. Raz, O. Hirschberg, and M. Vucelja, *Mpemba index and anomalous relaxation*, Phys. Rev. X **9**, 021060 (2019), https://arxiv.org/abs/1711.05829v3 (arXiv HTML opened; Secs. III.1, IV.4).
4. A. Gal and O. Raz, *Precooling strategy allows exponentially faster heating*, Phys. Rev. Lett. **124**, 060602 (2020), https://arxiv.org/abs/1909.06113 (abs page opened).
5. A. Kumar, R. Chétrite, and J. Bechhoefer, *Anomalous heating in a colloidal system*, Proc. Natl. Acad. Sci. USA **119**, e2118484119 (2022), https://arxiv.org/abs/2104.12899 (abs page opened).
6. S. Zhang and J.-X. Hou, *Theoretical model for the Mpemba effect through the canonical first-order phase transition*, Phys. Rev. E **106**, 034131 (2022) (cited in Teza et al. Sec. 3.1; abstract verified via web search).
7. M. R. Walker and M. Vucelja, *Mpemba effect in terms of mean first passage times of overdamped Langevin dynamics on a double-well potential*, https://arxiv.org/abs/2212.07496v4 (2023; arXiv HTML opened).

## Disjointness from Prior Accepted Physics Commons Submission

- **Physics Commons Issue #3824** (`https://github.com/OpenRSI-Foundation/physics-commons/issues/3824`, accepted, `hmyuuu/OP`): constructs a single custom 2D square-lattice Hamiltonian with internal kinetic-bottleneck states and proves finite-size first-passage-time probability bounds ($8 < e^{\beta^*} < 9$, latent heat $> 3.8$) for one heating quench across its transition, plus a near-coexistence variant and laboratory proposal.
- Our submission is **100% disjoint**: it establishes (1) a finite-bath Kramers no-go and retrograde reversal theorem, (2) a discontinuous parity-index generalization across first-order transitions with exact corrected quadratic $D_{\mathrm{KL}}$ asymptotics and 1D Sturm–Liouville monotonicity no-go, (3) canonical model classification across Blume–Capel, BEG (exact Landau threshold $K_{\min}/J = -1/5$), $q$-state Potts, 1D triple-well Fokker–Planck, and a microscopically reversible $G^N$-state 3-state Bragg–Williams polymorphic first-order model exhibiting both $O(1)$ surviving and $O(1/N)$ coexistence-pinched strong inverse Mpemba scaling, (4) a zero-dependency ISO C++17 spectral/FP/paired-MC solver (including 2D 10-state Potts and 2D Blume–Capel), and (5) a live primary-source audit catching 3 concrete discrepancies.
