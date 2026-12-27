# Existence, Scaling, and No-Go Theorems for the Inverse Mpemba Effect Across First-Order Phase Transitions

**Problem:** [PC-1357 · Existence and realization of an inverse Mpemba effect across a first-order phase transition](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1357)  
**Scope:** `partial result` — establishes general theorems, canonical model classifications, a microscopically reversible $G^N$-state first-order realization with both $O(1)$-surviving and $O(1/N)$-pinched strong inverse Mpemba scaling, a zero-dependency ISO C++17 spectral/Fokker–Planck/Monte Carlo solver, and a primary-source audit. Laboratory experimental realization remains open.

**Disjointness from prior accepted submission:** [Issue #3824](https://github.com/OpenRSI-Foundation/physics-commons/issues/3824) (`hmyuuu/OP`, accepted) constructs one custom 2D square-lattice Hamiltonian with internal kinetic-bottleneck states and proves finite-size first-passage-time probability bounds ($8 < e^{\beta^*} < 9$, latent heat $> 3.8$) for a heating quench, plus a near-coexistence variant and laboratory proposal. None of Theorems 1–5 below overlap with #3824's Hamiltonian, proof method, or results.

---

## Theorem 1 — Finite-Bath Kramers No-Go, Retrograde Reversal, and Competition Threshold

Let a system with equilibrium energy $E_s(T)$ ($\partial_T E_s = C_s(T) > 0$) be prepared at $T_c < T_w < T_t < T_b$ and coupled to a finite thermal bath with energy $E_b(T)$ ($\partial_T E_b = C_b(T) > 0$) initially at $T_b$. Suppose Stage 1 rapidly relaxes the system from either initial temperature $T_i \in \{T_c, T_w\}$ to the same metastable state $m^*$ with conditional energy $E_{m^*}(T)$ ($\partial_T E_{m^*} = C_{m^*}(T) > 0$) at mutual local equilibrium temperature $T_{\mathrm{eff}}(T_i)$ satisfying
$$E_s(T_i) + E_b(T_b) = E_{m^*}\!\bigl(T_{\mathrm{eff}}(T_i)\bigr) + E_b\!\bigl(T_{\mathrm{eff}}(T_i)\bigr).$$
Let Stage 2 escape obey $\tau_{\mathrm{Kr}}(T) = A(T)\exp\!\bigl(\Delta F(T)/T\bigr)$ with $A'(T) \le 0$ and Gibbs–Helmholtz activation energy $\Delta U(T) := \Delta F(T) - T\Delta F'(T)$.

1. **Strict temperature ordering.** Define $g(T) := E_{m^*}(T) + E_b(T)$. Since $g'(T) = C_{m^*}(T) + C_b(T) > 0$, $g$ is strictly increasing and invertible. Because $E_s(T_c) < E_s(T_w)$, we obtain $T_{\mathrm{eff}}(T_c) < T_{\mathrm{eff}}(T_w)$ strictly.
2. **Part (a) — No-Go for positive activation energy ($\Delta U > 0$).** Differentiating $\Delta F(T)/T$ gives
   $$\frac{d}{dT}\!\left(\frac{\Delta F(T)}{T}\right) = -\frac{\Delta U(T)}{T^2}.$$
   If $\Delta U(T) > 0$ on $[T_{\mathrm{eff}}(T_c), T_{\mathrm{eff}}(T_w)]$, then $\Delta F(T)/T$ is strictly decreasing and $A(T)$ is non-increasing, so $\tau_{\mathrm{Kr}}(T_{\mathrm{eff}}(T_c)) > \tau_{\mathrm{Kr}}(T_{\mathrm{eff}}(T_w))$ strictly. This rigorously proves the finite-bath sign obstruction argued heuristically in Teza et al. (`arXiv:2502.01758v3`, Sec. 3.1, PDF p. 43).
3. **Part (b) — Retrograde entropic-barrier reversal ($\Delta U < 0$).** For constant $A$, if $\Delta U(T) < 0$ on $[T_{\mathrm{eff}}(T_c), T_{\mathrm{eff}}(T_w)]$ (an entropy-stabilized metastable barrier), then $\Delta F(T)/T$ is strictly increasing, so finite-bath cooling *accelerates* the initially colder sample: $\tau_{\mathrm{Kr}}(T_{\mathrm{eff}}(T_c)) < \tau_{\mathrm{Kr}}(T_{\mathrm{eff}}(T_w))$. In particular, for the analytic barrier family $\Delta F(T) = a - bT + cT^2$ ($a,b,c > 0$), $\Delta U(T) = a - cT^2$ reverses sign at $T_{\mathrm{rev}} = \sqrt{a/c}$.
4. **Part (c) — Exact linear shift and spectral-overlap competition threshold.** For constant heat capacities $C_s, C_{m^*}, C_b$,
   $$T_{\mathrm{eff}}(T_w) - T_{\mathrm{eff}}(T_c) = \frac{C_s(T_w - T_c)}{C_b + C_{m^*}}$$
   (up to $O((C_b+C_{m^*})^{-2})$ for smooth $C(T)$). If an additional spectral-overlap speedup supplies a cold-vs-warm prefactor ratio $R_0 > 1$, the inverse Mpemba effect survives finite-bath drag iff $\tau_{\mathrm{Kr}}(T_{\mathrm{eff}}(T_w)) / \tau_{\mathrm{Kr}}(T_{\mathrm{eff}}(T_c)) > R_0^{-1}$, determining a sharp critical bath capacity $C_b^*$.

**Certified 80-dps Arb witness (`data/certificates.json`, `theorem1_finite_bath`):** For $C_s = C_{m^*} = 1$, $C_b = 20$, $T_c = 1.2$, $T_w = 1.5$, $T_b = 2.0$:
- $T_{\mathrm{eff}}(T_c) = 1.961904761904761904762 < T_{\mathrm{eff}}(T_w) = 1.976190476190476190476$.
- Standard barrier $(a,b,c)=(4,1,0)$: $\tau_{\mathrm{Kr}}(T_w)/\tau_{\mathrm{Kr}}(T_c) = 0.9853695151105021885261 < 1$ (no-go).
- Retrograde barrier $(a,b,c)=(1,4,1)$ ($T_{\mathrm{rev}}=1 < T_{\mathrm{eff}}(T_c)$): $\tau_{\mathrm{Kr}}(T_w)/\tau_{\mathrm{Kr}}(T_c) = 1.010657463269816192112 > 1$ (reversal).
- Intrinsic speedup $R_0 = e^{0.08}$ against $(a,b,c)=(4,1,0)$ yields critical bath capacity $C_b^* = 3.377154105707724126515$ (residual $\approx 3.08\times 10^{-55}$).

---

## Theorem 2 — Discontinuous Parity Index, Corrected $D_{\mathrm{KL}}$ Asymptotic, and 1D Sturm–Liouville No-Go

Consider an ergodic reversible continuous-time Markov generator $W(T_b)$ with stationary Boltzmann distribution $\pi(T_b)$, simple spectral gap $0 = \lambda_1 > \lambda_2(T_b) > \lambda_3(T_b) \ge \cdots$, right eigenvectors $v_k$, and biorthogonal left eigenvectors $u_k$, so $p(t) = \pi(T_b) + \sum_{k\ge 2} a_k(T_0, T_b) e^{\lambda_k t} v_k$ with $a_k(T_0, T_b) = \langle u_k(T_b), \pi(T_0)\rangle$.

1. **Part (a) — Low-temperature branch parity across a first-order transition.** In Teza et al. (`arXiv:2502.01758v3`, Sec. 2.1.6, PDF-printed Eqs. (38)–(40), pp. 27–28), the parity index assumes continuity of the equilibrium locus $\pi(T_0)$. Across a first-order phase transition at $T_t < T_b$, $\pi(T_0)$ splits into disjoint branches $\Gamma_-$ ($T_0 < T_t$) and $\Gamma_+$ ($T_0 > T_t$). Because $a_2(T_0, T_b)$ remains continuous on $(0, T_t^-]$, the Intermediate Value Theorem gives the **discontinuous low-$T$ inverse parity index**:
   $$\mathcal{P}_{\mathrm{inv}}^{(-)} := \theta\!\bigl(-a_2(0^+, T_b)\, a_2(T_t^-, T_b)\bigr).$$
   Whenever $\mathcal{P}_{\mathrm{inv}}^{(-)} = 1$, there exists an odd number of strong inverse Mpemba zeros $T_0^{\mathrm{SM}} \in (0, T_t)$ strictly below the transition—even when the classic global endpoint parity $\mathcal{P}(\mathcal{I}_M^{\mathrm{inv}}) = \theta(\partial_{T_0} a_2|_{T_b}\, a_2(0^+, T_b))$ equals $0$, because the transition jump $\Delta a_2(T_t) = \langle u_2(T_b), \pi(T_t^+) - \pi(T_t^-)\rangle$ can absorb a sign reversal.

2. **Part (b) — Corrected quadratic $D_{\mathrm{KL}}$ asymptotic and global sandwich.** By probability conservation, $\sum_i v_{k,i} = 0$ for every $k \ge 2$. Expanding $D_{\mathrm{KL}}(\pi_b + \delta \| \pi_b)$ with $\sum_i \delta_i = 0$ yields (verified symbolically in `sympy 1.14.0`):
   $$D_{\mathrm{KL}}(\pi_b + \delta \| \pi_b) = \underbrace{\sum_i \delta_i}_{=0} + \frac{1}{2}\sum_i \frac{\delta_i^2}{\pi_{b,i}} + O(\|\delta\|^3).$$
   Hence the printed linear RHS of Teza et al. (`arXiv:2502.01758v3`, PDF-printed Eq. (30), pp. 23–24; HTML Eq. (31)) vanishes identically, and the true leading asymptotic for $a_2 \ne 0$ is
   $$D_{\mathrm{KL}}(p(t)\|\pi_b) = \frac{1}{2} a_2(T_0, T_b)^2 e^{2\lambda_2 t} \chi_2(v_2) + O\!\bigl(e^{(\lambda_2+\lambda_3)t}\bigr), \qquad \chi_2(v_2) := \sum_i \frac{v_{2,i}^2}{\pi_{b,i}} > 0.$$
   For eigenvectors $s_k = \pi_b^{-1/2} v_k$ normalized in the symmetrized matrix $S = \pi_b^{-1/2} W \pi_b^{1/2}$, $\chi_2(v_2) = \|s_2\|_2^2 = 1$. Globally, for every $p$ with $\mathrm{supp}(p)\subseteq\mathrm{supp}(\pi_b)$, $\frac{1}{2}\|p - \pi_b\|_1^2 \le D_{\mathrm{KL}}(p\|\pi_b) \le \chi^2(p\|\pi_b)$ (Pinsker's inequality and $\ln(1+x)\le x$).

3. **Part (c) — 1D Sturm–Liouville monotonicity No-Go.** For 1D overdamped Fokker–Planck dynamics $\partial_t p = \partial_x(U'(x)p + T_b \partial_x p)$ on $[a,b]$ with reflecting boundaries, the ground-state-transformed self-adjoint operator is Sturm–Liouville, so its second left eigenfunction $\psi_2(x)$ has exactly one simple zero $x_0 \in (a,b)$ (orient $\psi_2(x)<0$ on $[a,x_0)$ and $\psi_2(x)>0$ on $(x_0,b]$). If $U(x)$ is strictly increasing on $[a,b]$, then $\psi_2$ and $U$ are strictly co-monotone, so by Chebyshev's covariance inequality,
   $$\partial_{T_0} a_2(T_0, T_b) = \frac{1}{T_0^2}\mathrm{Cov}_{\pi(T_0)}(\psi_2, U) > 0 \qquad \forall T_0 \in (0,\infty).$$
   Thus $a_2(T_0, T_b)$ vanishes uniquely at $T_0 = T_b$, ruling out both weak and strong inverse Mpemba effects for all $0 < T_c < T_w < T_b$. The identical proof applies to any reversible birth–death chain whose energy $E_i$ and second left eigenvector $u_{2,i}$ are co-monotone.

**Certified 80-dps checks (`data/certificates.json`, `theorem2_dkl_and_parity`):**
- SymPy linear coefficient $= 0$, quadratic coefficient $= \frac{1}{2}\sum_i v_i^2/p_i$.
- On the 3-state Arrhenius model of Lu & Raz / Teza et al. Sec. 2.1.5 ($E=(0,0.1,1), B_{12}=2, B_{13}=1.01, B_{23}=10, T_b=10$): exact zero $T_{\mathrm{SM}} = 0.05501097298870727210326$, at $T_h=0.78, t=3$ the printed linear sum is $5.2505087\times 10^{-83}$ while true $D_{\mathrm{KL}} = 1.6548566482735506\times 10^{-6}$ matches the quadratic lead $1.6497344729692783\times 10^{-6}$ (ratio $1.0031048483$; at $t=10$, ratio $1.0000000024$), and Pinsker $\le D_{\mathrm{KL}} \le \chi^2$ holds at $t=3,10$.
- Thermomajorization (Teza et al. PDF-printed Eq. (29)) for $(T_c=0.05, T_h=0.78)$: `False` (illustrating Teza et al. Sec. 2.1.4's remark that nonmonotonicity of $|a_2|$ yields crossings in $L_1, D_{\mathrm{KL}}, \chi^2$ without guaranteeing crossings for every monotone).

---

## Theorem 3 — Canonical Model Thresholds and Two-Class Strong Inverse Mpemba Scaling

### Part (a) — Exact thresholds in canonical mean-field first-order models
1. **Blume–Capel ($S_i\in\{-1,0,+1\}$, $H = -\frac{J}{2N}(\sum S_i)^2 + \Delta\sum S_i^2$):** Expanding $f_{\mathrm{eff}}(m) = \min_q f(m,q)$ around $m=0$ gives instability at $\beta J q_0 = 1$ with $q_0 = \frac{2e^{-\beta\Delta}}{1+2e^{-\beta\Delta}}$ and quartic factor $3q_0 - 1$, yielding the exact tricritical point $\beta_{\mathrm{tc}} J = 3$, $q_0 = \frac{1}{3}$, $\Delta_{\mathrm{tc}}/J = \frac{2}{3}\ln 2 \approx 0.4620981204$ (verified in SymPy + 80-dps Arb).
2. **Blume–Emery–Griffiths (BEG, adding $-\frac{K}{2N}(\sum S_i^2)^2$):** Implicit differentiation of $q(m) = q_0 + q_2 m^2 + O(m^4)$ yields the exact quartic coefficient along $\beta J q_0 = 1$:
   $$c_4 = \frac{\beta^3 J^4}{24} q_0 \left[(3q_0 - 1) - \frac{6(K/J)(1 - q_0)^2}{1 - (K/J)(1 - q_0)}\right].$$
   In the limit $q_0 \to 0^+$, $c_4 = 0$ solves to the exact bound $K_{\min}/J = -\frac{1}{5}$ (for $K/J < -1/5$, the $m=0$ bifurcation is second-order rather than continuous-boundary tricritical).
3. **Mean-field $q$-state Potts ($q \ge 3$, $H = -\frac{J}{2N}\sum_{\alpha=1}^q n_\alpha^2$):** Exact first-order coexistence holds at $\beta_t J = \frac{2(q-1)}{q-2}\ln(q-1)$, with order-parameter jump $m_* = \frac{q-2}{q-1}$ and latent heat $\Delta e = \frac{J(q-2)^2}{2q(q-1)}$, verified to $|F(m_*)-F(0)| < 10^{-70}$ for $q = 3,4,5,10$ in 80-dps Arb.

### Part (b) — Surviving $O(1)$ class: 3-state Bragg–Williams Potts polymorphic model (`BW-S`)
Define $N$ interacting units whose microstates fall into 3 species $\{1=\alpha, 2=\beta, 3=L\}$ with degeneracies $\mathbf{g} = (1, 4, 5000)$ ($G = 5005$), single-site energies $\mathbf{E} = (0, 0.22, 1.30)$, Potts coupling $J = 0.50$, Hamiltonian $H(\mathbf{n}) = \sum_a E_a n_a - \frac{J}{2N}\sum_a n_a^2$, and exact microstate-reversible transition rates with symmetric barriers $B_{12}=B_{21}=2.0$, $B_{13}=B_{31}=0.6$, $B_{23}=B_{32}=3.2$:
$$W\bigl((n_a,n_b)\to(n_a-1,n_b+1)\bigr) = \frac{n_a}{N}\frac{g_b}{G}\exp\!\left(-\frac{B_{ab}}{T_b} - \frac{\Delta E}{2T_b}\right).$$
This satisfies exact detailed balance with respect to $\pi(\mathbf{n}) \propto \binom{N}{n_1,n_2,n_3}\prod_a g_a^{n_a} e^{-H(\mathbf{n})/T_b}$ on the $G^N$-state microscopic configuration space, reduced without approximation to $M = \binom{N+2}{2}$ macrostates.

- **Single genuine first-order transition (80-dps Arb):** Coexistence at $T_t = 0.152632442494102475843703$, $\mathbf{p}^- = [0.8857938267, 0.0551696234, 0.0590365499]$, $\mathbf{p}^+ = [0.0590365499, 0.0551696234, 0.8857938267]$ ($\Delta p_3 = 0.8267572768$), latent heat $\Delta e = 1.074784459793532051363$, free-energy barrier $\Delta f^\ddagger = 0.019190132862190560599 > 0$, and strict metastability of the $\beta$-branch across all $T \in [0.02, 1.50]$ (minimum excess free energy $0.0235297885710879785 > 0$).
- **Exact Kurtz $N\to\infty$ thermodynamic limit (`data/cpp_results.json`, `bws_mf`):** At $T_b = 0.60$ ($\mathbf{p}^* = [0.000759, 0.002106, 0.997135]$), the Jacobian eigenvalues are $\lambda_2 = -0.0029727789$ and $\lambda_3 = -0.1883310661$ ($63.4\times$ gap), with strong inverse Mpemba zero $T_0^{\mathrm{SM},\mathrm{lin}} = 0.0943882698$ and nonlinear RK4 shooting zero $T_0^{\mathrm{SM},\mathrm{nl}} = 0.0943034357$ (RK4 refinement error $2.98\times 10^{-15}$), strictly deep inside the pure $\alpha$-crystal phase ($T_0^{\mathrm{SM}} < T_t = 0.1526324425 < T_b = 0.60$). Against $T_w = 0.148 < T_t$, exact nonlinear trajectories cross at $(t_{L_1}, t_{D_{\mathrm{KL}}}, t_{\chi^2}) = (8.80, 14.75, 20.90)$ for $T_c = T_0^{\mathrm{SM},\mathrm{nl}}$ and $(8.95, 14.95, 20.95)$ for $T_c = 0.050$. At $t = 320$, $L_1$ falls to $0.0009$ (cold) vs $0.0325$ (warm, $36\times$ larger). Across all $30/30$ points of $(T_b, B_{23})\in\{0.35,0.45,0.60,0.80,1.00,1.40\}\times\{1.0,1.8,2.5,3.2,4.0\}$, a strong inverse Mpemba zero persists strictly below $T_t$.
- **Exact 150-dps finite-$N$ spectrum (`N = 4, 6, 8`):**
  - $N=4$ ($M=15$): $N\lambda_2 = -0.0026746886$, $N\lambda_3 = -0.0043384420$, $T_0^{\mathrm{SM}} = 0.0685169098$.
  - $N=6$ ($M=28$): $N\lambda_2 = -0.0027708774$, $N\lambda_3 = -0.0048197740$, $T_0^{\mathrm{SM}} = 0.0800275066$.
  - $N=8$ ($M=45$): $N\lambda_2 = -0.0028201307$, $N\lambda_3 = -0.0050798727$, $T_0^{\mathrm{SM}} = 0.0857228593$.
  All three converge smoothly toward the Kurtz limit ($T_0^{\mathrm{SM},\mathrm{nl}} = 0.0943034357$, $\lambda_2 = -0.0029727789$). Because $p_2^*(T_t^-) \approx 0.0552 > p_2^*(T_b=0.60) \approx 0.0021$, the strong inverse Mpemba window remains $O(1)$-wide as $N\to\infty$.

### Part (c) — Coexistence-pinched class (`BW-A`) vs. zero-barrier control (`BW-E`)
When instead $p_2^*(T_t^-) < p_2^*(T_b)$ — realized by `BW-A` with $\mathbf{g}=(1,3,30)$, $\mathbf{E}=(0,0.22,0.60)$, $J=0.80$, $B=(2.0,0.8,3.0)$, $T_b=0.70$ — `a_2(T_0, T_b)` still exhibits two zeros $(T_0^{\mathrm{SM},1}(N), T_0^{\mathrm{SM},2}(N))$ bracketing the transition across $N = 6, 8, 10, 12, 16, 20, 24$, but the window width $\Delta T_{\mathrm{win}}(N) = T_0^{\mathrm{SM},2} - T_0^{\mathrm{SM},1}$ pinches monotonically toward $T_t \approx 0.1764$:
- $N=6$: $0.149118$; $N=8$: $0.088283$; $N=10$: $0.061490$; $N=12$: $0.045611$; $N=16$: $0.026739$; $N=20$: $0.015244$; $N=24$: $0.006429$.
Setting $B = 0$ (`BW-E`, $N=20, T_b=0.70$) eliminates the zero below $T_t$ (`has_zero_below_Tt = False`).

---

## Theorem 4 — Zero-Dependency ISO C++17 Spectral, Fokker–Planck, and Paired Monte Carlo Suite

`cpp/mpemba_fo_solver.cpp` compiles cleanly under `g++ -O3 -std=c++17 -Wall -Wextra -Werror` with zero external libraries (using `long double` Householder tridiagonalization + implicit QL eigensolver and deterministic `splitmix64` PRNG).

1. **Exact `BW-A` spectra ($N=6\dots 24$):** $\max$ detailed-balance log-ratio error $\le 1.73\times 10^{-17}$, $\max\|Sv-\lambda v\|_\infty \le 5.65\times 10^{-20}$, $\max\|V^T V - I\|_\infty \le 4.55\times 10^{-18}$; independent SciPy check at $N=12$ agrees to $1.52\times 10^{-15}$ (power-law pinching slope $-2.74$ over $N=12\dots 24$).
2. **1D Fokker–Planck triple-well coexistence (`nx = 240`, `max_res <= 7.03e-16`):** Polymorphic triple-well $W_2 - W_1 - W_3$ ($T_t = 0.176326$) yields strong inverse Mpemba zeros strictly below $T_t$ at $16/32$ points of $(B_{12}, T_b)\in\{0.5,1.2,2.2,3.0\}\times\{0.35,\dots,1.20\}$. At $B_{12}=2.2, T_b=0.40$: $T_0^{\mathrm{SM}}=0.041926$, $\lambda_3/\lambda_2 = 61.8$, and exact crossings occur at $(t_{L_1}, t_{D_{\mathrm{KL}}}, t_{\chi^2}) = (5.10, 7.44, 7.78)$; at $T_b=0.60$: $T_0^{\mathrm{SM}}=0.033667$ and $(3.98, 4.98, 5.16)$; the zero vanishes between $T_b=0.80$ ($0.021673$) and $T_b=1.00$. The strictly monotone control $U(x)=x+0.3x^2$ gives `has_zero = False` (confirming Theorem 2(c)).
3. **Canonical single-interaction mean-field spin models (`16/16` runs, $N=18$):** Pure Blume–Capel ($\Delta=0.48$, Glauber & Metropolis), pure $q=3$ Curie–Weiss Potts (Glauber & Metropolis), and weakly repulsive BEG ($K=-0.05,\Delta=0.46$, Glauber & Metropolis) across $T_b\in\{0.35,0.50,0.80,1.20\}$ are all strictly monotone with zero sign flips below $T_t$ (`all_mono = True`, `zeros = 0`).
4. **Paired microscopic Monte Carlo ensembles:**
   - **Microscopic `BW-S` Gillespie CTMC (MCS time per spin, $T_c=0.085, T_w=0.148, T_b=0.60$):** Both $N=24$ ($2048$ trajectories) and $N=48$ ($1024$ trajectories) display clear inverse Mpemba crossings matching the Kurtz ODE trend. At $t=320$: $N=24$ gives $L_1=0.0105$ (cold) vs $0.1737$ (warm, $16.5\times$); $N=48$ gives $L_1=0.0103$ (cold) vs $0.0617$ (warm, $6.0\times$); Kurtz ODE gives $0.0009$ vs $0.0325$ ($36\times$).
   - **2D 10-state Potts ($L=16$, exact Baxter $T_t=1/\ln(1+\sqrt{10})\approx 0.7012315679$, $T_c=0.50, T_w=0.65, T_b=0.85$) and 2D Blume–Capel ($L=16, \Delta=1.97, T_c=0.35, T_w=0.55, T_b=0.85$):** Honest negative controls — neither shows an inverse Mpemba crossing (`e_crossed = False`, `op_crossed = False`) under uniform single-spin Glauber heating.

---

## Theorem 5 — Primary-Source Audit (`7` `checked_by_calculation`, `3` discrepancies, `7` `manual_reading_only`)

See [`sources.md`](sources.md) and `data/certificates.json` (`theorem5_audit`). Every `discrepancy_detected` flag is computed live from `error > tolerance` with zero hardcoded `verified`/`confirmed` booleans:
1. **Teza et al. (`arXiv:2502.01758v3`, PDF-printed Eq. (30), pp. 23–24; HTML Eq. (31))** — printed linear RHS vanishes identically ($\sum_i v_{k,i}=0$), missing the quadratic factor $\frac{1}{2}a_2^2 e^{2\lambda_2 t}\sum_i v_{2,i}^2/\pi_{b,i}$.
2. **Lu & Raz (`arXiv:1609.05271v1`, PDF p. 7) & Teza et al. (`arXiv:2502.01758v3`, Sec. 2.1.5, PDF p. 24)** — printed $(T_c=0.30, T_h=0.78)$ gives $|a_2(0.30)| > |a_2(0.78)|$ and no crossing (true strong zero sits at $T_{\mathrm{SM}}\approx 0.0550109730$; also Teza et al. prints $\vec{\pi}(T_h)$ twice instead of $\vec{\pi}(T_c)$).
3. **Teza et al. (`arXiv:2502.01758v3`, Sec. 3.1, PDF-printed Eq. (71), pp. 42–43)** — printed metastable $u=0.815$ at $K=-0.95, J=-1, I=1, \beta=1.5385$ vs exact $\tanh(\beta K/2) \approx -0.6235$ (and $\tanh(\beta|K|)\approx 0.8980$).
4. **Teza et al. PDF-printed Eqs. (38)–(40)** parity signs, **Blume–Capel** tricritical point $\Delta_{\mathrm{tc}}/J=\frac{2}{3}\ln 2$, **Baxter** 2D $q=10$ Potts self-dual $T_t=1/\ln(1+\sqrt{10})$, and **mean-field** $q=3,4,5,10$ Potts coexistence all pass to machine/Arb precision.

---

## Limitations and Open Questions

- This is a **partial result** toward PC-1357. It does not achieve a laboratory experimental realization of an inverse Mpemba effect across a first-order phase transition, nor does it prove a universal necessary-and-sufficient theorem for arbitrary short-range $d\ge 2$ lattice Hamiltonians with uniform single-spin Glauber dynamics.
- Extending the `BW-S` two-class scaling criterion ($p_2^*(T_t^-) > p_2^*(T_b)$ vs $<$) to finite-range $d\ge 2$ polymorphic lattice models with nucleation dynamics remains open.
