// Zero-dependency ISO C++17 solver for PC-1357:
// Inverse Mpemba effect across first-order phase transitions.
//
// Modules:
//   A. 3-state Bragg-Williams / Potts polymorphic first-order model:
//      - BW-S: exact N->infty Kurtz ODE, nonlinear shooting for T_SM, L1/KL/chi2 crossings,
//              and (T_b, B_23) phase diagram.
//      - BW-A: exact finite-N reversible Markov spectrum (Householder+QL in long double)
//              for N = 6, 8, 10, 12, 16, 20, 24 (coexistence-pinched crossing window).
//      - BW-E: zero-barrier control (N = 20).
//   B. 1D Fokker-Planck Sturm-Liouville symmetric tridiagonal eigensolver:
//      - B1: triple-well polymorphic coexistence (W2 - W1 - W3) sweep over (T_b, B_12).
//      - B2: strictly monotone potential control (Theorem 2c No-Go check).
//   C. Canonical mean-field spin models (N = 18):
//      - Pure Blume-Capel (J=1, K=0, Delta=0.48), pure q=3 Potts, weakly repulsive BEG
//        (J=1, K=-0.05, Delta=0.46) under Glauber & Metropolis dynamics.
//   D. Deterministic paired microscopic Monte Carlo ensembles:
//      - D1: Microscopic BW-S Gillespie CTMC (N = 24, 48; 2048 paired trajectories).
//      - D2: 2D 10-state Potts lattice (L = 16, exact Baxter T_t = 1/ln(1+sqrt(10))).
//      - D3: 2D Blume-Capel lattice (L = 16, Delta = 1.97, first-order regime).
//
// Compile: g++ -O3 -std=c++17 -Wall -Wextra -Werror cpp/mpemba_fo_solver.cpp -o /tmp/mpemba_fo_solver

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace {

using ld = long double;

// Deterministic splitmix64 PRNG (zero platform variance)
struct Rng {
    uint64_t state;
    explicit Rng(uint64_t seed) : state(seed) {}
    uint64_t next_u64() {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    double uniform() {
        return static_cast<double>(next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
    int uniform_int(int n) {
        return static_cast<int>(next_u64() % static_cast<uint64_t>(n));
    }
};

inline ld safe_exp(ld x) {
    if (x > 1000.0L) return std::exp(1000.0L);
    if (x < -1000.0L) return 0.0L;
    return std::exp(x);
}

inline ld pythag(ld a, ld b) {
    ld aa = std::fabsl(a), bb = std::fabsl(b);
    if (aa > bb) { ld r = bb / aa; return aa * std::sqrt(1.0L + r * r); }
    if (bb == 0.0L) return 0.0L;
    ld r = aa / bb;
    return bb * std::sqrt(1.0L + r * r);
}

// Householder tridiagonalization of real symmetric n x n matrix A (row-major).
// Overwrites A with orthogonal Q; outputs diagonal d and subdiagonal e (e[0] = 0).
void tred2(std::vector<ld>& a, int n, std::vector<ld>& d, std::vector<ld>& e) {
    d.assign(n, 0.0L);
    e.assign(n, 0.0L);
    for (int i = n - 1; i > 0; --i) {
        int l = i - 1;
        ld h = 0.0L, scale = 0.0L;
        if (l > 0) {
            for (int k = 0; k < i; ++k) scale += std::fabsl(a[i * n + k]);
            if (scale == 0.0L) {
                e[i] = a[i * n + l];
            } else {
                for (int k = 0; k < i; ++k) {
                    a[i * n + k] /= scale;
                    h += a[i * n + k] * a[i * n + k];
                }
                ld f = a[i * n + l];
                ld g = (f >= 0.0L ? -std::sqrt(h) : std::sqrt(h));
                e[i] = scale * g;
                h -= f * g;
                a[i * n + l] = f - g;
                f = 0.0L;
                for (int j = 0; j < i; ++j) {
                    a[j * n + i] = a[i * n + j] / h;
                    g = 0.0L;
                    for (int k = 0; k <= j; ++k) g += a[j * n + k] * a[i * n + k];
                    for (int k = j + 1; k < i; ++k) g += a[k * n + j] * a[i * n + k];
                    e[j] = g / h;
                    f += e[j] * a[i * n + j];
                }
                ld hh = f / (h + h);
                for (int j = 0; j < i; ++j) {
                    f = a[i * n + j];
                    e[j] = g = e[j] - hh * f;
                    for (int k = 0; k <= j; ++k) {
                        a[j * n + k] -= (f * e[k] + g * a[i * n + k]);
                    }
                }
            }
        } else {
            e[i] = a[i * n + l];
        }
        d[i] = h;
    }
    d[0] = 0.0L;
    e[0] = 0.0L;
    for (int i = 0; i < n; ++i) {
        if (d[i] != 0.0L) {
            for (int j = 0; j < i; ++j) {
                ld g = 0.0L;
                for (int k = 0; k < i; ++k) g += a[i * n + k] * a[k * n + j];
                for (int k = 0; k < i; ++k) a[k * n + j] -= g * a[k * n + i];
            }
        }
        d[i] = a[i * n + i];
        a[i * n + i] = 1.0L;
        for (int j = 0; j < i; ++j) a[j * n + i] = a[i * n + j] = 0.0L;
    }
}

// Implicit QL algorithm for symmetric tridiagonal matrix with diagonal d, off-diag e (e[0] ignored, shifted left).
// z (n x n row-major) initialized to Q (from tred2) or I (if pure tridiagonal).
void tqli(std::vector<ld>& d, std::vector<ld>& e, int n, std::vector<ld>& z) {
    for (int i = 1; i < n; ++i) e[i - 1] = e[i];
    e[n - 1] = 0.0L;
    for (int l = 0; l < n; ++l) {
        int iter = 0;
        int m;
        do {
            for (m = l; m < n - 1; ++m) {
                ld dd = std::fabsl(d[m]) + std::fabsl(d[m + 1]);
                if (std::fabsl(e[m]) + dd == dd) break;
            }
            if (m != l) {
                if (++iter > 120) throw std::runtime_error("tqli failed to converge");
                ld g = (d[l + 1] - d[l]) / (2.0L * e[l]);
                ld r = pythag(g, 1.0L);
                g = d[m] - d[l] + e[l] / (g + (g >= 0.0L ? r : -r));
                ld s = 1.0L, c = 1.0L, p = 0.0L;
                int i;
                for (i = m - 1; i >= l; --i) {
                    ld f = s * e[i];
                    ld b = c * e[i];
                    e[i + 1] = (r = pythag(f, g));
                    if (r == 0.0L) {
                        d[i + 1] -= p;
                        e[m] = 0.0L;
                        break;
                    }
                    s = f / r;
                    c = g / r;
                    g = d[i + 1] - p;
                    r = (d[i] - g) * s + 2.0L * c * b;
                    p = s * r;
                    d[i + 1] = g + p;
                    g = c * r - b;
                    for (int k = 0; k < n; ++k) {
                        f = z[k * n + i + 1];
                        z[k * n + i + 1] = s * z[k * n + i] + c * f;
                        z[k * n + i] = c * z[k * n + i] - s * f;
                    }
                }
                if (r == 0.0L && i >= l) continue;
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0L;
            }
        } while (m != l);
    }
}

struct EigResult {
    std::vector<ld> vals;   // sorted descending (0 = lam1 >= lam2 >= ...)
    std::vector<ld> vecs;   // row-major (n x n), column k is eigenvector k
    ld max_res = 0.0L;
    ld max_orth = 0.0L;
};

EigResult eig_sym_dense(const std::vector<ld>& S_orig, int n, int check_k = 6) {
    std::vector<ld> a = S_orig;
    std::vector<ld> d, e;
    tred2(a, n, d, e);
    tqli(d, e, n, a);
    std::vector<int> idx(n);
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](int i, int j) { return d[i] > d[j]; });
    EigResult res;
    res.vals.resize(n);
    res.vecs.assign(n * n, 0.0L);
    for (int col = 0; col < n; ++col) {
        int src = idx[col];
        res.vals[col] = d[src];
        for (int row = 0; row < n; ++row) res.vecs[row * n + col] = a[row * n + src];
    }
    int ck = std::min(n, check_k);
    ld mres = 0.0L, morth = 0.0L;
    for (int c = 0; c < ck; ++c) {
        ld lam = res.vals[c];
        for (int r = 0; r < n; ++r) {
            ld acc = 0.0L;
            for (int k = 0; k < n; ++k) acc += S_orig[r * n + k] * res.vecs[k * n + c];
            mres = std::max(mres, std::fabsl(acc - lam * res.vecs[r * n + c]));
        }
        for (int c2 = 0; c2 < ck; ++c2) {
            ld dot = 0.0L;
            for (int r = 0; r < n; ++r) dot += res.vecs[r * n + c] * res.vecs[r * n + c2];
            ld tgt = (c == c2 ? 1.0L : 0.0L);
            morth = std::max(morth, std::fabsl(dot - tgt));
        }
    }
    res.max_res = mres;
    res.max_orth = morth;
    return res;
}

EigResult eig_sym_tridiag(const std::vector<ld>& diag, const std::vector<ld>& off, int n, int check_k = 6) {
    // off has length n-1: off[i] connects i and i+1
    std::vector<ld> d = diag;
    std::vector<ld> e(n, 0.0L);
    for (int i = 0; i < n - 1; ++i) e[i + 1] = off[i];
    std::vector<ld> z(n * n, 0.0L);
    for (int i = 0; i < n; ++i) z[i * n + i] = 1.0L;
    tqli(d, e, n, z);
    std::vector<int> idx(n);
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](int i, int j) { return d[i] > d[j]; });
    EigResult res;
    res.vals.resize(n);
    res.vecs.assign(n * n, 0.0L);
    for (int col = 0; col < n; ++col) {
        int src = idx[col];
        res.vals[col] = d[src];
        for (int row = 0; row < n; ++row) res.vecs[row * n + col] = z[row * n + src];
    }
    int ck = std::min(n, check_k);
    ld mres = 0.0L, morth = 0.0L;
    for (int c = 0; c < ck; ++c) {
        ld lam = res.vals[c];
        for (int r = 0; r < n; ++r) {
            ld acc = diag[r] * res.vecs[r * n + c];
            if (r > 0) acc += off[r - 1] * res.vecs[(r - 1) * n + c];
            if (r + 1 < n) acc += off[r] * res.vecs[(r + 1) * n + c];
            mres = std::max(mres, std::fabsl(acc - lam * res.vecs[r * n + c]));
        }
        for (int c2 = 0; c2 < ck; ++c2) {
            ld dot = 0.0L;
            for (int r = 0; r < n; ++r) dot += res.vecs[r * n + c] * res.vecs[r * n + c2];
            morth = std::max(morth, std::fabsl(dot - (c == c2 ? 1.0L : 0.0L)));
        }
    }
    res.max_res = mres;
    res.max_orth = morth;
    return res;
}

// ---------- Helpers for thermodynamic distances ----------
double dist_l1(const std::vector<double>& p, const std::vector<double>& pi) {
    double s = 0.0;
    for (size_t i = 0; i < p.size(); ++i) s += std::fabs(p[i] - pi[i]);
    return s;
}
double dist_kl(const std::vector<double>& p, const std::vector<double>& pi) {
    double s = 0.0;
    for (size_t i = 0; i < p.size(); ++i) {
        if (p[i] > 1e-300 && pi[i] > 1e-300) s += p[i] * std::log(p[i] / pi[i]);
    }
    return s;
}
double dist_chi2(const std::vector<double>& p, const std::vector<double>& pi) {
    double s = 0.0;
    for (size_t i = 0; i < p.size(); ++i) {
        double d = p[i] - pi[i];
        s += (d * d) / pi[i];
    }
    return s;
}

// Exact 3-state Bragg-Williams Kurtz N->infty model
struct BWParams {
    std::array<double, 3> E;
    std::array<double, 3> g;
    double J;
    double B[3][3];
};

std::array<double, 3> bw_mf_eq(const BWParams& bp, double T) {
    // Global minimum of f(p) = sum p_a E_a - 0.5 J sum p_a^2 + T sum p_a ln(p_a / g_a)
    double best_f = 1e300;
    std::array<double, 3> best_p = {1.0, 0.0, 0.0};
    auto eval_f = [&](const std::array<double, 3>& p) {
        double f = 0.0;
        for (int a = 0; a < 3; ++a) {
            f += p[a] * bp.E[a] - 0.5 * bp.J * p[a] * p[a];
            if (p[a] > 1e-300) f += T * p[a] * std::log(p[a] / bp.g[a]);
        }
        return f;
    };
    const std::array<double, 3> starts[] = {
        {0.99, 0.005, 0.005}, {0.005, 0.99, 0.005}, {0.005, 0.005, 0.99}, {0.34, 0.33, 0.33}
    };
    for (const auto& s : starts) {
        std::array<double, 3> p = s;
        for (int it = 0; it < 400; ++it) {
            double lm[3], mx = -1e300;
            for (int a = 0; a < 3; ++a) {
                lm[a] = std::log(bp.g[a]) - (bp.E[a] - bp.J * p[a]) / T;
                mx = std::max(mx, lm[a]);
            }
            double Z = 0.0;
            double pn[3];
            for (int a = 0; a < 3; ++a) { pn[a] = std::exp(lm[a] - mx); Z += pn[a]; }
            double err = 0.0;
            for (int a = 0; a < 3; ++a) {
                pn[a] /= Z;
                err += std::fabs(pn[a] - p[a]);
                p[a] = 0.5 * p[a] + 0.5 * pn[a];
            }
            if (err < 1e-15) break;
        }
        double f = eval_f(p);
        if (f < best_f) { best_f = f; best_p = p; }
    }
    return best_p;
}

std::array<double, 3> bw_ode_rhs(const BWParams& bp, double Tb, const std::array<double, 3>& p) {
    double G = bp.g[0] + bp.g[1] + bp.g[2];
    std::array<double, 3> dp = {0.0, 0.0, 0.0};
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            if (a == b) continue;
            double dE = (bp.E[b] - bp.E[a]) - bp.J * (p[b] - p[a]);
            double w = (bp.g[b] / G) * std::exp(-bp.B[a][b] / Tb - 0.5 * dE / Tb);
            double flux = p[a] * w;
            dp[a] -= flux;
            dp[b] += flux;
        }
    }
    return dp;
}

std::array<double, 3> bw_rk4_step(const BWParams& bp, double Tb, const std::array<double, 3>& p, double dt) {
    auto k1 = bw_ode_rhs(bp, Tb, p);
    std::array<double, 3> p2, p3, p4;
    for (int a = 0; a < 3; ++a) p2[a] = p[a] + 0.5 * dt * k1[a];
    auto k2 = bw_ode_rhs(bp, Tb, p2);
    for (int a = 0; a < 3; ++a) p3[a] = p[a] + 0.5 * dt * k2[a];
    auto k3 = bw_ode_rhs(bp, Tb, p3);
    for (int a = 0; a < 3; ++a) p4[a] = p[a] + dt * k3[a];
    auto k4 = bw_ode_rhs(bp, Tb, p4);
    std::array<double, 3> out;
    double s = 0.0;
    for (int a = 0; a < 3; ++a) {
        out[a] = std::max(0.0, p[a] + (dt / 6.0) * (k1[a] + 2.0 * k2[a] + 2.0 * k3[a] + k4[a]));
        s += out[a];
    }
    for (int a = 0; a < 3; ++a) out[a] /= s;
    return out;
}

// 2x2 Jacobian in reduced coordinates (p1, p2), p3 = 1 - p1 - p2
struct Jac2 {
    double lam2, lam3;
    double v2[2], v3[2];
    double l2[2], l3[2]; // biorthogonal left eigenvectors
};

Jac2 bw_mf_jacobian(const BWParams& bp, double Tb, const std::array<double, 3>& ps) {
    auto rhs2 = [&](double p1, double p2) {
        std::array<double, 3> p = {p1, p2, 1.0 - p1 - p2};
        auto d = bw_ode_rhs(bp, Tb, p);
        return std::pair<double, double>(d[0], d[1]);
    };
    const double eps = 1e-7;
    double J[2][2];
    auto xp = rhs2(ps[0] + eps, ps[1]);
    auto xm = rhs2(ps[0] - eps, ps[1]);
    auto yp = rhs2(ps[0], ps[1] + eps);
    auto ym = rhs2(ps[0], ps[1] - eps);
    J[0][0] = (xp.first - xm.first) / (2.0 * eps);
    J[1][0] = (xp.second - xm.second) / (2.0 * eps);
    J[0][1] = (yp.first - ym.first) / (2.0 * eps);
    J[1][1] = (yp.second - ym.second) / (2.0 * eps);
    double tr = J[0][0] + J[1][1];
    double det = J[0][0] * J[1][1] - J[0][1] * J[1][0];
    double disc = std::sqrt(std::max(0.0, tr * tr - 4.0 * det));
    double e1 = 0.5 * (tr + disc); // closer to 0 (slowest: lam2)
    double e2 = 0.5 * (tr - disc); // faster: lam3
    auto get_rv = [&](double lam, double v[2]) {
        double a = J[0][0] - lam, b = J[0][1];
        double c = J[1][0], d = J[1][1] - lam;
        if (std::fabs(a) + std::fabs(b) >= std::fabs(c) + std::fabs(d)) {
            v[0] = -b; v[1] = a;
        } else {
            v[0] = d; v[1] = -c;
        }
        double nrm = std::hypot(v[0], v[1]);
        v[0] /= nrm; v[1] /= nrm;
    };
    Jac2 out;
    out.lam2 = e1; out.lam3 = e2;
    get_rv(e1, out.v2);
    get_rv(e2, out.v3);
    double dV = out.v2[0] * out.v3[1] - out.v2[1] * out.v3[0];
    out.l2[0] = out.v3[1] / dV; out.l2[1] = -out.v3[0] / dV;
    out.l3[0] = -out.v2[1] / dV; out.l3[1] = out.v2[0] / dV;
    return out;
}

double bw_mf_a2_lin(const BWParams& bp, const Jac2& jac, const std::array<double, 3>& ps, double T0) {
    auto p0 = bw_mf_eq(bp, T0);
    return jac.l2[0] * (p0[0] - ps[0]) + jac.l2[1] * (p0[1] - ps[1]);
}

// Nonlinear asymptotic slow-mode coefficient: integrate ODE to t_end and project onto l2 * exp(-lam2 * t_end)
double bw_mf_a2_nl(const BWParams& bp, double Tb, const Jac2& jac, const std::array<double, 3>& ps, double T0) {
    auto p = bw_mf_eq(bp, T0);
    double t_end = std::min(15.0 / std::fabs(jac.lam2), 1.5e4);
    double gap = std::fabs(jac.lam3 - jac.lam2);
    if (gap > 0.0) t_end = std::min(t_end, std::max(8.0 / gap, 2.0 / std::fabs(jac.lam2)));
    int nsteps = 4000;
    double dt = t_end / nsteps;
    for (int s = 0; s < nsteps; ++s) p = bw_rk4_step(bp, Tb, p, dt);
    double amp = jac.l2[0] * (p[0] - ps[0]) + jac.l2[1] * (p[1] - ps[1]);
    return amp * std::exp(-jac.lam2 * t_end);
}

// Exact finite-N simplex builder for 3-state Bragg-Williams model
struct SimplexSpec {
    int N;
    int M;
    std::vector<std::array<int, 3>> states;
    std::vector<ld> log_deg;
    std::vector<ld> E;
    std::vector<ld> pi;
    ld lam2, lam3, lam4;
    ld max_db_err;
    ld max_res, max_orth;
    ld lZ;
    std::vector<ld> lp_norm;
    std::vector<ld> v2_sym; // eigenvector of S (column 1)
};

SimplexSpec solve_bw_finite_N(const BWParams& bp, int N, double Tb) {
    SimplexSpec out;
    out.N = N;
    std::map<std::pair<int, int>, int> imap;
    ld lgN = std::lgamma(static_cast<ld>(N + 1));
    ld lg_g[3] = {std::log(static_cast<ld>(bp.g[0])), std::log(static_cast<ld>(bp.g[1])), std::log(static_cast<ld>(bp.g[2]))};
    ld G = static_cast<ld>(bp.g[0] + bp.g[1] + bp.g[2]);
    for (int a = 0; a <= N; ++a) {
        for (int b = 0; b <= N - a; ++b) {
            int c = N - a - b;
            imap[{a, b}] = static_cast<int>(out.states.size());
            out.states.push_back({a, b, c});
            ld ldval = lgN - std::lgamma(static_cast<ld>(a + 1)) - std::lgamma(static_cast<ld>(b + 1)) - std::lgamma(static_cast<ld>(c + 1))
                       + a * lg_g[0] + b * lg_g[1] + c * lg_g[2];
            out.log_deg.push_back(ldval);
            ld Eval = static_cast<ld>(bp.E[0]) * a + static_cast<ld>(bp.E[1]) * b + static_cast<ld>(bp.E[2]) * c
                      - 0.5L * static_cast<ld>(bp.J) * static_cast<ld>(a * a + b * b + c * c) / static_cast<ld>(N);
            out.E.push_back(Eval);
        }
    }
    int M = static_cast<int>(out.states.size());
    out.M = M;
    ld lmax = -1e300L;
    std::vector<ld> lp(M);
    for (int k = 0; k < M; ++k) {
        lp[k] = out.log_deg[k] - out.E[k] / static_cast<ld>(Tb);
        lmax = std::max(lmax, lp[k]);
    }
    ld Z = 0.0L;
    out.pi.resize(M);
    out.lp_norm.resize(M);
    for (int k = 0; k < M; ++k) {
        out.lp_norm[k] = lp[k] - lmax;
        out.pi[k] = safe_exp(out.lp_norm[k]);
        Z += out.pi[k];
    }
    out.lZ = std::log(Z);
    for (int k = 0; k < M; ++k) out.pi[k] /= Z;

    std::vector<ld> S(M * M, 0.0L);
    ld max_db = 0.0L;
    for (int k = 0; k < M; ++k) {
        auto cnt = out.states[k];
        for (int sf = 0; sf < 3; ++sf) {
            if (cnt[sf] == 0) continue;
            for (int st = 0; st < 3; ++st) {
                if (st == sf) continue;
                auto nc = cnt;
                nc[sf] -= 1; nc[st] += 1;
                int k2 = imap[{nc[0], nc[1]}];
                ld dE = out.E[k2] - out.E[k];
                ld r_fwd = (static_cast<ld>(cnt[sf]) / static_cast<ld>(N)) * (static_cast<ld>(bp.g[st]) / G)
                           * safe_exp(-static_cast<ld>(bp.B[sf][st]) / static_cast<ld>(Tb) - 0.5L * dE / static_cast<ld>(Tb));
                ld r_bwd = (static_cast<ld>(nc[st]) / static_cast<ld>(N)) * (static_cast<ld>(bp.g[sf]) / G)
                           * safe_exp(-static_cast<ld>(bp.B[st][sf]) / static_cast<ld>(Tb) + 0.5L * dE / static_cast<ld>(Tb));
                // Check detailed balance using log ratio to avoid overflow
                ld log_pi_ratio = (out.log_deg[k] - out.E[k] / static_cast<ld>(Tb)) - (out.log_deg[k2] - out.E[k2] / static_cast<ld>(Tb));
                ld log_rate_ratio = std::log(r_fwd) - std::log(r_bwd);
                max_db = std::max(max_db, std::fabsl(log_pi_ratio + log_rate_ratio));
                // Symmetrized off-diagonal: sqrt(r_fwd * r_bwd)
                ld s_off = std::sqrt(r_fwd * r_bwd);
                S[k2 * M + k] = s_off;
                S[k * M + k] -= r_fwd;
            }
        }
    }
    out.max_db_err = max_db;
    auto eig = eig_sym_dense(S, M, 5);
    out.lam2 = eig.vals[1];
    out.lam3 = eig.vals[2];
    out.lam4 = (M > 3 ? eig.vals[3] : 0.0L);
    out.max_res = eig.max_res;
    out.max_orth = eig.max_orth;
    out.v2_sym.resize(M);
    for (int k = 0; k < M; ++k) out.v2_sym[k] = eig.vecs[k * M + 1];
    // Orient sign so state (N, 0, 0) gives positive overlap
    if (out.v2_sym[imap[{N, 0}]] < 0.0L) {
        for (int k = 0; k < M; ++k) out.v2_sym[k] = -out.v2_sym[k];
    }
    return out;
}

ld eval_bw_a2(const SimplexSpec& sp, double T0) {
    ld lmax = -1e300L;
    std::vector<ld> lp(sp.M);
    for (int k = 0; k < sp.M; ++k) {
        lp[k] = sp.log_deg[k] - sp.E[k] / static_cast<ld>(T0);
        lmax = std::max(lmax, lp[k]);
    }
    ld Z = 0.0L;
    for (int k = 0; k < sp.M; ++k) Z += safe_exp(lp[k] - lmax);
    ld lZ0 = std::log(Z);
    // Compute p0[k] / sqrt(pi[k]) in log space to avoid underflow at larger N.
    ld acc = 0.0L;
    for (int k = 0; k < sp.M; ++k) {
        ld log_ratio = (lp[k] - lmax - lZ0) - 0.5L * (sp.lp_norm[k] - sp.lZ);
        if (log_ratio > -1000.0L) {
            acc += safe_exp(log_ratio) * sp.v2_sym[k];
        }
    }
    return acc;
}

// ---------- Module B: 1D Fokker-Planck ----------
double triple_well_U(double x, double B12) {
    double w1 = 12.0 * x * x;
    double w2 = 0.8 * (x + 1.8) * (x + 1.8) + 0.10;
    double w3 = 0.08 * (x - 3.2) * (x - 3.2) + 0.24;
    double s = 0.12;
    double m = std::min({w1, w2, w3});
    double U = m - s * std::log(std::exp(-(w1 - m) / s) + std::exp(-(w2 - m) / s) + std::exp(-(w3 - m) / s));
    U += B12 * std::exp(-14.0 * (x + 0.85) * (x + 0.85)) + 0.45 * std::exp(-14.0 * (x - 0.90) * (x - 0.90));
    return U;
}

struct FPResult {
    double Tt;
    ld lam2, lam3;
    ld max_res, max_orth;
    bool has_zero;
    double T_sm;
    double a2_cold, a2_peak, a2_end;
    double T_peak;
    double t_cross_l1, t_cross_kl, t_cross_chi2;
    double Tc_test, Tw_test;
};

FPResult solve_fp_1d(const std::vector<double>& xs, const std::vector<double>& U_raw, double Tb, bool compute_crossings, double x_split = 0.90) {
    int nx = static_cast<int>(xs.size());
    double dx = xs[1] - xs[0];
    double Umin = *std::min_element(U_raw.begin(), U_raw.end());
    std::vector<double> U(nx);
    for (int i = 0; i < nx; ++i) U[i] = U_raw[i] - Umin;

    auto p_hi = [&](double T) {
        std::vector<double> lp(nx);
        double mx = -1e300;
        for (int i = 0; i < nx; ++i) { lp[i] = -U[i] / T; mx = std::max(mx, lp[i]); }
        double Z = 0.0, hi = 0.0;
        for (int i = 0; i < nx; ++i) {
            double w = std::exp(lp[i] - mx);
            Z += w;
            if (xs[i] > x_split) hi += w;
        }
        return hi / Z;
    };
    double Tt = -1.0;
    for (int k = 0; k < 400; ++k) {
        double T1 = 0.02 + 1.5 * k / 400.0;
        double T2 = 0.02 + 1.5 * (k + 1) / 400.0;
        double f1 = p_hi(T1) - 0.5, f2 = p_hi(T2) - 0.5;
        if (f1 <= 0.0 && f2 >= 0.0) {
            double lo = T1, hi = T2;
            for (int it = 0; it < 60; ++it) {
                double mid = 0.5 * (lo + hi);
                if (p_hi(mid) < 0.5) lo = mid; else hi = mid;
            }
            Tt = 0.5 * (lo + hi);
            break;
        }
    }

    std::vector<ld> lp(nx);
    ld mx = -1e300L;
    for (int i = 0; i < nx; ++i) { lp[i] = -static_cast<ld>(U[i]) / static_cast<ld>(Tb); mx = std::max(mx, lp[i]); }
    ld Z = 0.0L;
    std::vector<ld> pi(nx);
    for (int i = 0; i < nx; ++i) { pi[i] = safe_exp(lp[i] - mx); Z += pi[i]; }
    for (int i = 0; i < nx; ++i) pi[i] /= Z;

    std::vector<ld> diag(nx, 0.0L), off(nx - 1, 0.0L);
    ld inv_dx2 = 1.0L / (static_cast<ld>(dx) * static_cast<ld>(dx));
    for (int i = 0; i < nx - 1; ++i) {
        ld dU = static_cast<ld>(U[i + 1] - U[i]);
        ld rf = inv_dx2 * safe_exp(-dU / (2.0L * static_cast<ld>(Tb)));
        ld rb = inv_dx2 * safe_exp(dU / (2.0L * static_cast<ld>(Tb)));
        off[i] = std::sqrt(rf * rb);
        diag[i] -= rf;
        diag[i + 1] -= rb;
    }
    auto eig = eig_sym_tridiag(diag, off, nx, 4);
    auto a2_of = [&](double T0) -> ld {
        std::vector<ld> l0(nx);
        ld m0 = -1e300L;
        for (int i = 0; i < nx; ++i) { l0[i] = -static_cast<ld>(U[i]) / static_cast<ld>(T0); m0 = std::max(m0, l0[i]); }
        ld Z0 = 0.0L;
        std::vector<ld> p0(nx);
        for (int i = 0; i < nx; ++i) { p0[i] = safe_exp(l0[i] - m0); Z0 += p0[i]; }
        ld acc = 0.0L;
        for (int i = 0; i < nx; ++i) acc += ((p0[i] / Z0) / std::sqrt(pi[i])) * eig.vecs[i * nx + 1];
        return acc;
    };

    ld sgn = (a2_of(0.02) >= 0.0L ? 1.0L : -1.0L);
    FPResult out{};
    out.Tt = Tt;
    out.lam2 = eig.vals[1];
    out.lam3 = eig.vals[2];
    out.max_res = eig.max_res;
    out.max_orth = eig.max_orth;
    out.has_zero = false;
    out.T_sm = -1.0;
    out.t_cross_l1 = out.t_cross_kl = out.t_cross_chi2 = -1.0;
    out.Tc_test = out.Tw_test = -1.0;

    double Tmax_scan = (Tt > 0.0 ? Tt * 0.995 : Tb * 0.95);
    int nscan = 80;
    double prev_T = 0.02;
    ld prev_a = sgn * a2_of(prev_T);
    out.a2_cold = static_cast<double>(prev_a);
    double peak_abs = 0.0;
    out.a2_peak = static_cast<double>(prev_a);
    out.T_peak = prev_T;
    for (int k = 1; k <= nscan; ++k) {
        double T0 = 0.02 + (Tmax_scan - 0.02) * k / nscan;
        ld a = sgn * a2_of(T0);
        if (!out.has_zero && prev_a * a <= 0.0L) {
            double lo = prev_T, hi = T0;
            ld flo = prev_a;
            for (int it = 0; it < 60; ++it) {
                double mid = 0.5 * (lo + hi);
                ld fmid = sgn * a2_of(mid);
                if (flo * fmid <= 0.0L) hi = mid; else { lo = mid; flo = fmid; }
            }
            out.has_zero = true;
            out.T_sm = 0.5 * (lo + hi);
        }
        if (out.has_zero && std::fabsl(a) > peak_abs) {
            peak_abs = static_cast<double>(std::fabsl(a));
            out.a2_peak = static_cast<double>(a);
            out.T_peak = T0;
        }
        prev_T = T0; prev_a = a;
    }
    out.a2_end = static_cast<double>(prev_a);

    if (compute_crossings && out.has_zero) {
        // Test Tc = T_sm (strong inverse Mpemba!) vs Tw = T_peak (< Tt)
        out.Tc_test = out.T_sm;
        out.Tw_test = out.T_peak;
        auto evolve_coeff = [&](double T0) {
            std::vector<ld> l0(nx);
            ld m0 = -1e300L;
            for (int i = 0; i < nx; ++i) { l0[i] = -static_cast<ld>(U[i]) / static_cast<ld>(T0); m0 = std::max(m0, l0[i]); }
            ld Z0 = 0.0L;
            std::vector<ld> p0(nx);
            for (int i = 0; i < nx; ++i) { p0[i] = safe_exp(l0[i] - m0); Z0 += p0[i]; }
            std::vector<double> c(nx, 0.0);
            for (int m = 0; m < nx; ++m) {
                ld acc = 0.0L;
                for (int i = 0; i < nx; ++i) acc += ((p0[i] / Z0) / std::sqrt(pi[i])) * eig.vecs[i * nx + m];
                c[m] = static_cast<double>(acc);
            }
            return c;
        };
        auto cc = evolve_coeff(out.Tc_test);
        auto cw = evolve_coeff(out.Tw_test);
        std::vector<double> pid(nx);
        for (int i = 0; i < nx; ++i) pid[i] = static_cast<double>(pi[i]);
        auto p_at = [&](const std::vector<double>& c, double t) {
            std::vector<double> p(nx, 0.0);
            std::vector<double> ec(nx);
            for (int m = 0; m < nx; ++m) ec[m] = c[m] * std::exp(static_cast<double>(eig.vals[m]) * t);
            for (int i = 0; i < nx; ++i) {
                double s = 0.0;
                for (int m = 0; m < nx; ++m) s += ec[m] * static_cast<double>(eig.vecs[i * nx + m]);
                p[i] = std::max(0.0, s * std::sqrt(pid[i]));
            }
            return p;
        };
        double prev_dl1 = 0.0, prev_dkl = 0.0, prev_dchi = 0.0;
        for (int s = 0; s <= 1200; ++s) {
            double t = 0.02 * s;
            auto pc = p_at(cc, t), pw = p_at(cw, t);
            double dl1 = dist_l1(pw, pid) - dist_l1(pc, pid);
            double dkl = dist_kl(pw, pid) - dist_kl(pc, pid);
            double dchi = dist_chi2(pw, pid) - dist_chi2(pc, pid);
            if (s > 0) {
                if (out.t_cross_l1 < 0 && prev_dl1 < 0 && dl1 >= 0) out.t_cross_l1 = t;
                if (out.t_cross_kl < 0 && prev_dkl < 0 && dkl >= 0) out.t_cross_kl = t;
                if (out.t_cross_chi2 < 0 && prev_dchi < 0 && dchi >= 0) out.t_cross_chi2 = t;
            }
            prev_dl1 = dl1; prev_dkl = dkl; prev_dchi = dchi;
        }
    }
    return out;
}

// ---------- Module C: Canonical mean-field spin models (BC, BEG, q=3 Potts) ----------
struct SpinScan {
    std::string name;
    std::string dyn;
    double Tb;
    double Tt_approx;
    int mode_idx;
    ld lam_slow, lam_next;
    ld max_res, max_orth;
    bool mono_below_Tt;
    bool has_zero_below_Tt;
    double a_cold, a_mid, a_end;
};

SpinScan solve_beg_spin(const std::string& name, int N, double J, double K, double D, double Tb,
                        const std::string& dyn, double Tt_approx, bool is_potts = false) {
    std::vector<std::array<int, 3>> states;
    std::map<std::pair<int, int>, int> imap;
    std::vector<ld> ldeg, E;
    ld lgN = std::lgamma(static_cast<ld>(N + 1));
    for (int a = 0; a <= N; ++a) {
        for (int b = 0; b <= N - a; ++b) {
            int c = N - a - b;
            imap[{a, b}] = static_cast<int>(states.size());
            states.push_back({a, b, c});
            ldeg.push_back(lgN - std::lgamma(static_cast<ld>(a + 1)) - std::lgamma(static_cast<ld>(b + 1)) - std::lgamma(static_cast<ld>(c + 1)));
            if (is_potts) {
                E.push_back(-0.5L * static_cast<ld>(J) * static_cast<ld>(a * a + b * b + c * c) / static_cast<ld>(N));
            } else {
                ld mag = static_cast<ld>(a - c);
                ld q = static_cast<ld>(a + c);
                E.push_back(-0.5L * static_cast<ld>(J) * mag * mag / static_cast<ld>(N)
                            - 0.5L * static_cast<ld>(K) * q * q / static_cast<ld>(N) + static_cast<ld>(D) * q);
            }
        }
    }
    int M = static_cast<int>(states.size());
    std::vector<ld> lp(M);
    ld mx = -1e300L;
    for (int k = 0; k < M; ++k) { lp[k] = ldeg[k] - E[k] / static_cast<ld>(Tb); mx = std::max(mx, lp[k]); }
    ld Z = 0.0L;
    std::vector<ld> pi(M);
    for (int k = 0; k < M; ++k) { pi[k] = safe_exp(lp[k] - mx); Z += pi[k]; }
    for (int k = 0; k < M; ++k) pi[k] /= Z;
    std::vector<ld> S(M * M, 0.0L);
    for (int k = 0; k < M; ++k) {
        auto cnt = states[k];
        for (int sf = 0; sf < 3; ++sf) {
            if (cnt[sf] == 0) continue;
            for (int st = 0; st < 3; ++st) {
                if (st == sf) continue;
                auto nc = cnt; nc[sf] -= 1; nc[st] += 1;
                int k2 = imap[{nc[0], nc[1]}];
                ld dE = E[k2] - E[k];
                ld rate = static_cast<ld>(cnt[sf]) / static_cast<ld>(N);
                if (dyn == "glauber") rate *= 1.0L / (1.0L + safe_exp(dE / static_cast<ld>(Tb)));
                else rate *= std::min(1.0L, safe_exp(-dE / static_cast<ld>(Tb)));
                S[k2 * M + k] += rate * std::sqrt(pi[k] / pi[k2]);
                S[k * M + k] -= rate;
            }
        }
    }
    // symmetrize tiny float rounding
    for (int i = 0; i < M; ++i)
        for (int j = i + 1; j < M; ++j)
            S[i * M + j] = S[j * M + i] = 0.5L * (S[i * M + j] + S[j * M + i]);
    auto eig = eig_sym_dense(S, M, 8);
    int nT = 16;
    std::vector<double> Ts(nT);
    for (int i = 0; i < nT; ++i) Ts[i] = 0.03 + (Tt_approx * 0.96 - 0.03) * i / (nT - 1);
    auto ov_col = [&](double T0, int col) -> ld {
        std::vector<ld> l0(M); ld m0 = -1e300L;
        for (int k = 0; k < M; ++k) { l0[k] = ldeg[k] - E[k] / static_cast<ld>(T0); m0 = std::max(m0, l0[k]); }
        ld Z0 = 0.0L; std::vector<ld> p0(M);
        for (int k = 0; k < M; ++k) { p0[k] = safe_exp(l0[k] - m0); Z0 += p0[k]; }
        ld acc = 0.0L;
        for (int k = 0; k < M; ++k) acc += ((p0[k] / Z0) / std::sqrt(pi[k])) * eig.vecs[k * M + col];
        return acc;
    };
    int mode = 1;
    for (int col = 1; col < 8; ++col) {
        ld mabs = 0.0L;
        for (int i = 0; i < nT; ++i) mabs = std::max(mabs, std::fabsl(ov_col(Ts[i], col)));
        if (mabs > 1e-6L) { mode = col; break; }
    }
    std::vector<ld> av(nT);
    for (int i = 0; i < nT; ++i) av[i] = ov_col(Ts[i], mode);
    ld sgn = (av[0] >= 0.0L ? 1.0L : -1.0L);
    for (int i = 0; i < nT; ++i) av[i] *= sgn;
    bool mono = true, zero = false;
    for (int i = 0; i < nT - 1; ++i) {
        if (std::fabsl(av[i + 1]) > std::fabsl(av[i]) + 1e-9L) mono = false;
        if (av[i] * av[i + 1] < 0.0L) zero = true;
    }
    return {name, dyn, Tb, Tt_approx, mode, eig.vals[mode], eig.vals[mode + 1], eig.max_res, eig.max_orth,
            mono, zero, static_cast<double>(av[0]), static_cast<double>(av[nT / 2]), static_cast<double>(av[nT - 1])};
}

// ---------- Module D1: Microscopic BW-S Gillespie CTMC ----------
struct BwsFptSummary {
    double mfpt_05_c, se_05_c, mfpt_05_w, se_05_w;
    double mfpt_075_c, se_075_c, mfpt_075_w, se_075_w;
    double mfpt_090_c, se_090_c, mfpt_090_w, se_090_w;
    double median_05_c, median_05_w;
    double surv_05_c_t10, surv_05_w_t10;
    double surv_05_c_t20, surv_05_w_t20;
    double surv_05_c_t40, surv_05_w_t40;
    int censored_090_c, censored_090_w;
};

BwsFptSummary run_bws_ctmc(const BWParams& bp, int N, double Tc, double Tw, double Tb, int n_traj,
                           uint64_t seed, std::vector<double>& times, std::vector<double>& p2c, std::vector<double>& p2w,
                           std::vector<double>& p3c, std::vector<double>& p3w,
                           std::vector<double>& l1c, std::vector<double>& l1w) {
    Rng rng(seed);
    double G = bp.g[0] + bp.g[1] + bp.g[2];
    auto ps_b = bw_mf_eq(bp, Tb);
    auto sample_eq = [&](double T0) -> std::array<int, 3> {
        // Exact multinomial-weighted simplex equilibrium via log-prob CDF
        std::vector<std::array<int, 3>> sts;
        std::vector<double> lp;
        double lgN = std::lgamma(static_cast<double>(N + 1));
        double lgg[3] = {std::log(bp.g[0]), std::log(bp.g[1]), std::log(bp.g[2])};
        double mx = -1e300;
        for (int a = 0; a <= N; ++a) {
            for (int b = 0; b <= N - a; ++b) {
                int c = N - a - b;
                double ld0 = lgN - std::lgamma(a + 1.0) - std::lgamma(b + 1.0) - std::lgamma(c + 1.0)
                             + a * lgg[0] + b * lgg[1] + c * lgg[2];
                double E0 = bp.E[0] * a + bp.E[1] * b + bp.E[2] * c
                            - 0.5 * bp.J * static_cast<double>(a * a + b * b + c * c) / N;
                double val = ld0 - E0 / T0;
                sts.push_back({a, b, c});
                lp.push_back(val);
                mx = std::max(mx, val);
            }
        }
        double Z = 0.0;
        for (double& v : lp) { v = std::exp(v - mx); Z += v; }
        double u = rng.uniform() * Z, acc = 0.0;
        for (size_t k = 0; k < lp.size(); ++k) {
            acc += lp[k];
            if (u <= acc) return sts[k];
        }
        return sts.back();
    };
    int nT = static_cast<int>(times.size());
    p2c.assign(nT, 0.0); p2w.assign(nT, 0.0);
    p3c.assign(nT, 0.0); p3w.assign(nT, 0.0);
    l1c.assign(nT, 0.0); l1w.assign(nT, 0.0);
    double t_max = times.back();
    const double t_fpt_cap = 1.0e5;

    std::vector<double> f05c, f05w, f75c, f75w, f90c, f90w;
    f05c.reserve(n_traj); f05w.reserve(n_traj);
    f75c.reserve(n_traj); f75w.reserve(n_traj);
    f90c.reserve(n_traj); f90w.reserve(n_traj);
    int cens_c = 0, cens_w = 0;

    auto run_one = [&](double T0, std::vector<double>& mp2, std::vector<double>& mp3, std::vector<double>& ml1,
                       std::vector<double>& vf05, std::vector<double>& vf75, std::vector<double>& vf90, int& cens) {
        auto n = sample_eq(T0);
        double t = 0.0;
        int ti = 0;
        auto record = [&](int idx) {
            double f1 = static_cast<double>(n[0]) / N;
            double f2 = static_cast<double>(n[1]) / N;
            double f3 = static_cast<double>(n[2]) / N;
            mp2[idx] += f2;
            mp3[idx] += f3;
            ml1[idx] += std::fabs(f1 - ps_b[0]) + std::fabs(f2 - ps_b[1]) + std::fabs(f3 - ps_b[2]);
        };
        while (ti < nT && times[ti] <= t) record(ti++);
        double hit05 = -1.0, hit75 = -1.0, hit90 = -1.0;
        double f3_0 = static_cast<double>(n[2]) / N;
        if (f3_0 >= 0.50 - 1e-12) hit05 = 0.0;
        if (f3_0 >= 0.75 - 1e-12) hit75 = 0.0;
        if (f3_0 >= 0.90 - 1e-12) hit90 = 0.0;

        while (t < t_max || (hit90 < 0.0 && t < t_fpt_cap)) {
            double rates[6];
            int rf_s[6], rt_s[6];
            double R = 0.0;
            int idx = 0;
            for (int sf = 0; sf < 3; ++sf) {
                for (int st = 0; st < 3; ++st) {
                    if (st == sf) continue;
                    rf_s[idx] = sf; rt_s[idx] = st;
                    if (n[sf] == 0) { rates[idx++] = 0.0; continue; }
                    double dE = (bp.E[st] - bp.E[sf])
                                - 0.5 * bp.J * (static_cast<double>((n[sf] - 1) * (n[sf] - 1) + (n[st] + 1) * (n[st] + 1)
                                                                    - n[sf] * n[sf] - n[st] * n[st])) / N;
                    double r = static_cast<double>(n[sf]) * (bp.g[st] / G)
                               * std::exp(-bp.B[sf][st] / Tb - 0.5 * dE / Tb);
                    rates[idx++] = r;
                    R += r;
                }
            }
            if (R <= 0.0) break;
            double u1 = std::max(1e-300, rng.uniform());
            double dt = -std::log(u1) / R;
            double t_next = t + dt;
            while (ti < nT && times[ti] <= t_next) record(ti++);
            t = t_next;
            if (t >= t_max && hit90 >= 0.0) break;
            if (t >= t_fpt_cap) break;
            double u2 = rng.uniform() * R, acc = 0.0;
            int chosen = 5;
            for (int j = 0; j < 6; ++j) { acc += rates[j]; if (u2 <= acc) { chosen = j; break; } }
            n[rf_s[chosen]] -= 1;
            n[rt_s[chosen]] += 1;
            double f3_now = static_cast<double>(n[2]) / N;
            if (hit05 < 0.0 && f3_now >= 0.50 - 1e-12) hit05 = t;
            if (hit75 < 0.0 && f3_now >= 0.75 - 1e-12) hit75 = t;
            if (hit90 < 0.0 && f3_now >= 0.90 - 1e-12) hit90 = t;
        }
        while (ti < nT) record(ti++);
        if (hit05 < 0.0) hit05 = t_fpt_cap;
        if (hit75 < 0.0) hit75 = t_fpt_cap;
        if (hit90 < 0.0) { hit90 = t_fpt_cap; ++cens; }
        vf05.push_back(hit05); vf75.push_back(hit75); vf90.push_back(hit90);
    };
    for (int tr = 0; tr < n_traj; ++tr) {
        run_one(Tc, p2c, p3c, l1c, f05c, f75c, f90c, cens_c);
        run_one(Tw, p2w, p3w, l1w, f05w, f75w, f90w, cens_w);
    }
    for (int i = 0; i < nT; ++i) {
        p2c[i] /= n_traj; p2w[i] /= n_traj;
        p3c[i] /= n_traj; p3w[i] /= n_traj;
        l1c[i] /= n_traj; l1w[i] /= n_traj;
    }
    auto mean_se = [](const std::vector<double>& v) -> std::pair<double, double> {
        double m = 0.0;
        for (double x : v) m += x;
        m /= static_cast<double>(v.size());
        double var = 0.0;
        for (double x : v) { double d = x - m; var += d * d; }
        var /= static_cast<double>(v.size() - 1);
        return {m, std::sqrt(var / static_cast<double>(v.size()))};
    };
    auto surv_at = [](const std::vector<double>& v, double t) -> double {
        int c = 0;
        for (double x : v) if (x > t) ++c;
        return static_cast<double>(c) / static_cast<double>(v.size());
    };
    auto median_of = [](std::vector<double> v) -> double {
        std::sort(v.begin(), v.end());
        size_t n = v.size();
        return (n % 2 == 1) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
    };
    auto m05c = mean_se(f05c), m05w = mean_se(f05w);
    auto m75c = mean_se(f75c), m75w = mean_se(f75w);
    auto m90c = mean_se(f90c), m90w = mean_se(f90w);
    return {
        m05c.first, m05c.second, m05w.first, m05w.second,
        m75c.first, m75c.second, m75w.first, m75w.second,
        m90c.first, m90c.second, m90w.first, m90w.second,
        median_of(f05c), median_of(f05w),
        surv_at(f05c, 10.0), surv_at(f05w, 10.0),
        surv_at(f05c, 20.0), surv_at(f05w, 20.0),
        surv_at(f05c, 40.0), surv_at(f05w, 40.0),
        cens_c, cens_w
    };
}

// ---------- Module D2: 2D 10-state Potts lattice (exact Baxter T_t = 1/ln(1+sqrt(10))) ----------
struct LatticeResult {
    double e_eq, op_eq;
    double e_c0, e_w0, op_c0, op_w0;
    std::vector<double> times, e_c, e_w, op_c, op_w;
    bool e_crossed, op_crossed;
    double t_cross_e, t_cross_op;
};

LatticeResult run_2d_potts10(int L, int q, double Tc, double Tw, double Tb, int n_traj, uint64_t seed) {
    Rng rng(seed);
    int N = L * L;
    auto nb_idx = [&](int x, int y, int dir) {
        if (dir == 0) return ((x + 1) % L) * L + y;
        if (dir == 1) return ((x + L - 1) % L) * L + y;
        if (dir == 2) return x * L + ((y + 1) % L);
        return x * L + ((y + L - 1) % L);
    };
    // Glauber heating sweep: H = - sum_{<i,j>} delta(s_i, s_j)
    auto sweep_glauber = [&](std::vector<int>& s, double T) {
        for (int k = 0; k < N; ++k) {
            int i = rng.uniform_int(N);
            int x = i / L, y = i % L;
            int old_s = s[i];
            int new_s = rng.uniform_int(q - 1);
            if (new_s >= old_s) ++new_s;
            int c_old = 0, c_new = 0;
            for (int d = 0; d < 4; ++d) {
                int sn = s[nb_idx(x, y, d)];
                if (sn == old_s) ++c_old;
                if (sn == new_s) ++c_new;
            }
            double dE = static_cast<double>(c_old - c_new);
            double p = 1.0 / (1.0 + std::exp(dE / T));
            if (rng.uniform() < p) s[i] = new_s;
        }
    };
    auto measure = [&](const std::vector<int>& s) -> std::pair<double, double> {
        int bonds = 0;
        std::vector<int> cnt(q, 0);
        for (int x = 0; x < L; ++x) {
            for (int y = 0; y < L; ++y) {
                int si = s[x * L + y];
                ++cnt[si];
                if (s[((x + 1) % L) * L + y] == si) ++bonds;
                if (s[x * L + ((y + 1) % L)] == si) ++bonds;
            }
        }
        int mx = *std::max_element(cnt.begin(), cnt.end());
        double e = -static_cast<double>(bonds) / N;
        double m = (static_cast<double>(q * mx) / N - 1.0) / (q - 1.0);
        return {e, m};
    };
    // Estimate equilibrium at Tb (start disordered for Tb > T_t)
    double e_eq = 0.0, op_eq = 0.0;
    {
        std::vector<int> s(N);
        for (int i = 0; i < N; ++i) s[i] = rng.uniform_int(q);
        for (int sw = 0; sw < 200; ++sw) sweep_glauber(s, Tb);
        for (int sw = 0; sw < 400; ++sw) {
            sweep_glauber(s, Tb);
            auto [e, m] = measure(s);
            e_eq += e; op_eq += m;
        }
        e_eq /= 400.0; op_eq /= 400.0;
    }
    const int n_sweeps = 60;
    std::vector<double> ts(n_sweeps + 1);
    for (int i = 0; i <= n_sweeps; ++i) ts[i] = static_cast<double>(i);
    LatticeResult res{};
    res.e_eq = e_eq; res.op_eq = op_eq;
    res.times = ts;
    res.e_c.assign(n_sweeps + 1, 0.0); res.e_w.assign(n_sweeps + 1, 0.0);
    res.op_c.assign(n_sweeps + 1, 0.0); res.op_w.assign(n_sweeps + 1, 0.0);
    auto run_init = [&](double T0, std::vector<double>& ec, std::vector<double>& mc) {
        for (int tr = 0; tr < n_traj; ++tr) {
            // Ordered ground-state initialization equilibrated at T0 < T_t
            std::vector<int> s(N, 0);
            for (int sw = 0; sw < 80; ++sw) sweep_glauber(s, T0);
            auto [e0, m0] = measure(s);
            ec[0] += e0; mc[0] += m0;
            for (int sw = 1; sw <= n_sweeps; ++sw) {
                sweep_glauber(s, Tb);
                auto [e, m] = measure(s);
                ec[sw] += e; mc[sw] += m;
            }
        }
        for (int i = 0; i <= n_sweeps; ++i) { ec[i] /= n_traj; mc[i] /= n_traj; }
    };
    run_init(Tc, res.e_c, res.op_c);
    run_init(Tw, res.e_w, res.op_w);
    res.e_c0 = res.e_c[0]; res.e_w0 = res.e_w[0];
    res.op_c0 = res.op_c[0]; res.op_w0 = res.op_w[0];
    res.e_crossed = false; res.op_crossed = false;
    res.t_cross_e = -1.0; res.t_cross_op = -1.0;
    for (int sw = 1; sw <= n_sweeps; ++sw) {
        double dc_e = std::fabs(res.e_c[sw] - e_eq), dw_e = std::fabs(res.e_w[sw] - e_eq);
        double dc_m = std::fabs(res.op_c[sw] - op_eq), dw_m = std::fabs(res.op_w[sw] - op_eq);
        if (!res.e_crossed && dc_e < dw_e - 0.005) { res.e_crossed = true; res.t_cross_e = ts[sw]; }
        if (!res.op_crossed && dc_m < dw_m - 0.005) { res.op_crossed = true; res.t_cross_op = ts[sw]; }
    }
    return res;
}

// ---------- Module D3: 2D Blume-Capel lattice (Delta = 1.97, first-order regime) ----------
LatticeResult run_2d_bc(int L, double Delta, double Tc, double Tw, double Tb, int n_traj, uint64_t seed) {
    Rng rng(seed);
    int N = L * L;
    auto nb_idx = [&](int x, int y, int dir) {
        if (dir == 0) return ((x + 1) % L) * L + y;
        if (dir == 1) return ((x + L - 1) % L) * L + y;
        if (dir == 2) return x * L + ((y + 1) % L);
        return x * L + ((y + L - 1) % L);
    };
    // H = - sum_{<i,j>} S_i S_j + Delta sum_i S_i^2, S_i in {-1, 0, +1}
    auto sweep_glauber = [&](std::vector<int>& s, double T) {
        for (int k = 0; k < N; ++k) {
            int i = rng.uniform_int(N);
            int x = i / L, y = i % L;
            int old_s = s[i];
            int new_s = rng.uniform_int(2) - 1;
            if (new_s >= old_s) ++new_s;
            int h_nb = 0;
            for (int d = 0; d < 4; ++d) h_nb += s[nb_idx(x, y, d)];
            double dE = -(new_s - old_s) * h_nb + Delta * (new_s * new_s - old_s * old_s);
            double p = 1.0 / (1.0 + std::exp(dE / T));
            if (rng.uniform() < p) s[i] = new_s;
        }
    };
    auto measure = [&](const std::vector<int>& s) -> std::pair<double, double> {
        int sum_s = 0, sum_q = 0, e_bond = 0;
        for (int x = 0; x < L; ++x) {
            for (int y = 0; y < L; ++y) {
                int si = s[x * L + y];
                sum_s += si;
                sum_q += si * si;
                e_bond += si * (s[((x + 1) % L) * L + y] + s[x * L + ((y + 1) % L)]);
            }
        }
        double e = (-e_bond + Delta * sum_q) / static_cast<double>(N);
        double m = std::fabs(static_cast<double>(sum_s) / N);
        return {e, m};
    };
    double e_eq = 0.0, op_eq = 0.0;
    {
        std::vector<int> s(N, 0);
        for (int sw = 0; sw < 200; ++sw) sweep_glauber(s, Tb);
        for (int sw = 0; sw < 400; ++sw) {
            sweep_glauber(s, Tb);
            auto [e, m] = measure(s);
            e_eq += e; op_eq += m;
        }
        e_eq /= 400.0; op_eq /= 400.0;
    }
    const int n_sweeps = 60;
    std::vector<double> ts(n_sweeps + 1);
    for (int i = 0; i <= n_sweeps; ++i) ts[i] = static_cast<double>(i);
    LatticeResult res{};
    res.e_eq = e_eq; res.op_eq = op_eq;
    res.times = ts;
    res.e_c.assign(n_sweeps + 1, 0.0); res.e_w.assign(n_sweeps + 1, 0.0);
    res.op_c.assign(n_sweeps + 1, 0.0); res.op_w.assign(n_sweeps + 1, 0.0);
    auto run_init = [&](double T0, std::vector<double>& ec, std::vector<double>& mc) {
        for (int tr = 0; tr < n_traj; ++tr) {
            std::vector<int> s(N, 1);
            for (int sw = 0; sw < 80; ++sw) sweep_glauber(s, T0);
            auto [e0, m0] = measure(s);
            ec[0] += e0; mc[0] += m0;
            for (int sw = 1; sw <= n_sweeps; ++sw) {
                sweep_glauber(s, Tb);
                auto [e, m] = measure(s);
                ec[sw] += e; mc[sw] += m;
            }
        }
        for (int i = 0; i <= n_sweeps; ++i) { ec[i] /= n_traj; mc[i] /= n_traj; }
    };
    run_init(Tc, res.e_c, res.op_c);
    run_init(Tw, res.e_w, res.op_w);
    res.e_c0 = res.e_c[0]; res.e_w0 = res.e_w[0];
    res.op_c0 = res.op_c[0]; res.op_w0 = res.op_w[0];
    res.e_crossed = false; res.op_crossed = false;
    res.t_cross_e = -1.0; res.t_cross_op = -1.0;
    for (int sw = 1; sw <= n_sweeps; ++sw) {
        if (!res.e_crossed && std::fabs(res.e_c[sw] - e_eq) < std::fabs(res.e_w[sw] - e_eq) - 0.005) {
            res.e_crossed = true; res.t_cross_e = ts[sw];
        }
        if (!res.op_crossed && std::fabs(res.op_c[sw] - op_eq) < std::fabs(res.op_w[sw] - op_eq) - 0.005) {
            res.op_crossed = true; res.t_cross_op = ts[sw];
        }
    }
    return res;
}

} // namespace

int main() {
    std::cout << std::setprecision(12) << std::scientific;
    std::cout << "{\n";

    // ----- MODULE A1: BW-S exact Kurtz N->infty ODE + phase diagram -----
    BWParams bws = {{0.0, 0.22, 1.30}, {1.0, 4.0, 5000.0}, 0.50,
                    {{0.0, 2.0, 0.6}, {2.0, 0.0, 3.2}, {0.6, 3.2, 0.0}}};
    // Find exact MF T_t by bisection comparing global min p3 < 0.5 vs > 0.5
    double Tt_bws = 0.15;
    {
        double lo = 0.12, hi = 0.18;
        for (int it = 0; it < 70; ++it) {
            double mid = 0.5 * (lo + hi);
            auto p = bw_mf_eq(bws, mid);
            if (p[2] < 0.5) lo = mid; else hi = mid;
        }
        Tt_bws = 0.5 * (lo + hi);
    }
    auto p_lo_bws = bw_mf_eq(bws, Tt_bws - 1e-6);
    auto p_hi_bws = bw_mf_eq(bws, Tt_bws + 1e-6);
    auto mf_e = [&](const std::array<double, 3>& p) {
        double e = 0.0;
        for (int a = 0; a < 3; ++a) e += p[a] * bws.E[a] - 0.5 * bws.J * p[a] * p[a];
        return e;
    };
    double dE_bws = mf_e(p_hi_bws) - mf_e(p_lo_bws);

    // Representative Tb = 0.60
    double Tb_s = 0.60;
    auto ps_s = bw_mf_eq(bws, Tb_s);
    auto jac_s = bw_mf_jacobian(bws, Tb_s, ps_s);
    // Bisect linearized and nonlinear strong inverse Mpemba zero on (0.04, Tt_bws - 0.001)
    auto bisect_zero = [&](auto&& fn, double lo, double hi) -> double {
        double flo = fn(lo), fhi = fn(hi);
        if (flo * fhi > 0.0) return -1.0;
        for (int it = 0; it < 60; ++it) {
            double mid = 0.5 * (lo + hi);
            double fm = fn(mid);
            if (flo * fm <= 0.0) hi = mid; else { lo = mid; flo = fm; }
        }
        return 0.5 * (lo + hi);
    };
    double T_sm_lin = bisect_zero([&](double T0) { return bw_mf_a2_lin(bws, jac_s, ps_s, T0); }, 0.04, Tt_bws - 0.001);
    double T_sm_nl = bisect_zero([&](double T0) { return bw_mf_a2_nl(bws, Tb_s, jac_s, ps_s, T0); }, 0.04, Tt_bws - 0.001);
    double t_end_nl_default = std::min(15.0 / std::fabs(jac_s.lam2), 1.5e4);
    {
        double gap_nl = std::fabs(jac_s.lam3 - jac_s.lam2);
        if (gap_nl > 0.0) t_end_nl_default = std::min(t_end_nl_default, std::max(8.0 / gap_nl, 2.0 / std::fabs(jac_s.lam2)));
    }
    auto eval_tsm_at_tend = [&](double t_end) {
        auto fn = [&](double T0) {
            auto p = bw_mf_eq(bws, T0);
            int nsteps = std::max(4000, static_cast<int>(std::ceil(t_end / 0.1)));
            double dt = t_end / nsteps;
            for (int s = 0; s < nsteps; ++s) p = bw_rk4_step(bws, Tb_s, p, dt);
            double amp = jac_s.l2[0] * (p[0] - ps_s[0]) + jac_s.l2[1] * (p[1] - ps_s[1]);
            return amp * std::exp(-jac_s.lam2 * t_end);
        };
        return bisect_zero(fn, 0.04, Tt_bws - 0.001);
    };
    const double t_ends_chk[] = {200.0, 400.0, t_end_nl_default, 1000.0, 1500.0};
    auto ode_hit_times = [&](double T0) {
        auto p = bw_mf_eq(bws, T0);
        const double thrs[] = {0.50, 0.75, 0.90, 0.95, 0.98};
        std::array<double, 5> hits = {-1.0, -1.0, -1.0, -1.0, -1.0};
        const double dt = 0.02;
        double t = 0.0;
        for (int s = 0; s < 25000; ++s) {
            auto pn = bw_rk4_step(bws, Tb_s, p, dt);
            for (int j = 0; j < 5; ++j) {
                if (hits[j] < 0.0 && p[2] < thrs[j] && pn[2] >= thrs[j]) {
                    double frac = (thrs[j] - p[2]) / (pn[2] - p[2]);
                    hits[j] = t + frac * dt;
                }
            }
            p = pn;
            t += dt;
        }
        return hits;
    };
    auto hits_ode_c = ode_hit_times(0.085);
    auto hits_ode_w = ode_hit_times(0.148);

    // Verify exact RK4 nonlinear trajectories for Tc = T_sm_nl (and cold Tc2 = 0.05) vs Tw = 0.148 < Tt_bws
    auto run_bws_traj_cross = [&](double Tc, double Tw, double& t_l1, double& t_kl, double& t_chi2, double& dt_chk) {
        auto pc = bw_mf_eq(bws, Tc), pw = bw_mf_eq(bws, Tw);
        auto pc_h = pc, pw_h = pw;
        std::vector<double> piv = {ps_s[0], ps_s[1], ps_s[2]};
        t_l1 = t_kl = t_chi2 = -1.0;
        double prev_l1 = 0.0, prev_kl = 0.0, prev_chi = 0.0;
        const double dt = 0.05;
        const int nsteps = 8000; // t_max = 400
        for (int s = 0; s <= nsteps; ++s) {
            std::vector<double> vcc = {pc[0], pc[1], pc[2]}, vww = {pw[0], pw[1], pw[2]};
            double dl1 = dist_l1(vww, piv) - dist_l1(vcc, piv);
            double dkl = dist_kl(vww, piv) - dist_kl(vcc, piv);
            double dchi = dist_chi2(vww, piv) - dist_chi2(vcc, piv);
            if (s > 0) {
                if (t_l1 < 0 && prev_l1 < 0 && dl1 >= 0) t_l1 = s * dt;
                if (t_kl < 0 && prev_kl < 0 && dkl >= 0) t_kl = s * dt;
                if (t_chi2 < 0 && prev_chi < 0 && dchi >= 0) t_chi2 = s * dt;
            }
            prev_l1 = dl1; prev_kl = dkl; prev_chi = dchi;
            if (s < nsteps) {
                pc = bw_rk4_step(bws, Tb_s, pc, dt);
                pw = bw_rk4_step(bws, Tb_s, pw, dt);
                pc_h = bw_rk4_step(bws, Tb_s, pc_h, 0.5 * dt);
                pc_h = bw_rk4_step(bws, Tb_s, pc_h, 0.5 * dt);
                pw_h = bw_rk4_step(bws, Tb_s, pw_h, 0.5 * dt);
                pw_h = bw_rk4_step(bws, Tb_s, pw_h, 0.5 * dt);
            }
        }
        dt_chk = std::fabs(pc[0] - pc_h[0]) + std::fabs(pc[1] - pc_h[1]) + std::fabs(pc[2] - pc_h[2])
               + std::fabs(pw[0] - pw_h[0]) + std::fabs(pw[1] - pw_h[1]) + std::fabs(pw[2] - pw_h[2]);
    };
    double tl1_sm, tkl_sm, tchi_sm, dt_err_sm;
    double tl1_w, tkl_w, tchi_w, dt_err_w;
    run_bws_traj_cross(T_sm_nl, 0.148, tl1_sm, tkl_sm, tchi_sm, dt_err_sm);
    run_bws_traj_cross(0.050, 0.148, tl1_w, tkl_w, tchi_w, dt_err_w);

    std::cout << "  \"bws_mf\": {\n"
              << "    \"Tt\": " << Tt_bws << ",\n"
              << "    \"p_lo\": [" << p_lo_bws[0] << ", " << p_lo_bws[1] << ", " << p_lo_bws[2] << "],\n"
              << "    \"p_hi\": [" << p_hi_bws[0] << ", " << p_hi_bws[1] << ", " << p_hi_bws[2] << "],\n"
              << "    \"dp3\": " << (p_hi_bws[2] - p_lo_bws[2]) << ",\n"
              << "    \"latent_heat\": " << dE_bws << ",\n"
              << "    \"Tb\": " << Tb_s << ",\n"
              << "    \"p_bath\": [" << ps_s[0] << ", " << ps_s[1] << ", " << ps_s[2] << "],\n"
              << "    \"lam2\": " << jac_s.lam2 << ",\n"
              << "    \"lam3\": " << jac_s.lam3 << ",\n"
              << "    \"T_sm_lin\": " << T_sm_lin << ",\n"
              << "    \"T_sm_nl\": " << T_sm_nl << ",\n"
              << "    \"T_sm_nl_t_end\": " << t_end_nl_default << ",\n"
              << "    \"T_sm_nl_by_t_end\": [";
    for (int i = 0; i < 5; ++i) {
        if (i) std::cout << ", ";
        std::cout << "{\"t_end\": " << t_ends_chk[i] << ", \"T_sm_nl\": " << eval_tsm_at_tend(t_ends_chk[i]) << "}";
    }
    std::cout << "],\n"
              << "    \"ode_p3_hit_times\": {\n"
              << "      \"Tc\": 0.085, \"Tw\": 0.148,\n"
              << "      \"thresholds\": [0.50, 0.75, 0.90, 0.95, 0.98],\n"
              << "      \"cold\": [" << hits_ode_c[0] << ", " << hits_ode_c[1] << ", " << hits_ode_c[2] << ", " << hits_ode_c[3] << ", " << hits_ode_c[4] << "],\n"
              << "      \"warm\": [" << hits_ode_w[0] << ", " << hits_ode_w[1] << ", " << hits_ode_w[2] << ", " << hits_ode_w[3] << ", " << hits_ode_w[4] << "]\n"
              << "    },\n"
              << "    \"rk4_dt_err\": " << std::max(dt_err_sm, dt_err_w) << ",\n"
              << "    \"strong_cross_vs_0148\": {\"t_l1\": " << tl1_sm << ", \"t_kl\": " << tkl_sm << ", \"t_chi2\": " << tchi_sm << "},\n"
              << "    \"cold005_cross_vs_0148\": {\"t_l1\": " << tl1_w << ", \"t_kl\": " << tkl_w << ", \"t_chi2\": " << tchi_w << "},\n"
              << "    \"phase_diagram\": [\n";
    const double pd_Tbs[] = {0.35, 0.45, 0.60, 0.80, 1.00, 1.40};
    const double pd_B23[] = {1.0, 1.8, 2.5, 3.2, 4.0};
    bool first = true;
    for (double Tbi : pd_Tbs) {
        for (double B23i : pd_B23) {
            BWParams bp = bws;
            bp.B[1][2] = bp.B[2][1] = B23i;
            auto psi = bw_mf_eq(bp, Tbi);
            auto jaci = bw_mf_jacobian(bp, Tbi, psi);
            double tlin = bisect_zero([&](double T0) { return bw_mf_a2_lin(bp, jaci, psi, T0); }, 0.04, Tt_bws - 0.001);
            double ac = bw_mf_a2_lin(bp, jaci, psi, 0.05);
            double aw = bw_mf_a2_lin(bp, jaci, psi, 0.148);
            bool has_inv = (std::fabs(aw) > std::fabs(ac)) || (tlin > 0.0);
            if (!first) std::cout << ",\n";
            first = false;
            std::cout << "      {\"Tb\": " << Tbi << ", \"B23\": " << B23i
                      << ", \"lam2\": " << jaci.lam2 << ", \"lam3\": " << jaci.lam3
                      << ", \"T_sm_lin\": " << tlin << ", \"a2_005\": " << ac << ", \"a2_148\": " << aw
                      << ", \"has_inv\": " << (has_inv ? "true" : "false") << "}";
        }
    }
    std::cout << "\n    ]\n  },\n";

    // ----- MODULE A2: BW-A finite-N double-zero window (collapses at N = 26) -----
    BWParams bwa = {{0.0, 0.22, 0.60}, {1.0, 3.0, 30.0}, 0.80,
                    {{0.0, 2.0, 0.8}, {2.0, 0.0, 3.0}, {0.8, 3.0, 0.0}}};
    std::cout << "  \"bwa_fss\": [\n";
    const int Ns[] = {6, 8, 10, 12, 16, 20, 22, 24, 25, 26, 28};
    for (size_t ni = 0; ni < sizeof(Ns) / sizeof(Ns[0]); ++ni) {
        int N = Ns[ni];
        auto sp = solve_bw_finite_N(bwa, N, 0.70);
        // Find T_sm1 and T_sm2 across [0.04, 0.30] and min a2 near coexistence [0.14, 0.22]
        // (orientation: v2_sym(N,0,0) > 0, so a2(0.04) > 0 and coexistence dip is negative for N <= 25, positive for N >= 26)
        double z1 = -1.0, z2 = -1.0;
        double prev_T = 0.04;
        ld prev_a = eval_bw_a2(sp, prev_T);
        double a2_004 = static_cast<double>(prev_a);
        double min_coex = 1e300, T_min_coex = -1.0;
        for (int k = 0; k <= 320; ++k) {
            double T0 = 0.04 + 0.26 * k / 320.0;
            ld a = (k == 0 ? prev_a : eval_bw_a2(sp, T0));
            if (T0 >= 0.14 && T0 <= 0.22 && static_cast<double>(a) < min_coex) {
                min_coex = static_cast<double>(a);
                T_min_coex = T0;
            }
            if (k > 0 && prev_a * a <= 0.0L) {
                double lo = prev_T, hi = T0; ld flo = prev_a;
                for (int it = 0; it < 55; ++it) {
                    double mid = 0.5 * (lo + hi);
                    ld fm = eval_bw_a2(sp, mid);
                    if (flo * fm <= 0.0L) hi = mid; else { lo = mid; flo = fm; }
                }
                double z = 0.5 * (lo + hi);
                if (z1 < 0.0) z1 = z; else if (z2 < 0.0) z2 = z;
            }
            prev_T = T0; prev_a = a;
        }
        bool has_dz = (z1 > 0.0 && z2 > 0.0);
        double width = has_dz ? (z2 - z1) : -1.0;
        if (ni > 0) std::cout << ",\n";
        std::cout << "    {\"N\": " << N << ", \"M\": " << sp.M
                  << ", \"N_lam2\": " << (N * static_cast<double>(sp.lam2))
                  << ", \"N_lam3\": " << (N * static_cast<double>(sp.lam3))
                  << ", \"a2_004\": " << a2_004
                  << ", \"min_a2_near_coex\": " << min_coex
                  << ", \"T_min_near_coex\": " << T_min_coex
                  << ", \"has_double_zero\": " << (has_dz ? "true" : "false")
                  << ", \"T_sm1\": " << z1 << ", \"T_sm2\": " << z2 << ", \"win_width\": " << width
                  << ", \"max_db_err\": " << static_cast<double>(sp.max_db_err)
                  << ", \"max_res\": " << static_cast<double>(sp.max_res)
                  << ", \"max_orth\": " << static_cast<double>(sp.max_orth) << "}";
    }
    std::cout << "\n  ],\n";

    // ----- MODULE A3: BW-E zero-barrier control -----
    BWParams bwe = {{0.0, 0.20, 0.55}, {1.0, 3.0, 30.0}, 0.80,
                    {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}}};
    {
        auto sp = solve_bw_finite_N(bwe, 20, 0.70);
        ld a02 = eval_bw_a2(sp, 0.02), a10 = eval_bw_a2(sp, 0.10), a15 = eval_bw_a2(sp, 0.155);
        bool z_bwe = (a02 * a10 < 0.0L) || (a10 * a15 < 0.0L);
        std::cout << "  \"bwe_control\": {\"N\": 20, \"Tb\": 0.70, \"N_lam2\": " << (20 * static_cast<double>(sp.lam2))
                  << ", \"N_lam3\": " << (20 * static_cast<double>(sp.lam3))
                  << ", \"a2_002\": " << static_cast<double>(a02) << ", \"a2_010\": " << static_cast<double>(a10)
                  << ", \"a2_155\": " << static_cast<double>(a15)
                  << ", \"has_zero_below_Tt\": " << (z_bwe ? "true" : "false")
                  << ", \"max_res\": " << static_cast<double>(sp.max_res) << "},\n";
    }

    // ----- MODULE B: 1D Fokker-Planck Sturm-Liouville -----
    const int nx = 240;
    std::vector<double> xs(nx);
    for (int i = 0; i < nx; ++i) xs[i] = -3.0 + 9.0 * i / (nx - 1);
    std::cout << "  \"fp_triple_well\": [\n";
    const double fp_Tbs[] = {0.35, 0.40, 0.50, 0.60, 0.70, 0.80, 1.00, 1.20};
    const double fp_B12s[] = {0.5, 1.2, 2.2, 3.0};
    first = true;
    for (double B12 : fp_B12s) {
        std::vector<double> U(nx);
        for (int i = 0; i < nx; ++i) U[i] = triple_well_U(xs[i], B12);
        for (double Tb : fp_Tbs) {
            bool do_cross = (B12 == 2.2 && (Tb == 0.40 || Tb == 0.60));
            auto r = solve_fp_1d(xs, U, Tb, do_cross, 0.90);
            if (!first) std::cout << ",\n";
            first = false;
            std::cout << "    {\"B12\": " << B12 << ", \"Tb\": " << Tb
                      << ", \"Tt\": " << r.Tt << ", \"lam2\": " << static_cast<double>(r.lam2)
                      << ", \"lam3\": " << static_cast<double>(r.lam3)
                      << ", \"has_zero\": " << (r.has_zero ? "true" : "false")
                      << ", \"T_sm\": " << r.T_sm << ", \"T_peak\": " << r.T_peak
                      << ", \"a2_cold\": " << r.a2_cold << ", \"a2_peak\": " << r.a2_peak
                      << ", \"t_l1\": " << r.t_cross_l1 << ", \"t_kl\": " << r.t_cross_kl
                      << ", \"t_chi2\": " << r.t_cross_chi2
                      << ", \"max_res\": " << static_cast<double>(r.max_res)
                      << ", \"max_orth\": " << static_cast<double>(r.max_orth) << "}";
        }
    }
    std::cout << "\n  ],\n";

    // B2: Monotone control U(x) = x + 0.3 x^2 on [0, 3]
    {
        std::vector<double> xm(nx), Um(nx);
        for (int i = 0; i < nx; ++i) { xm[i] = 3.0 * i / (nx - 1); Um[i] = xm[i] + 0.3 * xm[i] * xm[i]; }
        auto rm = solve_fp_1d(xm, Um, 1.0, false, 1.5);
        std::cout << "  \"fp_monotone_control\": {\"Tb\": 1.0, \"lam2\": " << static_cast<double>(rm.lam2)
                  << ", \"lam3\": " << static_cast<double>(rm.lam3)
                  << ", \"has_zero\": " << (rm.has_zero ? "true" : "false")
                  << ", \"a2_cold\": " << rm.a2_cold << ", \"a2_end\": " << rm.a2_end
                  << ", \"max_res\": " << static_cast<double>(rm.max_res) << "},\n";
    }

    // ----- MODULE C: Canonical spin models (BC, q=3 Potts, weakly-repulsive BEG) -----
    std::cout << "  \"canonical_spin\": [\n";
    std::vector<SpinScan> cscans;
    for (double Tb : {0.35, 0.50, 0.80, 1.20}) {
        cscans.push_back(solve_beg_spin("blume_capel_D048", 18, 1.0, 0.0, 0.48, Tb, "glauber", 0.229, false));
        cscans.push_back(solve_beg_spin("blume_capel_D048", 18, 1.0, 0.0, 0.48, Tb, "metro", 0.229, false));
        cscans.push_back(solve_beg_spin("potts3_pure", 18, 1.0, 0.0, 0.0, Tb, "glauber", 0.3607, true));
        cscans.push_back(solve_beg_spin("beg_repulsive_K-005_D046", 18, 1.0, -0.05, 0.46, Tb, "glauber", 0.205, false));
    }
    for (size_t i = 0; i < cscans.size(); ++i) {
        const auto& s = cscans[i];
        if (i > 0) std::cout << ",\n";
        std::cout << "    {\"name\": \"" << s.name << "\", \"dyn\": \"" << s.dyn
                  << "\", \"Tb\": " << s.Tb << ", \"Tt\": " << s.Tt_approx
                  << ", \"mode\": " << s.mode_idx << ", \"lam_slow\": " << static_cast<double>(s.lam_slow)
                  << ", \"lam_next\": " << static_cast<double>(s.lam_next)
                  << ", \"mono_below_Tt\": " << (s.mono_below_Tt ? "true" : "false")
                  << ", \"zero_below_Tt\": " << (s.has_zero_below_Tt ? "true" : "false")
                  << ", \"a_cold\": " << s.a_cold << ", \"a_mid\": " << s.a_mid << ", \"a_end\": " << s.a_end
                  << ", \"max_res\": " << static_cast<double>(s.max_res) << "}";
    }
    std::cout << "\n  ],\n";

    // ----- MODULE D1: Microscopic BW-S Gillespie CTMC -----
    std::vector<double> mct = {0.0, 2.0, 5.0, 10.0, 20.0, 40.0, 80.0, 140.0, 220.0, 320.0};
    std::vector<double> p2c24, p2w24, p3c24, p3w24, l1c24, l1w24;
    auto fpt24 = run_bws_ctmc(bws, 24, 0.085, 0.148, 0.60, 2048, 1357202601ULL, mct, p2c24, p2w24, p3c24, p3w24, l1c24, l1w24);
    std::vector<double> p2c48, p2w48, p3c48, p3w48, l1c48, l1w48;
    auto fpt48 = run_bws_ctmc(bws, 48, 0.085, 0.148, 0.60, 1024, 1357202602ULL, mct, p2c48, p2w48, p3c48, p3w48, l1c48, l1w48);
    // Exact ODE comparison at same times for N->infty
    std::vector<double> ode_l1c, ode_l1w, ode_p2c, ode_p2w, ode_p3c, ode_p3w;
    {
        auto pc = bw_mf_eq(bws, 0.085), pw = bw_mf_eq(bws, 0.148);
        std::vector<double> piv = {ps_s[0], ps_s[1], ps_s[2]};
        double tcur = 0.0;
        for (double tgt : mct) {
            while (tcur + 1e-12 < tgt) {
                double dt = std::min(0.05, tgt - tcur);
                pc = bw_rk4_step(bws, 0.60, pc, dt);
                pw = bw_rk4_step(bws, 0.60, pw, dt);
                tcur += dt;
            }
            ode_p2c.push_back(pc[1]); ode_p2w.push_back(pw[1]);
            ode_p3c.push_back(pc[2]); ode_p3w.push_back(pw[2]);
            ode_l1c.push_back(dist_l1({pc[0], pc[1], pc[2]}, piv));
            ode_l1w.push_back(dist_l1({pw[0], pw[1], pw[2]}, piv));
        }
    }
    auto print_vec = [](const std::vector<double>& v) {
        std::cout << "[";
        for (size_t i = 0; i < v.size(); ++i) { if (i) std::cout << ", "; std::cout << v[i]; }
        std::cout << "]";
    };
    auto print_fpt = [](const BwsFptSummary& f) {
        std::cout << "{\"mfpt_05_c\": " << f.mfpt_05_c << ", \"se_05_c\": " << f.se_05_c
                  << ", \"mfpt_05_w\": " << f.mfpt_05_w << ", \"se_05_w\": " << f.se_05_w
                  << ", \"mfpt_075_c\": " << f.mfpt_075_c << ", \"se_075_c\": " << f.se_075_c
                  << ", \"mfpt_075_w\": " << f.mfpt_075_w << ", \"se_075_w\": " << f.se_075_w
                  << ", \"mfpt_090_c\": " << f.mfpt_090_c << ", \"se_090_c\": " << f.se_090_c
                  << ", \"mfpt_090_w\": " << f.mfpt_090_w << ", \"se_090_w\": " << f.se_090_w
                  << ", \"median_05_c\": " << f.median_05_c << ", \"median_05_w\": " << f.median_05_w
                  << ", \"surv_05_c_t10\": " << f.surv_05_c_t10 << ", \"surv_05_w_t10\": " << f.surv_05_w_t10
                  << ", \"surv_05_c_t20\": " << f.surv_05_c_t20 << ", \"surv_05_w_t20\": " << f.surv_05_w_t20
                  << ", \"surv_05_c_t40\": " << f.surv_05_c_t40 << ", \"surv_05_w_t40\": " << f.surv_05_w_t40
                  << ", \"censored_090_c\": " << f.censored_090_c << ", \"censored_090_w\": " << f.censored_090_w << "}";
    };
    std::cout << "  \"mc_bws_ctmc\": {\n"
              << "    \"Tc\": 0.085, \"Tw\": 0.148, \"Tb\": 0.60, \"times\": "; print_vec(mct); std::cout << ",\n"
              << "    \"ode_l1c\": "; print_vec(ode_l1c); std::cout << ", \"ode_l1w\": "; print_vec(ode_l1w); std::cout << ",\n"
              << "    \"ode_p2c\": "; print_vec(ode_p2c); std::cout << ", \"ode_p2w\": "; print_vec(ode_p2w); std::cout << ",\n"
              << "    \"ode_p3c\": "; print_vec(ode_p3c); std::cout << ", \"ode_p3w\": "; print_vec(ode_p3w); std::cout << ",\n"
              << "    \"N24_traj\": 2048, \"N24_l1c\": "; print_vec(l1c24); std::cout << ", \"N24_l1w\": "; print_vec(l1w24); std::cout << ",\n"
              << "    \"N24_p2c\": "; print_vec(p2c24); std::cout << ", \"N24_p2w\": "; print_vec(p2w24); std::cout << ",\n"
              << "    \"N24_p3c\": "; print_vec(p3c24); std::cout << ", \"N24_p3w\": "; print_vec(p3w24); std::cout << ",\n"
              << "    \"N24_fpt\": "; print_fpt(fpt24); std::cout << ",\n"
              << "    \"N48_traj\": 1024, \"N48_l1c\": "; print_vec(l1c48); std::cout << ", \"N48_l1w\": "; print_vec(l1w48); std::cout << ",\n"
              << "    \"N48_p2c\": "; print_vec(p2c48); std::cout << ", \"N48_p2w\": "; print_vec(p2w48); std::cout << ",\n"
              << "    \"N48_p3c\": "; print_vec(p3c48); std::cout << ", \"N48_p3w\": "; print_vec(p3w48); std::cout << ",\n"
              << "    \"N48_fpt\": "; print_fpt(fpt48); std::cout << "\n  },\n";

    // ----- MODULE D2 & D3: 2D 10-state Potts & 2D Blume-Capel -----
    auto p10 = run_2d_potts10(16, 10, 0.50, 0.65, 0.85, 256, 1357202603ULL);
    auto bc2d = run_2d_bc(16, 1.97, 0.35, 0.55, 0.85, 256, 1357202604ULL);
    auto print_lat = [&](const std::string& key, const LatticeResult& r, bool trailing_comma) {
        std::cout << "  \"" << key << "\": {\n"
                  << "    \"e_eq\": " << r.e_eq << ", \"op_eq\": " << r.op_eq
                  << ", \"e_c0\": " << r.e_c0 << ", \"e_w0\": " << r.e_w0
                  << ", \"op_c0\": " << r.op_c0 << ", \"op_w0\": " << r.op_w0
                  << ", \"e_c_end\": " << r.e_c.back() << ", \"e_w_end\": " << r.e_w.back()
                  << ", \"op_c_end\": " << r.op_c.back() << ", \"op_w_end\": " << r.op_w.back()
                  << ", \"e_crossed\": " << (r.e_crossed ? "true" : "false")
                  << ", \"op_crossed\": " << (r.op_crossed ? "true" : "false")
                  << ", \"t_cross_e\": " << r.t_cross_e << ", \"t_cross_op\": " << r.t_cross_op
                  << "\n  }" << (trailing_comma ? ",\n" : "\n");
    };
    print_lat("mc_2d_potts10_L16", p10, true);
    print_lat("mc_2d_blume_capel_L16", bc2d, false);
    std::cout << "}\n";
    return 0;
}
