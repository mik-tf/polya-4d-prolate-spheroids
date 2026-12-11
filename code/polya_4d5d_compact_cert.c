/*
 * polya_4d5d_compact_cert.c
 *
 * Pillar P4: directed-rounding C99 compact-grid certifier for the Polya
 * conjecture on volume-normalized prolate spheroids E_rho in R^d, d = 4 or 5,
 *   E_rho = { z^2/a^2 + |x|^2/b^2 < 1 },  x in R^{d-1},  b = rho a,  a b^{d-1} = 1,
 * so a^2 = rho^{-2(d-1)/d} (d=4: rho^{-3/2}, d=5: rho^{-8/5}). Certifies
 *   N_D(lam; E_rho) <= W_d(lam),  W_4 = lam^2/64,  W_5 = 2 lam^{5/2}/(225 pi),
 * on rational cells [rho_lo, rho_hi] x [lam_floor, lam_top].
 *
 * nu-reduction (exact). Write u = f(z,r) Y_m(omega), r = |x|, Y_m a degree-m spherical
 * harmonic on S^{d-2} (multiplicity M_d(m) = 2m+1 for d=4, (m+1)^2 for d=5). With
 * k = (d-3)/2 and f = r^{-k} g, the identity m(m+d-3) + k^2 = (m+k)^2 turns the
 * transverse operator d_r^2 + (d-2)/r d_r - m(m+d-3)/r^2 into d_r^2 + (1/r) d_r - nu^2/r^2,
 * nu = m + k. Dirichlet data and the regular branch (g ~ r^nu) carry over, hence
 *   N_D(lam; E_rho) = sum_m M_d(m) n_3(nu_m; lam),
 * where n_3(nu; lam) counts the 3D axisymmetric order-nu Dirichlet eigenvalues of the
 * meridian domain. n_3 is bounded above exactly as in the 3D certifier ([Per26]),
 * with the integer order m replaced by the real order nu (doubled integer tn = 2 nu):
 *   1. inclusion-scaling box monotonicity: E_rho subset s E_{rho1} for rho in [rho2, rho1],
 *      s^2 = (rho1/rho2)^{2(d-1)/d}, so N_D(lam; E_rho) <= N_D(s^2 lam_b; E_{rho1});
 *   2. Gegenbauer-basis symmetric tridiagonal angular operator for real nu, rank-1 Schur
 *      tail lower bound and two-sided interval Sturm counts (FE_UPWARD);
 *   3. transformed radial equation v = sqrt(sinh mu) R, Q(s) = c^2(1+s) - Lam - 1/4
 *      - (nu^2 - 1/4)/s, s = sinh^2 mu, monotone in mu; piecewise-constant Prufer upper
 *      bound started at theta = pi/2 at the turning point (theta' = Q < 0 before it keeps
 *      theta in [0, pi/2)), or at theta = 0 at mu = 0 when nu = 1/2 (v ~ mu).
 * Compile: gcc -std=c99 -O2 -fopenmp -frounding-math -fno-fast-math -ffp-contract=off -lm;
 * objdump FMA count 0; -O2 output must be byte identical to -O0.
 * Usage: polya_4d5d_compact_cert <d> <out_json> | --selftest <d>
 *
 * Signed-by: mik-tf <mik-tf@noreply.invalid>
 */

#pragma STDC FENV_ACCESS ON

#include <fenv.h>
#include <float.h>
#include <math.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Certified IEEE-754 bounds on pi */
static const double PI_LO = 3.141592653589793115997963468544185161590576171875; /* <= pi */
static const double PI_UP = 3.141592653589793560087173318606801331043243408203; /* >= pi */

/* All arithmetic helpers assume FE_UPWARD is active unless switching briefly to FE_TONEAREST for libm/IO */
static inline double up_add(double a, double b) { return a + b; }
static inline double dn_add(double a, double b) { return -((-a) + (-b)); }
static inline double up_sub(double a, double b) { return a - b; }
static inline double dn_sub(double a, double b) { return -(b - a); }
static inline double up_mul(double a, double b) { return a * b; }
static inline double dn_mul(double a, double b) { return -((-a) * b); }
static inline double up_div(double a, double b) { return a / b; }           /* b > 0 */
static inline double dn_div(double a, double b) { return -((-a) / b); }     /* b > 0 */

/* Self-verifying sqrt bounds (zero trust in libm rounding mode) */
static inline double up_sqrt(double a) {
    if (a <= 0.0) return 0.0;
    double s = sqrt(a);
    while (dn_mul(s, s) < a) s = nextafter(s, INFINITY);
    return s;
}

static inline double dn_sqrt(double a) {
    if (a <= 0.0) return 0.0;
    double s = sqrt(a);
    while (s > 0.0 && up_mul(s, s) > a) s = nextafter(s, 0.0);
    return s;
}

static int D = 4; /* dimension, 4 or 5 */

/* g >= x^{2(d-1)/d}: d=4 certified via g^2 >= x^3, d=5 via g^5 >= x^8 (x >= 1) */
static inline double up_pow_scale(double x_hi) {
    fesetround(FE_TONEAREST);
    double g = pow(x_hi, D == 4 ? 1.5 : 1.6);
    fesetround(FE_UPWARD);
    double x2 = up_mul(x_hi, x_hi);
    if (D == 4) {
        double x3 = up_mul(x2, x_hi);
        while (dn_mul(g, g) < x3) g = nextafter(g, INFINITY);
    } else {
        double x4 = up_mul(x2, x2), x8 = up_mul(x4, x4);
        double g2;
        for (;;) {
            g2 = dn_mul(g, g);
            if (dn_mul(dn_mul(g2, g2), g) >= x8) break;
            g = nextafter(g, INFINITY);
        }
    }
    return g;
}

/* a^2 = rho^{-2(d-1)/d}: d=4 checked via a2^2 rho^3 vs 1, d=5 via a2^5 rho^8 vs 1 */
static inline double ipow_up(double x, int n) { double r = 1.0; for (int i = 0; i < n; i++) r = up_mul(r, x); return r; }
static inline double ipow_dn(double x, int n) { double r = 1.0; for (int i = 0; i < n; i++) r = dn_mul(r, x); return r; }
static inline void iv_a2_from_rho(double rho_lo, double rho_hi, double *a2_lo, double *a2_hi) {
    double ex = (D == 4) ? -1.5 : -1.6;
    int na = (D == 4) ? 2 : 5, nr = (D == 4) ? 3 : 8;
    fesetround(FE_TONEAREST);
    double lo = pow(rho_hi, ex);
    double hi = pow(rho_lo, ex);
    fesetround(FE_UPWARD);
    double rh = ipow_up(rho_hi, nr), rl = ipow_dn(rho_lo, nr);
    while (lo > 0.0 && up_mul(ipow_up(lo, na), rh) > 1.0) lo = nextafter(lo, 0.0);
    while (dn_mul(ipow_dn(hi, na), rl) < 1.0) hi = nextafter(hi, INFINITY);
    *a2_lo = lo;
    *a2_hi = hi;
}

/* Padded libm trig/hyperbolic enclosures (64*DBL_EPSILON safety padding on top of glibc <= 0.51 ULP) */
static inline void sin_cos_iv(double x, double *s_lo, double *s_hi, double *c_lo, double *c_hi) {
    fesetround(FE_TONEAREST);
    double s = sin(x);
    double c = cos(x);
    fesetround(FE_UPWARD);
    const double pad = 64.0 * DBL_EPSILON;
    *s_lo = dn_sub(s, pad);
    *s_hi = up_add(s, pad);
    if (*s_lo < -1.0) *s_lo = -1.0;
    if (*s_hi > 1.0) *s_hi = 1.0;
    *c_lo = dn_sub(c, pad);
    *c_hi = up_add(c, pad);
    if (*c_lo < -1.0) *c_lo = -1.0;
    if (*c_hi > 1.0) *c_hi = 1.0;
}

static inline void sinh_cosh_iv(double x, double *sh_lo, double *sh_hi, double *ch_lo, double *ch_hi) {
    if (x <= 0.0) {
        *sh_lo = 0.0; *sh_hi = 0.0;
        *ch_lo = 1.0; *ch_hi = 1.0;
        return;
    }
    fesetround(FE_TONEAREST);
    double sh = sinh(x);
    double ch = cosh(x);
    fesetround(FE_UPWARD);
    double pad_sh = up_mul(64.0 * DBL_EPSILON, up_add(1.0, sh));
    double pad_ch = up_mul(64.0 * DBL_EPSILON, up_add(1.0, ch));
    *sh_lo = dn_sub(sh, pad_sh);
    if (*sh_lo < 0.0) *sh_lo = 0.0;
    *sh_hi = up_add(sh, pad_sh);
    *ch_lo = dn_sub(ch, pad_ch);
    if (*ch_lo < 1.0) *ch_lo = 1.0;
    *ch_hi = up_add(ch, pad_ch);
}

/* Certified upper bound on mu_0 = asinh(sh0_hi) verified by sinh_lo(mu0_hi) >= sh0_hi */
static inline double up_asinh(double sh0_hi) {
    fesetround(FE_TONEAREST);
    double m = asinh(sh0_hi);
    fesetround(FE_UPWARD);
    double sh_lo, sh_hi, ch_lo, ch_hi;
    sinh_cosh_iv(m, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
    while (sh_lo < sh0_hi) {
        m = up_add(m, up_mul(64.0 * DBL_EPSILON, up_add(1.0, m)));
        sinh_cosh_iv(m, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
    }
    return m;
}

/* Certified lower bound on asinh(sh_lo) verified by sinh_hi(m) <= sh_lo */
static inline double dn_asinh(double sh_lo) {
    if (sh_lo <= 0.0) return 0.0;
    fesetround(FE_TONEAREST);
    double m = asinh(sh_lo);
    fesetround(FE_UPWARD);
    double sh_l, sh_h, ch_l, ch_h;
    sinh_cosh_iv(m, &sh_l, &sh_h, &ch_l, &ch_h);
    while (m > 0.0 && sh_h > sh_lo) {
        m = dn_sub(m, up_mul(64.0 * DBL_EPSILON, up_add(1.0, m)));
        if (m < 0.0) { m = 0.0; break; }
        sinh_cosh_iv(m, &sh_l, &sh_h, &ch_l, &ch_h);
    }
    return m;
}

/* Certified upper bound on atan2(y, x) for y in [y_lo, y_hi] (y_lo >= 0), x in [x_lo, x_hi] */
static inline double atan2_iv_up(double y_lo, double y_hi, double x_lo, double x_hi) {
    (void)x_hi;
    if (y_lo < 0.0) y_lo = 0.0;
    double y_use = (x_lo < 0.0) ? y_lo : y_hi;
    double x_use = x_lo;
    if (y_use <= 0.0) {
        return (x_use >= 0.0) ? 0.0 : PI_UP;
    }
    fesetround(FE_TONEAREST);
    double a = atan2(y_use, x_use);
    fesetround(FE_UPWARD);
    double res = up_add(a, up_mul(64.0 * DBL_EPSILON, up_add(1.0, PI_UP)));
    if (res > PI_UP) res = PI_UP;
    return res;
}

/* ============================================================================
 * PART 1: CERTIFIED ANGULAR EIGENVALUE LOWER BOUNDS (ASSOCIATED LEGENDRE + SCHUR TAIL)
 * ============================================================================ */

/*
 * Computes certified interval enclosures [d_lo[j], d_hi[j]] and [e2_lo[j], e2_hi[j]]
 * for the N x N symmetric tridiagonal truncation of H^{(m, p)}(c^2) (r_j = m + p + 2*j).
 */
typedef struct {
    int N;
    int tr_tail;      /* 2 r_N = tn + 2p + 4N */
    double tail_lb;   /* r_N (r_N + 1) = tr_tail (tr_tail + 2) / 4 */
    double *d_lo;
    double *d_hi;
    double *e2_lo;
    double *e2_hi;
} AngMat;

/* alpha^2 at doubled index tr for doubled order tn: (tr-tn)(tr+tn) / (4 (tr-1)(tr+1)), 0 if tr == tn */
static inline void alpha2_iv(int tn, int tr, double *lo, double *hi) {
    if (tr <= tn) { *lo = 0.0; *hi = 0.0; return; }
    double num = (double)(tr - tn) * (double)(tr + tn);
    double den = 4.0 * (double)(tr - 1) * (double)(tr + 1);
    *lo = dn_div(num, den);
    *hi = up_div(num, den);
}

/* tn = 2 nu (nu = m + (d-3)/2), basis r_j = nu + p + 2j, doubled tr_j = tn + 2p + 4j */
static void ang_mat_build(AngMat *M, int tn, int p, double c2_lo, double c2_hi, int N) {
    M->N = N;
    M->tr_tail = tn + 2 * p + 4 * N;
    M->tail_lb = dn_div((double)M->tr_tail * (double)(M->tr_tail + 2), 4.0);
    M->d_lo = (double *)malloc((size_t)N * sizeof(double));
    M->d_hi = (double *)malloc((size_t)N * sizeof(double));
    M->e2_lo = (double *)malloc((size_t)N * sizeof(double));
    M->e2_hi = (double *)malloc((size_t)N * sizeof(double));
    double c4_lo = dn_mul(c2_lo, c2_lo);
    double c4_hi = up_mul(c2_hi, c2_hi);

    for (int j = 0; j < N; j++) {
        int tr = tn + 2 * p + 4 * j;
        double rr_lo = dn_div((double)tr * (double)(tr + 2), 4.0);
        double rr_hi = up_div((double)tr * (double)(tr + 2), 4.0);
        double a0_lo, a0_hi, a1_lo, a1_hi, a2_lo, a2_hi;
        alpha2_iv(tn, tr, &a0_lo, &a0_hi);
        alpha2_iv(tn, tr + 2, &a1_lo, &a1_hi);
        alpha2_iv(tn, tr + 4, &a2_lo, &a2_hi);
        M->d_lo[j] = dn_add(rr_lo, dn_mul(c2_lo, dn_add(a0_lo, a1_lo)));
        M->d_hi[j] = up_add(rr_hi, up_mul(c2_hi, up_add(a0_hi, a1_hi)));
        /* e_j^2 = c^4 alpha^2(tr+2) alpha^2(tr+4) */
        M->e2_lo[j] = dn_mul(c4_lo, dn_mul(a1_lo, a2_lo));
        M->e2_hi[j] = up_mul(c4_hi, up_mul(a1_hi, a2_hi));
    }
}

static void ang_mat_free(AngMat *M) {
    free(M->d_lo);
    free(M->d_hi);
    free(M->e2_lo);
    free(M->e2_hi);
}

/*
 * Certified UPPER BOUND on the number of eigenvalues of the INFINITE operator H^{(m, p)}(c^2)
 * that are <= lam_test, using exact rank-1 Schur tail subtraction and 2-sided interval Sturm pivots!
 * Returns -1 if ambiguous (pivot interval contains 0) or if lam_test >= tail_lb.
 */
static int ang_sturm_count_ub(const AngMat *M, double lam_test) {
    if (lam_test >= M->tail_lb) return -1;
    double tail_gap_lo = dn_sub(M->tail_lb, lam_test);
    if (tail_gap_lo <= 0.0) return -1;
    /* Exact Schur subtraction on last diagonal: e_{N-1}^2 / (tail_lb - lam_test) */
    double schur_hi = up_div(M->e2_hi[M->N - 1], tail_gap_lo);

    int neg = 0;
    double q_lo = dn_sub(M->d_lo[0], lam_test);
    double q_hi = up_sub(M->d_hi[0], lam_test);
    if (M->N == 1) {
        q_lo = dn_sub(q_lo, schur_hi);
    }
    if (q_lo <= 0.0 && q_hi >= 0.0) return -1;
    if (q_hi < 0.0) neg++;

    for (int j = 1; j < M->N; j++) {
        double d_l = M->d_lo[j];
        double d_h = M->d_hi[j];
        if (j == M->N - 1) {
            d_l = dn_sub(d_l, schur_hi);
        }
        double dl_l = dn_sub(d_l, lam_test);
        double dl_h = up_sub(d_h, lam_test);

        double e2_l = M->e2_lo[j - 1];
        double e2_h = M->e2_hi[j - 1];
        double ratio_lo, ratio_hi;
        if (q_lo > 0.0) {
            /* q > 0: e2 / q in [e2_l / q_hi, e2_h / q_lo] */
            ratio_lo = dn_div(e2_l, q_hi);
            ratio_hi = up_div(e2_h, q_lo);
        } else {
            /* q < 0: q_hi < 0, let p_lo = -q_hi > 0, p_hi = -q_lo > 0 */
            /* e2 / q = -(e2 / p) in [-(e2_h / p_lo), -(e2_l / p_hi)] */
            double p_lo = -q_hi;
            double p_hi = -q_lo;
            ratio_lo = -up_div(e2_h, p_lo);
            ratio_hi = -dn_div(e2_l, p_hi);
        }
        q_lo = dn_sub(dl_l, ratio_hi);
        q_hi = up_sub(dl_h, ratio_lo);
        if (q_lo <= 0.0 && q_hi >= 0.0) return -1;
        if (q_hi < 0.0) neg++;
    }
    return neg;
}

/*
 * Computes certified LOWER BOUNDS Lam_lb[0..k_max-1] on ALL eigenvalues of H^{(m, p)}(c^2)
 * strictly below Lam_cap (returns count of eigenvalues with Lam_lb < Lam_cap).
 */
static int compute_ang_eigs_lb(int tn, int p, double c2_lo, double c2_hi, double Lam_cap,
                               double *out_lb, int max_out) {
    /* Choose matrix dimension N safely so tail_lb > Lam_cap + 2*c2_hi + 200 */
    double target = up_add(Lam_cap, up_add(up_mul(2.0, c2_hi), 200.0));
    int r_need = (int)ceil(sqrt(target)) + 20;
    int N = (2 * r_need - tn - 2 * p) / 4 + 12;
    if (N < 16) N = 16;

    AngMat M;
    ang_mat_build(&M, tn, p, c2_lo, c2_hi, N);
    /* Verify tail_lb > Lam_cap strictly */
    if (M.tail_lb <= up_add(Lam_cap, 10.0)) {
        ang_mat_free(&M);
        fprintf(stderr, "FATAL: AngMat tail_lb too small for tn=%d p=%d\n", tn, p);
        exit(1);
    }

    /* Count upper bound of eigenvalues <= Lam_cap */
    double cap_probe = Lam_cap;
    int n_cap = ang_sturm_count_ub(&M, cap_probe);
    while (n_cap < 0) {
        cap_probe = up_add(cap_probe, 1e-6);
        n_cap = ang_sturm_count_ub(&M, cap_probe);
    }
    if (n_cap > max_out) {
        ang_mat_free(&M);
        fprintf(stderr, "FATAL: n_cap=%d > max_out=%d\n", n_cap, max_out);
        exit(1);
    }

    /* Bisect each eigenvalue k = 0 .. n_cap - 1 to certify a tight lower bound Lam_lb[k] */
    double prev_lb = dn_sub(dn_div((double)tn * (double)(tn + 2), 4.0), 1.0);
    if (prev_lb < 0.0) prev_lb = -1.0;
    int found = 0;
    for (int k = 0; k < n_cap; k++) {
        double lo = prev_lb;
        double hi = cap_probe;
        /* Verify lo has count <= k */
        int c_lo = ang_sturm_count_ub(&M, lo);
        while (c_lo < 0 || c_lo > k) {
            lo = dn_sub(lo, 1.0);
            c_lo = ang_sturm_count_ub(&M, lo);
        }
        /* Bisect 30 rounds -> relative accuracy ~1e-9 (final Sturm check certifies lo strictly!) */
        for (int it = 0; it < 30; it++) {
            double mid = 0.5 * up_add(lo, hi);
            if (mid <= lo || mid >= hi) break;
            int cnt = ang_sturm_count_ub(&M, mid);
            if (cnt >= 0 && cnt <= k) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        /* Final explicit certification check on returned lo */
        int chk = ang_sturm_count_ub(&M, lo);
        if (chk < 0 || chk > k) {
            ang_mat_free(&M);
            fprintf(stderr, "FATAL: Sturm final check failed tn=%d p=%d k=%d\n", tn, p, k);
            exit(1);
        }
        out_lb[found++] = lo;
        prev_lb = lo;
    }

    ang_mat_free(&M);
    return found;
}

/* ============================================================================
 * PART 2: CERTIFIED RADIAL ZERO COUNT UPPER BOUND (PIECEWISE-CONSTANT PRUFER)
 * ============================================================================ */

/* Exact (k_pi, rem) Prufer propagator: angle is represented as k_pi * pi + rem with rem in [0, pi) */
typedef struct {
    int k_pi;
    double rem; /* in [0, PI_UP] */
} PruferPhase;

static inline void phase_normalize(PruferPhase *ph) {
    while (ph->rem >= PI_LO) {
        /* Conservative upward shift: subtracting PI_LO keeps k_pi*pi + rem >= exact! */
        ph->rem = up_sub(ph->rem, PI_LO);
        ph->k_pi++;
    }
    if (ph->rem < 0.0) ph->rem = 0.0;
}

/*
 * Advances PruferPhase across slab of width h_hi for constant-coefficient ODE
 *   (p_const * y')' + q_const * y = 0  (p_const > 0, q_const > 0).
 * We pick ONE exact real constant kappa = up_sqrt(p_const * q_const) -> NO, wait:
 * In the ODE (p_const * y')' + q_const * y = 0, p_const = p_lo > 0 and q_const = q_hi > 0 are
 * TWO fixed positive numbers (so p_const <= p_exact and q_const >= q_exact!).
 * Let kappa = sqrt(p_const * q_const) in [k_lo, k_hi], omega = sqrt(q_const / p_const) <= w_hi.
 * To keep the step a 100% rigorous upper bound for ALL exact kappa in [k_lo, k_hi]:
 *   1. phi = atan2(kappa * sin(rem), cos(rem)) in [0, pi):
 *      Since kappa in [k_lo, k_hi] and sin(rem) >= 0:
 *      y_lo = dn_mul(k_lo, s_lo), y_hi = up_mul(k_hi, s_hi) -> phi_up = atan2_iv_up(y_lo, y_hi, c_lo, c_hi).
 *   2. Advance phi_new = phi_up + omega_hi * h_hi (wrapping by PI_LO into k_pi).
 *   3. rem_new = atan2(sin(phi_new), kappa * cos(phi_new)) in [0, pi):
 *      Notice x = kappa * cos(phi_new):
 *        if c_lo >= 0: x_lo = dn_mul(k_lo, c_lo)
 *        if c_lo < 0:  x_lo = -up_mul(k_hi, -c_lo)
 *      Then rem_new_up = atan2_iv_up(s_lo, s_hi, x_lo, x_hi)!
 * CHECK: Every single interval containment holds for the EXACT real constants (p_const, q_const)!
 */
static inline void phase_step_const_up(PruferPhase *ph, double h_hi,
                                       double k_lo, double k_hi, double w_hi) {
    phase_normalize(ph);
    double s_lo, s_hi, c_lo, c_hi;
    sin_cos_iv(ph->rem, &s_lo, &s_hi, &c_lo, &c_hi);
    if (s_lo < 0.0) s_lo = 0.0;
    double y_lo = dn_mul(k_lo, s_lo);
    double y_hi = up_mul(k_hi, s_hi);
    double phi = atan2_iv_up(y_lo, y_hi, c_lo, c_hi);

    /* Advance by omega_hi * h_hi */
    double dphi = up_mul(w_hi, h_hi);
    double phi_tot = up_add(phi, dphi);
    while (phi_tot >= PI_LO) {
        phi_tot = up_sub(phi_tot, PI_LO);
        ph->k_pi++;
    }

    sin_cos_iv(phi_tot, &s_lo, &s_hi, &c_lo, &c_hi);
    if (s_lo < 0.0) s_lo = 0.0;
    double x_lo = (c_lo >= 0.0) ? dn_mul(k_lo, c_lo) : -up_mul(k_hi, -c_lo);
    double x_hi = (c_hi >= 0.0) ? up_mul(k_hi, c_hi) : -dn_mul(k_lo, -c_hi);
    ph->rem = atan2_iv_up(s_lo, s_hi, x_lo, x_hi);
    phase_normalize(ph);
}

/*
 * Certified UPPER BOUND on radial zeros n_rad(m, Lam_lb; c^2, mu_0) in (0, mu_0].
 * (Langer variable: the code's tau-variable integrand t1 dominates the exact y = ln tanh(mu/2) integrand; the
 * excess d(w+1)(4 - 3d + d w)/(4 sqrt(w)(1+bw)^{1/2}(1+dw)^{3/2}) is >= 0, so the bound is conservative.)
 */
static int radial_zeros_ub(int tn, double Lam_lb, double c2_hi, double sh0_hi, double mu0_hi) {
    double sh_lo, sh_hi, ch_lo, ch_hi;
    sinh_cosh_iv(mu0_hi, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
    if (sh_hi < sh0_hi) sh_hi = sh0_hi;
    double sh2_hi = up_mul(sh_hi, sh_hi);
    double ch2_hi = up_add(1.0, sh2_hi);

    /* v = sqrt(sinh mu) R: v'' + Q v = 0, Q = c^2 cosh^2 - Lam - 1/4 - (nu^2 - 1/4)/sinh^2,
     * nu^2 - 1/4 = (tn^2 - 1)/4 >= 0 exactly (tn odd or even integer), so Q is increasing on (0, mu_0].
     * The regular solution has theta = 0 at mu = 0 (v ~ sinh^{nu+1/2}); theta <= pi/2 while Q <= 0. */
    double m2_m025 = ((double)tn * (double)tn - 1.0) / 4.0; /* exact: small integers / 4 */
    double Q_end = up_sub(up_sub(up_mul(c2_hi, ch2_hi), Lam_lb), up_add(0.25, dn_div(m2_m025, sh2_hi)));
    if (Q_end <= 0.0) return 0;

    /* turning point lower bound s_* (sinh^2): c2_hi s^2 + B s - m2_m025 = 0 */
    double B = up_sub(c2_hi, up_add(Lam_lb, 0.25));
    double s_star_lo;
    if (m2_m025 == 0.0) {
        s_star_lo = (B >= 0.0) ? 0.0 : dn_div(-B, c2_hi);
    } else if (B >= 0.0) {
        double sdisc_hi = up_sqrt(up_add(up_mul(B, B), up_mul(4.0, up_mul(c2_hi, m2_m025))));
        s_star_lo = dn_div(dn_mul(2.0, m2_m025), up_add(B, sdisc_hi));
    } else {
        double disc_lo = dn_add(dn_mul(B, B), dn_mul(4.0, dn_mul(c2_hi, m2_m025)));
        s_star_lo = dn_div(dn_sub(dn_sqrt(disc_lo), B), up_mul(2.0, c2_hi));
    }
    double mu_start = dn_asinh(dn_sqrt(s_star_lo));
    if (mu_start >= mu0_hi) return 0;

    if (mu_start > 0.0) {
        sinh_cosh_iv(mu_start, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
        double s2h = up_mul(sh_hi, sh_hi);
        double q_chk = up_sub(up_sub(up_mul(c2_hi, up_add(1.0, s2h)), Lam_lb), up_add(0.25, dn_div(m2_m025, s2h)));
        while (mu_start > 0.0 && q_chk > 0.0) {
            mu_start = dn_mul(mu_start, 0.999);
            if (mu_start < 1e-12) { mu_start = 0.0; break; }
            sinh_cosh_iv(mu_start, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
            s2h = up_mul(sh_hi, sh_hi);
            q_chk = up_sub(up_sub(up_mul(c2_hi, up_add(1.0, s2h)), Lam_lb), up_add(0.25, dn_div(m2_m025, s2h)));
        }
    }

    /* Start: theta = 0 exactly at mu = 0 for nu = 1/2 (v ~ mu) when the run starts at 0;
     * otherwise theta = pi/2 at mu_start, an upper bound for the true theta in [0, pi/2]. */
    double half_pi = up_mul(0.5, PI_UP);
    PruferPhase ph = { 0, (tn == 1 && mu_start == 0.0) ? 0.0 : half_pi };
    const int M_RAD = 120;
    double span = up_sub(mu0_hi, mu_start);
    double h_hi = up_div(span, (double)M_RAD);
    for (int k = 0; k < M_RAD; k++) {
        double mu_r = (k == M_RAD - 1) ? mu0_hi : up_add(mu_start, up_mul((double)(k + 1), h_hi));
        if (mu_r > mu0_hi) mu_r = mu0_hi;
        sinh_cosh_iv(mu_r, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
        double s2h = up_mul(sh_hi, sh_hi);
        double c2h = up_add(1.0, s2h);
        double q_hi = up_sub(up_sub(up_mul(c2_hi, c2h), Lam_lb), up_add(0.25, dn_div(m2_m025, s2h)));
        if (q_hi <= 0.0) {
            /* Q <= 0 on this slab: the true theta stays <= pi/2; raise the bound to pi/2 */
            if (ph.k_pi != 0 || ph.rem > half_pi) {
                fprintf(stderr, "FATAL: Q_rad non-monotone at tn=%d\n", tn);
                exit(1);
            }
            ph.rem = half_pi;
            continue;
        }
        double w_hi = up_sqrt(q_hi);
        double w_lo = dn_sqrt(q_hi);
        phase_step_const_up(&ph, h_hi, w_lo, w_hi, w_hi);
    }
    return ph.k_pi;
}

/* ============================================================================
 * PART 3: TOTAL CERTIFIED EIGENVALUE UPPER BOUND N_ub(lam; E_rho^pro)
 * ============================================================================ */

static int count_prolate_ub(double rho_lo, double rho_hi, double lam_hi, int *out_m_max) {
    /* Compute c^2 interval and sh0_hi, mu0_hi */
    double e2_lo = dn_sub(1.0, up_mul(rho_hi, rho_hi));
    double e2_hi = up_sub(1.0, dn_mul(rho_lo, rho_lo));
    double a2_lo, a2_hi;
    iv_a2_from_rho(rho_lo, rho_hi, &a2_lo, &a2_hi);

    double c2_lo = dn_mul(dn_mul(e2_lo, a2_lo), lam_hi);
    double c2_hi = up_mul(up_mul(e2_hi, a2_hi), lam_hi);

    double sh0_hi = up_div(rho_hi, dn_sqrt(e2_lo));
    double mu0_hi = up_asinh(sh0_hi);

    double sh_lo, sh_hi, ch_lo, ch_hi;
    sinh_cosh_iv(mu0_hi, &sh_lo, &sh_hi, &ch_lo, &ch_hi);
    if (sh_hi < sh0_hi) sh_hi = sh0_hi;
    double sh2_hi = up_mul(sh_hi, sh_hi);
    double ch2_hi = up_add(1.0, sh2_hi);
    double c2_ch2_hi = up_mul(c2_hi, ch2_hi);

    long long total = 0;
    double eigs_buf[512];
    int m = 0;
    for (m = 0; ; m++) {
        /* order nu = m + (D-3)/2, doubled tn = 2 nu; multiplicity M_D(m) of the S^{D-2} harmonics */
        int tn = 2 * m + D - 3;
        long long mult = (D == 4) ? (long long)(2 * m + 1) : (long long)(m + 1) * (long long)(m + 1);
        double m2_m025 = ((double)tn * (double)tn - 1.0) / 4.0;
        double Lam_cap = up_sub(c2_ch2_hi, up_add(0.25, dn_div(m2_m025, sh2_hi)));
        /* Lam_{nu,j} >= nu(nu+1) = tn(tn+2)/4 (eta^2 term is PSD): no radial zero once that is >= Lam_cap */
        if (dn_div((double)tn * (double)(tn + 2), 4.0) >= Lam_cap) break;

        long long slice_cnt = 0;
        for (int p = 0; p <= 1; p++) {
            int n_eigs = compute_ang_eigs_lb(tn, p, c2_lo, c2_hi, Lam_cap, eigs_buf, 512);
            for (int k = 0; k < n_eigs; k++) {
                int nr = radial_zeros_ub(tn, eigs_buf[k], c2_hi, sh0_hi, mu0_hi);
                slice_cnt += nr;
            }
        }
        total += mult * slice_cnt;
    }
    if (total > 2000000000LL) { fprintf(stderr, "FATAL: count overflow\n"); exit(1); }
    if (out_m_max) *out_m_max = m;
    return (int)total;
}

/* Certified lower bound on the Weyl term at unit volume:
 * d=4: W = lam^2 / 64;  d=5: W = 2 lam^{5/2} / (225 pi). */
static inline double weyl_lb(double lam_lo) {
    if (D == 4) return dn_div(dn_mul(lam_lo, lam_lo), 64.0);
    double s = dn_sqrt(lam_lo);
    return dn_div(dn_mul(2.0, dn_mul(dn_mul(lam_lo, lam_lo), s)), up_mul(225.0, PI_UP));
}

/* ============================================================================
 * PART 4: SELF-TEST MODE (--selftest / --point) & FULL 27-STRIP GRID RUNNER
 * ============================================================================ */

/* Certified upper bound on lam_lo such that weyl_lb(lam_lo) >= target_N */
static inline double lam_for_weyl_ge(int target_N) {
    if (target_N <= 0) return 0.0;
    fesetround(FE_TONEAREST);
    double lam = (D == 4) ? sqrt(64.0 * (double)target_N)
                          : pow(112.5 * PI_UP * (double)target_N, 0.4);
    fesetround(FE_UPWARD);
    while (weyl_lb(lam) < (double)target_N) {
        lam = nextafter(lam, INFINITY);
    }
    return lam;
}

/* Lower end of the certified lam range. 9.86 (below the first eigenvalue) for the full grid;
 * in --delta mode it is the lam_max of the archived full-grid certificate, so the run certifies only
 * the band [LAM_FLOOR, lam_top] that the high-frequency certificate newly needs. */
static double LAM_FLOOR = 20.36; /* set by d in main: 20.36 (d=4), 26.21 (d=5), below the P0 floors */

/* Certify a single vertical sub-strip [rho2, rho1] over lam in [LAM_FLOOR, lam_top]
 * using exact maximal backwards jumps: each box [lam_lo, lam_hi] takes ONE single count_prolate_ub call! */
static int certify_substrip(double rho2_lo, double rho1_lo, double rho1_hi, double lam_top,
                            int *out_boxes, double *out_min_margin) {
    /* Inclusion scaling factor gamma^2 = (rho1 / rho2)^{2(D-1)/D} */
    double ratio_hi = up_div(rho1_hi, rho2_lo);
    double scale_hi = up_pow_scale(ratio_hi);

    double lam_hi = lam_top;
    int boxes = 0;
    double min_margin = 1e30;

    while (lam_hi > LAM_FLOOR) {
        double lam_eff = up_mul(scale_hi, lam_hi);
        int N_ub = count_prolate_ub(rho1_lo, rho1_hi, lam_eff, NULL);
        double lam_lo = lam_for_weyl_ge(N_ub);
        if (lam_lo < LAM_FLOOR) lam_lo = LAM_FLOOR;
        double W = weyl_lb(lam_lo);
        double margin = dn_sub(W, (double)N_ub);
        if (margin < 0.0) return 0;
        /* Require strictly positive progress so loop terminates quickly (if lam_lo >= lam_hi - tiny, bisect rho!) */
        double min_drop = dn_mul(lam_hi, 0.0005);
        if (min_drop < 0.01) min_drop = 0.01;
        if (lam_lo > LAM_FLOOR && dn_sub(lam_hi, lam_lo) < min_drop) {
            return 0;
        }
        if (margin < min_margin) min_margin = margin;
        lam_hi = lam_lo;
        boxes++;
        if (boxes > 20000) return 0;
    }
    *out_boxes = boxes;
    *out_min_margin = min_margin;
    return 1;
}

typedef struct {
    int strip_idx;
    int sub_strips;
    int total_boxes;
    double min_margin;
    int failed;
} StripResult;

/* Recursive adaptive rho-partition of exact rational interval [a/q, b/q] (powers-of-2 subdivisions) */
static int certify_strip_recursive(double r2_lo, double r2_hi, double r1_lo, double r1_hi,
                                   double lam_top, int depth,
                                   int *sub_strips, int *total_boxes, double *min_margin) {
    (void)r2_hi;
    int boxes = 0;
    double mm = 1e30;
    if (certify_substrip(r2_lo, r1_lo, r1_hi, lam_top, &boxes, &mm)) {
        (*sub_strips)++;
        (*total_boxes) += boxes;
        if (mm < *min_margin) *min_margin = mm;
        return 1;
    }
    if (depth >= 12) return 0;
    double mid_lo = dn_mul(0.5, dn_add(r2_lo, r1_lo));
    double mid_hi = up_mul(0.5, up_add(r2_lo, r1_hi));
    /* Use the EXACT binary midpoint (r2_lo + r1_hi)/2 as exact double!
     * For exactness, r2_lo <= mid <= r1_hi; left is [r2_lo, mid], right is [mid, r1_hi]! */
    fesetround(FE_TONEAREST);
    double mid = 0.5 * (r2_lo + r1_hi);
    fesetround(FE_UPWARD);
    (void)mid_lo; (void)mid_hi;
    if (mid <= r2_hi || mid >= r1_lo) return 0;
    if (!certify_strip_recursive(r2_lo, r2_hi, mid, mid, lam_top, depth + 1, sub_strips, total_boxes, min_margin))
        return 0;
    if (!certify_strip_recursive(mid, mid, r1_lo, r1_hi, lam_top, depth + 1, sub_strips, total_boxes, min_margin))
        return 0;
    return 1;
}

/* Usage:
 *   polya_4d5d_compact_cert <d> --selftest
 *   polya_4d5d_compact_cert <d> <q> <a> <b> <lam_top> <out_json>
 * certifies rho in [a/q, b/q] as (b-a) strips of width 1/q, each over lam in [LAM_FLOOR(d), lam_top]. */
int main(int argc, char **argv) {
    if (fesetround(FE_UPWARD) != 0) {
        fprintf(stderr, "FATAL: fesetround(FE_UPWARD) failed\n");
        return 1;
    }
    if (argc < 3) { fprintf(stderr, "usage: %s <d> --selftest | <d> <q> <a> <b> <lam_top> <out_json>\n", argv[0]); return 1; }
    D = atoi(argv[1]);
    if (D != 4 && D != 5) { fprintf(stderr, "FATAL: d must be 4 or 5\n"); return 1; }
    LAM_FLOOR = (D == 4) ? 20.36 : 26.21;

    if (strcmp(argv[2], "--point") == 0 && argc >= 5) {
        fesetround(FE_TONEAREST);
        double r = atof(argv[3]), lam = atof(argv[4]);
        fesetround(FE_UPWARD);
        int mmax = 0;
        int nub = count_prolate_ub(r, r, lam, &mmax);
        double w = weyl_lb(lam);
        fesetround(FE_TONEAREST);
        printf("PT d=%d rho=%.6f lam=%.3f N_ub=%d W_lb=%.3f m_max=%d\n", D, r, lam, nub, w, mmax);
        return 0;
    }
    if (strcmp(argv[2], "--selftest") == 0) {
        const double pts[8][2] = {
            { 0.05,  200.0 }, { 0.10,  400.0 }, { 0.20,  600.0 }, { 0.35,  800.0 },
            { 0.50,  800.0 }, { 0.65,  800.0 }, { 0.80,  600.0 }, { 0.93,  400.0 },
        };
        for (int i = 0; i < 8; i++) {
            double r = pts[i][0], lam = pts[i][1];
            int mmax = 0;
            int nub = count_prolate_ub(r, r, lam, &mmax);
            double w = weyl_lb(lam);
            fesetround(FE_TONEAREST);
            printf("PT d=%d rho=%.4f lam=%7.1f | N_ub=%7d | W_lb=%10.2f | margin=%+9.2f | m_max=%3d\n",
                   D, r, lam, nub, w, w - (double)nub, mmax);
            fesetround(FE_UPWARD);
        }
        return 0;
    }
    if (argc < 7) { fprintf(stderr, "FATAL: missing arguments\n"); return 1; }
    int Q = atoi(argv[2]), A = atoi(argv[3]), B = atoi(argv[4]);
    fesetround(FE_TONEAREST);
    double lam_top = atof(argv[5]);
    fesetround(FE_UPWARD);
    const char *out_json = argv[6];
    if (Q <= 0 || A <= 0 || B <= A || B > Q || B - A > 4096 || !(lam_top > LAM_FLOOR)) {
        fprintf(stderr, "FATAL: bad strip arguments\n");
        return 1;
    }
    int NS = B - A;
    StripResult *results = calloc((size_t)NS, sizeof(StripResult));
    if (!results) return 1;

    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < NS; i++) {
        fesetround(FE_UPWARD);
        int a = A + i;
        double r2_lo = dn_div((double)a, (double)Q), r2_hi = up_div((double)a, (double)Q);
        double r1_lo = dn_div((double)(a + 1), (double)Q), r1_hi = up_div((double)(a + 1), (double)Q);
        int sub = 0, boxes = 0;
        double mm = 1e30;
        int ok = certify_strip_recursive(r2_lo, r2_hi, r1_lo, r1_hi, lam_top, 0, &sub, &boxes, &mm);
        results[i].strip_idx = i;
        results[i].sub_strips = sub;
        results[i].total_boxes = boxes;
        results[i].min_margin = mm;
        results[i].failed = ok ? 0 : 1;
        #pragma omp critical
        {
            fesetround(FE_TONEAREST);
            printf("  d=%d strip [%d/%d, %d/%d] lam<=%.1f | %s | sub=%3d boxes=%6d | min_margin=%+9.2f\n",
                   D, a, Q, a + 1, Q, lam_top, ok ? "PASS" : "FAIL", sub, boxes, mm);
            fflush(stdout);
            fesetround(FE_UPWARD);
        }
    }

    fesetround(FE_TONEAREST);
    int total_fail = 0, total_sub = 0, total_boxes = 0;
    double gmm = 1e30;
    for (int i = 0; i < NS; i++) {
        total_fail += results[i].failed;
        total_sub += results[i].sub_strips;
        total_boxes += results[i].total_boxes;
        if (results[i].min_margin < gmm) gmm = results[i].min_margin;
    }
    FILE *fp = fopen(out_json, "w");
    if (!fp) { fprintf(stderr, "FATAL: cannot open %s\n", out_json); return 1; }
    fprintf(fp, "{\n  \"certificate\": \"polya_4d5d_prolate_compact_grid\",\n  \"d\": %d,\n", D);
    fprintf(fp, "  \"status\": \"%s\",\n", total_fail == 0 ? "CERTIFIED" : "FAILED");
    fprintf(fp, "  \"lam_min\": \"%s\",\n  \"lam_max\": %.17g,\n", D == 4 ? "509/25" : "2621/100", lam_top);
    fprintf(fp, "  \"rho_lo_frac\": \"%d/%d\",\n  \"rho_hi_frac\": \"%d/%d\",\n", A, Q, B, Q);
    fprintf(fp, "  \"strips\": %d,\n  \"total_sub_strips\": %d,\n  \"total_boxes\": %d,\n  \"failures\": %d,\n", NS, total_sub, total_boxes, total_fail);
    fprintf(fp, "  \"global_min_margin\": %.6f,\n  \"strip_list\": [\n", gmm);
    for (int i = 0; i < NS; i++)
        fprintf(fp, "    {\"rho_lo_frac\": \"%d/%d\", \"rho_hi_frac\": \"%d/%d\", \"sub_strips\": %d, \"boxes\": %d, \"min_margin\": %.6f, \"failed\": %d}%s\n",
                A + i, Q, A + i + 1, Q, results[i].sub_strips, results[i].total_boxes, results[i].min_margin, results[i].failed, (i == NS - 1) ? "" : ",");
    fprintf(fp, "  ]\n}\n");
    fclose(fp);
    printf("\nSUMMARY d=%d: failures=%d, sub_strips=%d, boxes=%d, global_min_margin=%+.4f\n", D, total_fail, total_sub, total_boxes, gmm);
    free(results);
    return (total_fail == 0) ? 0 : 1;
}
