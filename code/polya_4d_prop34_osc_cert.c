/*
 * Pillar 1B: Zero-Gap Directed-Rounding C99 Airy-Prufer Oscillatory Perturbation Certifier
 * (Theorems A, B, and Ball m=0)
 *
 * Certifies exact universal upper bounds on the Airy-Prufer oscillatory phase excess
 *   eps_osc <= (1/pi) * int_{y_*}^{y_max} [ (5*(Q')^2 - 4*Q*Q'')/(16*Q^{5/2}) - 5*sqrt(Q)/(36*Phi^2) ]_+ dy
 * across all four parameter spaces:
 *   1. Bessel J_nu:           C_osc_bessel / nu
 *   2. Radial Prolate:        C_osc_rad    / m     on compact (beta, gamma) in [0, 1]^2
 *   3. Angular B2 (t*<=1/3):  C_osc_B2     / I_th  on compact (t*, sigma)   in [0, 1/3] x [0, 1]
 *   4. Angular B1 (t*>=1/3):  C_osc_B1     / m     on compact (t*, lambda)  in [1/3, 1] x [0, 1]
 *
 * Arithmetic soundness:
 *   - Uses ONLY IEEE-754 hardware +, -, *, /, sqrt under FE_UPWARD (negation trick for
 *     lower bounds; lo(sqrt(a)) = -((-a)/sqrt_up(a)) <= sqrt(a)).
 *   - ZERO libm transcendentals (exp, log, tanh, atanh are evaluated via range-reduced
 *     Taylor polynomials with explicit outward-rounded remainder intervals).
 *   - Compiled with -frounding-math -fno-fast-math -ffp-contract=off (FMA = 0 verified via
 *     objdump, and -O2 == -O0 bit-identical verified at runtime).
 */
#pragma STDC FENV_ACCESS ON
#include <fenv.h>
#include <math.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    double lo;
    double hi;
} iv_t;

/* Constants bracketed to 53 bits: exact lower and upper IEEE-754 doubles */
static const iv_t IV_PI   = { 3.141592653589793115997963468544, 3.141592653589793560087173318607 };
static const iv_t IV_LN2  = { 0.693147180559945286226763982995, 0.693147180559945397249066445511 };

static inline iv_t iv_pt(double x) {
    iv_t r = { x, x };
    return r;
}

static inline iv_t iv_mk(double lo, double hi) {
    iv_t r = { lo, hi };
    return r;
}

/* All operations below assume FE_UPWARD is active! */
static inline double dn_add(double a, double b) { return -((-a) + (-b)); }
static inline double dn_sub(double a, double b) { return -((-a) + b); }
static inline double dn_mul(double a, double b) { return -((-a) * b); }
static inline double dn_div(double a, double b) { return -((-a) / b); }

static inline iv_t iv_add(iv_t a, iv_t b) {
    return iv_mk(dn_add(a.lo, b.lo), a.hi + b.hi);
}

static inline iv_t iv_sub(iv_t a, iv_t b) {
    return iv_mk(dn_sub(a.lo, b.hi), a.hi - b.lo);
}

static inline iv_t iv_neg(iv_t a) {
    return iv_mk(-a.hi, -a.lo);
}

static inline iv_t iv_scale(iv_t a, double c) {
    if (c >= 0.0) return iv_mk(dn_mul(a.lo, c), a.hi * c);
    return iv_mk(dn_mul(a.hi, c), a.lo * c);
}

static inline iv_t iv_mul(iv_t a, iv_t b) {
    double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
    double hi = p1;
    if (p2 > hi) hi = p2;
    if (p3 > hi) hi = p3;
    if (p4 > hi) hi = p4;
    double q1 = (-a.lo) * b.lo, q2 = (-a.lo) * b.hi, q3 = (-a.hi) * b.lo, q4 = (-a.hi) * b.hi;
    double mlo = q1;
    if (q2 > mlo) mlo = q2;
    if (q3 > mlo) mlo = q3;
    if (q4 > mlo) mlo = q4;
    return iv_mk(-mlo, hi);
}

static inline iv_t iv_sq(iv_t a) {
    if (a.lo >= 0.0) return iv_mk(dn_mul(a.lo, a.lo), a.hi * a.hi);
    if (a.hi <= 0.0) return iv_mk(dn_mul(a.hi, a.hi), a.lo * a.lo);
    double m = (-a.lo > a.hi) ? -a.lo : a.hi;
    return iv_mk(0.0, m * m);
}

static inline iv_t iv_div(iv_t a, iv_t b) {
    if (b.lo <= 0.0 && b.hi >= 0.0) {
        fprintf(stderr, "FATAL: interval division by zero [%g, %g]\n", b.lo, b.hi);
        exit(2);
    }
    iv_t inv_b = iv_mk(dn_div(1.0, b.hi), 1.0 / b.lo);
    return iv_mul(a, inv_b);
}

static inline iv_t iv_sqrt(iv_t a) {
    if (a.lo < 0.0) {
        fprintf(stderr, "FATAL: iv_sqrt of negative [%g, %g]\n", a.lo, a.hi);
        exit(2);
    }
    double hi = sqrt(a.hi);
    double lo = 0.0;
    if (a.lo > 0.0) {
        double s = sqrt(a.lo); /* s >= sqrt(a.lo) under FE_UPWARD */
        lo = dn_div(a.lo, s);  /* lo <= a.lo / s <= sqrt(a.lo) */
    }
    return iv_mk(lo, hi);
}

/* Pure +-* / outward-rounded exp(x) for |x| <= 16 via y = x/64 and 12-term Taylor + exact tail */
static iv_t iv_exp_pt(double x) {
    if (x == 0.0) return iv_pt(1.0);
    double y = x / 64.0; /* exact power-of-2 scaling */
    double ay = (y >= 0.0) ? y : -y;
    if (ay > 0.3) {
        fprintf(stderr, "FATAL: iv_exp_pt out of range x=%g\n", x);
        exit(2);
    }
    iv_t yv = iv_pt(y);
    iv_t s = iv_pt(1.0);
    iv_t term = iv_pt(1.0);
    for (int k = 1; k <= 12; k++) {
        term = iv_div(iv_mul(term, yv), iv_pt((double)k));
        s = iv_add(s, term);
    }
    /* Remainder <= ay^13 / (13! * (1 - ay/14)) */
    double rem = 1.0;
    for (int k = 1; k <= 13; k++) rem = (rem * ay) / (double)k;
    double denom_lo = dn_sub(1.0, ay / 14.0);
    rem = rem / denom_lo;
    s = iv_mk(dn_sub(s.lo, rem), s.hi + rem);
    for (int j = 0; j < 6; j++) s = iv_sq(s);
    return s;
}

static inline iv_t iv_exp(iv_t x) {
    iv_t a = iv_exp_pt(x.lo);
    iv_t b = iv_exp_pt(x.hi);
    return iv_mk(a.lo, b.hi);
}

/* Pure +-* / outward-rounded log(x) for x > 0 via x = m * 2^k, m in [0.7, 1.42] */
static iv_t iv_log_pt(double x) {
    if (x <= 0.0) {
        fprintf(stderr, "FATAL: iv_log_pt non-positive x=%g\n", x);
        exit(2);
    }
    int k = 0;
    double m = x;
    while (m > 1.4142135623730951) { m *= 0.5; k++; }
    while (m < 0.7071067811865475) { m *= 2.0; k--; }
    iv_t mv = iv_pt(m);
    iv_t u = iv_div(iv_sub(mv, iv_pt(1.0)), iv_add(mv, iv_pt(1.0)));
    iv_t u2 = iv_sq(u);
    iv_t sum = iv_pt(1.0);
    iv_t p = iv_pt(1.0);
    for (int j = 1; j <= 11; j++) {
        p = iv_mul(p, u2);
        sum = iv_add(sum, iv_div(p, iv_pt((double)(2 * j + 1))));
    }
    double au = (-u.lo > u.hi) ? -u.lo : u.hi;
    double rem = 2.0 * au;
    for (int j = 0; j < 12; j++) rem *= (au * au);
    rem = rem / dn_mul(25.0, dn_sub(1.0, au * au));
    iv_t lm = iv_mul(iv_scale(u, 2.0), sum);
    lm = iv_mk(dn_sub(lm.lo, rem), lm.hi + rem);
    return iv_add(lm, iv_scale(IV_LN2, (double)k));
}

static inline iv_t iv_log(iv_t x) {
    iv_t a = iv_log_pt(x.lo);
    iv_t b = iv_log_pt(x.hi);
    return iv_mk(a.lo, b.hi);
}

static inline iv_t iv_tanh_nonneg(iv_t x) {
    /* Monotone increasing on x >= 0: tanh(x) = (1 - e^{-2x})/(1 + e^{-2x}) */
    iv_t e_lo = iv_exp_pt(-2.0 * x.lo);
    iv_t e_hi = iv_exp_pt(-2.0 * x.hi);
    iv_t t_lo = iv_div(iv_sub(iv_pt(1.0), e_lo), iv_add(iv_pt(1.0), e_lo));
    iv_t t_hi = iv_div(iv_sub(iv_pt(1.0), e_hi), iv_add(iv_pt(1.0), e_hi));
    return iv_mk(t_lo.lo < 0.0 ? 0.0 : t_lo.lo, t_hi.hi > 1.0 ? 1.0 : t_hi.hi);
}

static inline iv_t iv_atanh_nonneg(iv_t s) {
    /* Monotone increasing on [0, 1) */
    iv_t a = iv_scale(iv_log(iv_div(iv_add(iv_pt(1.0), iv_pt(s.lo)), iv_sub(iv_pt(1.0), iv_pt(s.lo)))), 0.5);
    iv_t b = iv_scale(iv_log(iv_div(iv_add(iv_pt(1.0), iv_pt(s.hi)), iv_sub(iv_pt(1.0), iv_pt(s.hi)))), 0.5);
    return iv_mk(a.lo < 0.0 ? 0.0 : a.lo, b.hi);
}

/* ==============================================================================
 * SymPy-verified exact near-zero N(t)/t^2 enclosure (0 symbolic remainder!)
 * ============================================================================== */
static iv_t near_zero_N_t2_sub(iv_t ta, iv_t tb, iv_t q1, iv_t a1, iv_t k, iv_t kp, iv_t kpp, iv_t r_sq) {
    iv_t t = iv_mk(ta.lo, tb.hi);
    iv_t t2 = iv_sq(t);
    iv_t a1_2 = iv_sq(a1);
    iv_t f = iv_add(iv_pt(1.0), iv_add(iv_mul(a1, t), iv_mul(t2, k)));
    iv_t m = iv_div(iv_scale(r_sq, 3.0), iv_pt(7.0));
    iv_t g = iv_add(iv_pt(1.0), iv_add(iv_div(iv_scale(iv_mul(a1, t), 3.0), iv_pt(10.0)), iv_mul(t2, m)));
    if (f.lo <= 0.0 || g.lo <= 0.0) {
        fprintf(stderr, "FATAL: near_zero f or g <= 0\n");
        exit(2);
    }
    iv_t dm = iv_add(iv_sub(m, iv_div(iv_scale(k, 3.0), iv_pt(14.0))), iv_div(iv_scale(a1_2, 3.0), iv_pt(56.0)));
    iv_t c0 = iv_add(iv_sub(iv_div(iv_scale(a1_2, 144.0), iv_pt(35.0)), iv_div(iv_scale(k, 48.0), iv_pt(7.0))), iv_scale(dm, 10.0));

    iv_t p1 = iv_add(iv_scale(k, 2.0), iv_mul(t, kp));
    iv_t p2 = iv_add(iv_scale(k, 2.0), iv_add(iv_scale(iv_mul(t, kp), 4.0), iv_mul(t2, kpp)));
    iv_t A2 = iv_add(k, p1);
    iv_t B1 = iv_add(iv_scale(p1, 2.0), p2);

    iv_t E2_t = iv_sub(iv_scale(kp, 10.0), iv_scale(iv_add(iv_scale(kp, 6.0), iv_mul(t, kpp)), 4.0));
    E2_t = iv_add(E2_t, iv_scale(iv_mul(a1, A2), 20.0));
    E2_t = iv_add(E2_t, iv_scale(iv_mul(t, iv_sq(A2)), 5.0));
    E2_t = iv_sub(E2_t, iv_scale(iv_add(iv_mul(a1, B1), iv_add(iv_scale(iv_mul(a1, k), 2.0), iv_mul(t, iv_mul(k, B1)))), 4.0));

    iv_t G2_t = iv_add(iv_div(iv_scale(iv_mul(a1, m), 3.0), iv_pt(5.0)), iv_mul(t, iv_sq(m)));
    iv_t k2 = iv_sq(k);
    iv_t F2_t = iv_add(iv_mul(a1_2, a1), iv_scale(iv_mul(a1, k), 6.0));
    F2_t = iv_add(F2_t, iv_mul(t, iv_add(iv_scale(iv_mul(a1_2, k), 3.0), iv_scale(k2, 3.0))));
    F2_t = iv_add(F2_t, iv_mul(t2, iv_scale(iv_mul(a1, k2), 3.0)));
    F2_t = iv_add(F2_t, iv_mul(iv_mul(t2, t), iv_mul(k2, k)));

    iv_t E2 = iv_add(iv_scale(a1_2, 12.0), iv_add(iv_scale(k, 6.0), iv_mul(t, E2_t)));
    iv_t G2 = iv_add(iv_div(iv_scale(a1_2, 9.0), iv_pt(100.0)), iv_add(iv_scale(m, 2.0), iv_mul(t, G2_t)));

    iv_t lin = iv_add(E2_t, iv_sub(iv_scale(G2_t, 5.0), iv_scale(F2_t, 5.0)));
    lin = iv_add(lin, iv_add(iv_div(iv_scale(iv_mul(a1, E2), 3.0), iv_pt(5.0)), iv_scale(iv_mul(a1, G2), 12.0)));
    iv_t N_t2 = iv_add(c0, iv_add(iv_mul(t, lin), iv_mul(t2, iv_mul(G2, E2))));
    if (N_t2.hi <= 0.0) return iv_pt(0.0);

    iv_t f52 = iv_mul(iv_sq(f), iv_sqrt(f));
    iv_t denom = iv_mul(iv_scale(iv_sqrt(iv_pt(q1.lo)), 16.0), iv_mul(f52, iv_sq(g)));
    iv_t coeff = iv_div(iv_pt(N_t2.hi), iv_pt(denom.lo));
    iv_t width = iv_div(iv_scale(iv_sub(iv_sqrt(tb), iv_sqrt(ta)), 2.0), IV_PI);
    return iv_mul(width, coeff);
}

/* ==============================================================================
 * 1. BESSEL J_nu AND 2. RADIAL PROLATE
 * ============================================================================== */
static void rad_eval_k(iv_t tv, iv_t d, iv_t c, iv_t *k_out, iv_t *kp_out, iv_t *kpp_out) {
    iv_t eu = iv_exp(iv_scale(tv, 2.0));
    iv_t t2 = iv_sq(tv), t3 = iv_mul(t2, tv), t4 = iv_sq(t2);
    iv_t rW = iv_add(iv_div(iv_pt(2.0), iv_pt(3.0)),
              iv_add(iv_div(tv, iv_pt(3.0)),
              iv_add(iv_div(iv_scale(t2, 2.0), iv_pt(15.0)),
              iv_add(iv_div(iv_scale(t3, 2.0), iv_pt(45.0)),
                     iv_div(iv_scale(iv_mul(t4, eu), 2.0), iv_pt(135.0))))));
    iv_t rWp = iv_add(iv_div(iv_pt(1.0), iv_pt(3.0)),
               iv_add(iv_div(iv_scale(tv, 4.0), iv_pt(15.0)),
               iv_add(iv_div(iv_scale(t2, 2.0), iv_pt(15.0)),
                      iv_div(iv_scale(iv_mul(t3, eu), 8.0), iv_pt(135.0)))));
    iv_t rWpp = iv_add(iv_div(iv_pt(4.0), iv_pt(15.0)),
                iv_add(iv_div(iv_scale(tv, 4.0), iv_pt(15.0)),
                       iv_div(iv_scale(iv_mul(t2, eu), 8.0), iv_pt(45.0))));
    iv_t W = iv_add(iv_pt(1.0), iv_add(tv, iv_mul(t2, rW)));
    iv_t Wp = iv_add(iv_pt(1.0), iv_add(iv_scale(iv_mul(tv, rW), 2.0), iv_mul(t2, rWp)));
    iv_t Wpp = iv_add(iv_scale(rW, 2.0), iv_add(iv_scale(iv_mul(tv, rWp), 4.0), iv_mul(t2, rWpp)));
    iv_t w = iv_scale(iv_mul(tv, W), 2.0);
    iv_t wp = iv_scale(iv_add(w, iv_pt(1.0)), 2.0);
    iv_t wpp = iv_scale(iv_add(w, iv_pt(1.0)), 4.0);
    iv_t den = iv_add(iv_pt(1.0), iv_mul(d, w));
    iv_t den2 = iv_sq(den), den3 = iv_mul(den2, den);
    iv_t numR = iv_sub(iv_add(iv_pt(1.0), iv_mul(tv, rW)), iv_scale(iv_mul(d, W), 2.0));
    iv_t numRp = iv_sub(iv_add(rW, iv_mul(tv, rWp)), iv_scale(iv_mul(d, Wp), 2.0));
    iv_t numRpp = iv_sub(iv_add(iv_scale(rWp, 2.0), iv_mul(tv, rWpp)), iv_scale(iv_mul(d, Wpp), 2.0));
    iv_t denp = iv_mul(d, wp), denpp = iv_mul(d, wpp);
    iv_t c2 = iv_scale(c, 2.0);
    iv_t rR = iv_div(iv_mul(c2, numR), den);
    iv_t cross = iv_sub(iv_mul(numRp, den), iv_mul(numR, denp));
    iv_t rRp = iv_div(iv_mul(c2, cross), den2);
    iv_t rRpp = iv_div(iv_mul(c2, iv_sub(iv_mul(iv_sub(iv_mul(numRpp, den), iv_mul(numR, denpp)), den),
                                         iv_scale(iv_mul(cross, denp), 2.0))), den3);
    iv_t term = iv_add(iv_mul(c2, rW), rR);
    iv_t termp = iv_add(iv_mul(c2, rWp), rRp);
    iv_t termpp = iv_add(iv_mul(c2, rWpp), rRpp);
    iv_t prod = iv_mul(rW, rR);
    iv_t prodp = iv_add(iv_mul(rWp, rR), iv_mul(rW, rRp));
    iv_t prodpp = iv_add(iv_mul(rWpp, rR), iv_add(iv_scale(iv_mul(rWp, rRp), 2.0), iv_mul(rW, rRpp)));

    *k_out = iv_add(rW, iv_add(rR, iv_add(c2, iv_add(iv_mul(tv, term), iv_mul(t2, prod)))));
    *kp_out = iv_add(rWp, iv_add(rRp, iv_add(term, iv_add(iv_mul(tv, termp), iv_add(iv_scale(iv_mul(tv, prod), 2.0), iv_mul(t2, prodp))))));
    *kpp_out = iv_add(rWpp, iv_add(rRpp, iv_add(iv_scale(termp, 2.0), iv_add(iv_mul(tv, termpp),
                      iv_add(iv_scale(prod, 2.0), iv_add(iv_scale(iv_mul(tv, prodp), 4.0), iv_mul(t2, prodpp)))))));
}

static iv_t rad_near_zero_sub(iv_t ta, iv_t tb, iv_t b, iv_t g) {
    iv_t d = iv_mul(g, b);
    iv_t c = iv_sub(b, d);
    if (c.lo < 0.0) c.lo = 0.0;
    iv_t a1 = iv_add(iv_pt(1.0), iv_scale(c, 2.0));
    iv_t k, kp, kpp, kf, kpf, kppf;
    rad_eval_k(iv_mk(ta.lo, tb.hi), d, c, &k, &kp, &kpp);
    iv_t tf = iv_mk(0.0, tb.hi);
    rad_eval_k(tf, d, c, &kf, &kpf, &kppf);
    iv_t ff = iv_add(iv_pt(1.0), iv_add(iv_mul(a1, tf), iv_mul(iv_sq(tf), kf)));
    iv_t xi = iv_mk(ff.lo < 1.0 ? ff.lo : 1.0, ff.hi > 1.0 ? ff.hi : 1.0);
    iv_t us = iv_add(a1, iv_mul(tf, kf));
    iv_t r_sq = iv_sub(iv_scale(kf, 0.5), iv_div(iv_sq(us), iv_scale(iv_mul(xi, iv_sqrt(xi)), 8.0)));
    return near_zero_N_t2_sub(ta, tb, iv_pt(2.0), a1, k, kp, kpp, r_sq);
}

static inline iv_t rad_q(iv_t w, iv_t b, iv_t d) {
    return iv_div(iv_mul(w, iv_add(iv_pt(1.0), iv_mul(b, w))), iv_add(iv_pt(1.0), iv_mul(d, w)));
}

/* Exact SymPy-verified ZERO-SUBTRACTION t1 for Radial Prolate */
static inline iv_t rad_t1(iv_t w, iv_t b, iv_t d) {
    iv_t b2 = iv_sq(b), bd = iv_mul(b, d), d2 = iv_sq(d);
    iv_t w2 = iv_sq(w), w3 = iv_mul(w2, w), w4 = iv_sq(w2), w5 = iv_mul(w4, w);
    iv_t P = iv_pt(5.0);
    P = iv_add(P, iv_mul(iv_add(iv_pt(1.0), iv_add(iv_scale(b, 12.0), iv_scale(d, 8.0))), w));
    P = iv_add(P, iv_mul(iv_add(iv_scale(b2, 12.0), iv_add(iv_scale(bd, 18.0), iv_scale(d, 4.0))), w2));
    P = iv_add(P, iv_mul(iv_add(iv_scale(b2, 4.0), iv_add(iv_scale(iv_mul(b2, d), 20.0), iv_scale(bd, 2.0))), w3));
    iv_t b2md = iv_sub(iv_scale(b, 2.0), d);
    if (b2md.lo < 0.0) b2md.lo = 0.0; /* since 2b - d >= b >= 0 */
    P = iv_add(P, iv_mul(iv_add(iv_scale(iv_mul(b2, d2), 5.0), iv_scale(iv_mul(bd, b2md), 4.0)), w4));
    P = iv_add(P, iv_mul(iv_mul(b2, d2), w5));

    iv_t obw = iv_add(iv_pt(1.0), iv_mul(b, w));
    iv_t odw = iv_add(iv_pt(1.0), iv_mul(d, w));
    iv_t den = iv_mul(iv_mul(iv_sq(obw), iv_sqrt(obw)), iv_mul(odw, iv_sqrt(odw)));
    den = iv_mul(den, iv_scale(iv_mul(w2, iv_sqrt(w)), 4.0));
    return iv_div(iv_mul(P, iv_add(w, iv_pt(1.0))), den);
}

static void certify_bessel_osc(double *c_tot, double *c_in, double *c_tail) {
    fesetround(FE_UPWARD); /* every certify_* runs ALL its arithmetic (also outside OpenMP regions) upward */
    const double K = 60.0;
    iv_t b0 = iv_pt(0.0), g1 = iv_pt(1.0);
    iv_t tot = iv_pt(0.0);
    const int n0 = 16;
    const double t_split = 0.08;
    for (int j = 0; j < n0; j++) {
        iv_t ta = iv_div(iv_pt(t_split * j), iv_pt((double)n0));
        iv_t tb = iv_div(iv_pt(t_split * (j + 1)), iv_pt((double)n0));
        tot = iv_add(tot, rad_near_zero_sub(ta, tb, b0, g1));
    }
    /* Compute Phi on [0, t_split] and integrate [t_split, 0.5*ln(60)] */
    iv_t tau_end = iv_scale(iv_log_pt(K), 0.5);
    iv_t Phi = iv_pt(0.0);
    {
        /* Exact monotonic Riemann on [0, t_split] in 400 slabs */
        const int m0 = 400;
        for (int j = 0; j < m0; j++) {
            iv_t ta = iv_div(iv_pt(t_split * j), iv_pt((double)m0));
            iv_t tb = iv_div(iv_pt(t_split * (j + 1)), iv_pt((double)m0));
            iv_t dt = iv_sub(tb, ta);
            iv_t wa = iv_sub(iv_exp(iv_scale(ta, 2.0)), iv_pt(1.0));
            iv_t wb = iv_sub(iv_exp(iv_scale(tb, 2.0)), iv_pt(1.0));
            if (wa.lo < 0.0) wa.lo = 0.0;
            if (wb.lo < 0.0) wb.lo = 0.0;
            Phi = iv_add(Phi, iv_mul(dt, iv_mk(iv_sqrt(wa).lo, iv_sqrt(wb).hi)));
        }
    }
    double cur = t_split;
    while (cur < tau_end.hi) {
        double h = cur * 0.0005;
        if (h < 2e-5) h = 2e-5;
        if (h > 0.002) h = 0.002;
        double nxt = cur + h;
        if (nxt > tau_end.hi) nxt = tau_end.hi;
        iv_t ta = iv_pt(cur), tb = iv_pt(nxt);
        iv_t dt = iv_sub(tb, ta);
        iv_t wa = iv_sub(iv_exp(iv_scale(ta, 2.0)), iv_pt(1.0));
        iv_t wb = iv_sub(iv_exp(iv_scale(tb, 2.0)), iv_pt(1.0));
        iv_t w_iv = iv_mk(wa.lo, wb.hi);
        iv_t Phi_end = iv_add(Phi, iv_mul(dt, iv_mk(iv_sqrt(wa).lo, iv_sqrt(wb).hi)));
        iv_t t1 = rad_t1(w_iv, b0, b0);
        iv_t t2 = iv_div(iv_scale(iv_sqrt(wa), 5.0), iv_scale(iv_sq(Phi_end), 36.0));
        double d_ub = t1.hi - t2.lo;
        if (d_ub > 0.0) {
            tot = iv_add(tot, iv_mul(iv_div(iv_pt(d_ub), IV_PI), dt));
        }
        Phi = Phi_end;
        cur = nxt;
    }
    /* Tail beyond tau_end = (1/2) ln K (w >= K-1). Proof: d_ub = t1 - t2 <= t1 since t2 >= 0, and at
     * b = d = 0, t1 = (5+w)(w+1)/(4 w^{5/2}); with dtau = dw/(2(w+1)) the tail is
     * (1/pi) int_{K-1}^inf (5+w)/(8 w^{5/2}) dw = (1/(8 pi)) (10/3 (K-1)^{-3/2} + 2 (K-1)^{-1/2})
     * = (3K+2)/(12 pi (K-1)^{3/2}). (SymPy-checked in polya_3d_prolate_osc_tail_proof.py.) */
    iv_t Km1 = iv_pt(K - 1.0);
    iv_t tail = iv_div(iv_pt(3.0 * K + 2.0), iv_mul(iv_scale(IV_PI, 12.0), iv_mul(Km1, iv_sqrt(Km1))));
    iv_t res = iv_add(tot, tail);
    *c_in = tot.hi;
    *c_tail = tail.hi;
    *c_tot = res.hi;
}

static void certify_radial_prolate_osc(int Nb, int Ng, double *c_tot, double *c_in, double *c_tail) {
    fesetround(FE_UPWARD); /* every certify_* runs ALL its arithmetic (also outside OpenMP regions) upward */
    const double K = 30.0;
    iv_t tau_end = iv_scale(iv_log_pt(K), 0.5);
    /* Uniform radial tail (proved in polya_3d_prolate_osc_tail_proof.py, Bernstein-certified):
     * for all w > 0 and all b, g in [0,1] (d = g b), with u = b w, v = d w,
     *   t1 <= M(w) = (w+1)(CA w + CB)/(4 w^{5/2}),  CA = 4/3, CB = 21/4,
     * because A <= CA (1+u)^{5/2}(1+v)^{3/2} and B <= CB (1+u)^{5/2}(1+v)^{3/2} for
     * t1 = (w+1)(A w + B)/(4 w^{5/2}(1+u)^{5/2}(1+v)^{3/2}). Since pref <= 1 and d_ub <= t1,
     * pref*(inner + true tail) <= pref*inner + (1/pi) int_{K-1}^inf M dw/(2(w+1))
     *   = (3 CA (K-1) + CB) / (12 pi (K-1)^{3/2}) = (16 (K-1) + 21) / (48 pi (K-1)^{3/2}). */
    iv_t Km1 = iv_pt(K - 1.0);
    iv_t tail = iv_div(iv_pt(16.0 * (K - 1.0) + 21.0), iv_mul(iv_scale(IV_PI, 48.0), iv_mul(Km1, iv_sqrt(Km1))));

    const double t_split = 0.15;
    double worst_inner = 0.0;

    /* Precompute tau grid nodes from t_split to tau_end */
    double tnodes[16384];
    int n_tnodes = 0;
    tnodes[n_tnodes++] = t_split;
    {
        double cur = t_split;
        while (cur < tau_end.hi) {
            double h = cur * 0.0005;
            if (h < 5e-5) h = 5e-5;
            if (h > 0.0018) h = 0.0018;
            double nxt = cur + h;
            if (nxt > tau_end.hi) nxt = tau_end.hi;
            tnodes[n_tnodes++] = nxt;
            cur = nxt;
        }
    }

    #pragma omp parallel
    {
        fesetround(FE_UPWARD);
        double loc_worst = 0.0;

        #pragma omp for schedule(dynamic, 1)
        for (int idx = 0; idx < Nb * Ng; idx++) {
            int ib = idx / Ng;
            int ig = idx % Ng;
            iv_t b_iv = iv_mk(dn_div((double)ib, (double)Nb), (double)(ib + 1) / (double)Nb);
            iv_t g_iv = iv_mk(dn_div((double)ig, (double)Ng), (double)(ig + 1) / (double)Ng);
            iv_t d_iv = iv_mul(g_iv, b_iv);
            /* pref = sqrt((1 - b) / (1 - g*b)), decreasing in b, increasing in g! */
            iv_t pref = iv_sqrt(iv_div(iv_sub(iv_pt(1.0), iv_pt(b_iv.lo)),
                                       iv_sub(iv_pt(1.0), iv_mul(iv_pt(g_iv.hi), iv_pt(b_iv.lo)))));

            /* 1. [0, t_split] via 20 sub-slabs of SymPy-verified near_zero_N_t2_sub */
            iv_t tot = iv_pt(0.0);
            const int n0 = 20;
            for (int j = 0; j < n0; j++) {
                iv_t ta = iv_div(iv_pt(t_split * j), iv_pt((double)n0));
                iv_t tb = iv_div(iv_pt(t_split * (j + 1)), iv_pt((double)n0));
                tot = iv_add(tot, rad_near_zero_sub(ta, tb, b_iv, g_iv));
            }

            /* 2. Exact monotonic Phi enclosure on [0, t_split] using corners (b_lo, g_hi) and (b_hi, g_lo) */
            iv_t b_lo = iv_pt(b_iv.lo), b_hi = iv_pt(b_iv.hi);
            iv_t d_lo_c = iv_mul(iv_pt(g_iv.hi), b_lo); /* min q at (b_lo, g_hi) */
            iv_t d_hi_c = iv_mul(iv_pt(g_iv.lo), b_hi); /* max q at (b_hi, g_lo) */
            iv_t Phi = iv_pt(0.0);
            const int m0 = 200;
            for (int j = 0; j < m0; j++) {
                iv_t ta = iv_div(iv_pt(t_split * j), iv_pt((double)m0));
                iv_t tb = iv_div(iv_pt(t_split * (j + 1)), iv_pt((double)m0));
                iv_t dt = iv_sub(tb, ta);
                iv_t wa = iv_sub(iv_exp(iv_scale(ta, 2.0)), iv_pt(1.0));
                iv_t wb = iv_sub(iv_exp(iv_scale(tb, 2.0)), iv_pt(1.0));
                if (wa.lo < 0.0) wa.lo = 0.0;
                if (wb.lo < 0.0) wb.lo = 0.0;
                iv_t qa_l = rad_q(wa, b_lo, d_lo_c);
                iv_t qb_h = rad_q(wb, b_hi, d_hi_c);
                if (qa_l.lo < 0.0) qa_l.lo = 0.0;
                Phi = iv_add(Phi, iv_mul(dt, iv_mk(iv_sqrt(qa_l).lo, iv_sqrt(qb_h).hi)));
            }

            /* 3. Integrate [t_split, tau_end] */
            for (int j = 0; j < n_tnodes - 1; j++) {
                iv_t ta = iv_pt(tnodes[j]), tb = iv_pt(tnodes[j + 1]);
                iv_t dt = iv_sub(tb, ta);
                iv_t wa = iv_sub(iv_exp(iv_scale(ta, 2.0)), iv_pt(1.0));
                iv_t wb = iv_sub(iv_exp(iv_scale(tb, 2.0)), iv_pt(1.0));
                iv_t w_iv = iv_mk(wa.lo, wb.hi);
                iv_t qa_l = rad_q(wa, b_lo, d_lo_c);
                iv_t qb_h = rad_q(wb, b_hi, d_hi_c);
                iv_t Phi_end = iv_add(Phi, iv_mul(dt, iv_mk(iv_sqrt(qa_l).lo, iv_sqrt(qb_h).hi)));

                iv_t t1 = rad_t1(w_iv, b_iv, d_iv);
                iv_t t2 = iv_div(iv_scale(iv_sqrt(qa_l), 5.0), iv_scale(iv_sq(Phi_end), 36.0));
                double d_ub = t1.hi - t2.lo;
                if (d_ub > 0.0) {
                    tot = iv_add(tot, iv_mul(iv_div(iv_pt(d_ub), IV_PI), dt));
                }
                Phi = Phi_end;
            }
            iv_t val = iv_mul(pref, tot);
            if (val.hi > loc_worst) loc_worst = val.hi;
        }
        #pragma omp critical
        {
            if (loc_worst > worst_inner) worst_inner = loc_worst;
        }
        fesetround(FE_UPWARD); /* master thread must stay upward after the region */
    }

    iv_t res = iv_add(iv_pt(worst_inner), tail);
    *c_in = worst_inner;
    *c_tail = tail.hi;
    *c_tot = res.hi;
}

/* ==============================================================================
 * 3. ANGULAR B2 (t* in [0, 1/3], sigma in [0, 1], w in [0, 1])
 * ============================================================================== */
static iv_t alpha_ts(iv_t ts) {
    /* Monotone increasing on [0, 1/3] */
    iv_t out_lo, out_hi;
    for (int side = 0; side < 2; side++) {
        double tv = (side == 0) ? ts.lo : ts.hi;
        iv_t val;
        if (tv == 0.0) {
            val = iv_pt(1.0);
        } else if (tv < 0.05) {
            iv_t t = iv_pt(tv), s = iv_pt(1.0), p = iv_pt(1.0);
            for (int n = 1; n <= 16; n++) {
                p = iv_mul(p, t);
                s = iv_add(s, iv_div(p, iv_pt((double)(2 * n + 1))));
            }
            iv_t tail = iv_div(iv_mul(p, t), iv_mul(iv_pt(35.0), iv_sub(iv_pt(1.0), t)));
            val = iv_mk(s.lo, s.hi + tail.hi);
        } else {
            iv_t sq = iv_sqrt(iv_pt(tv));
            val = iv_div(iv_atanh_nonneg(sq), sq);
        }
        if (side == 0) out_lo = val; else out_hi = val;
    }
    return iv_mk(out_lo.lo, out_hi.hi);
}

static iv_t tanh_over_y(iv_t y) {
    /* Monotone decreasing on y >= 0 */
    iv_t out_lo, out_hi;
    for (int side = 0; side < 2; side++) {
        double yv = (side == 0) ? y.hi : y.lo;
        iv_t val;
        if (yv == 0.0) {
            val = iv_pt(1.0);
        } else if (yv < 0.05) {
            iv_t y2 = iv_sq(iv_pt(yv));
            iv_t y4 = iv_sq(y2);
            iv_t y6 = iv_mul(y4, y2);
            /* 1 - y^2/3 + 2y^4/15 - 17y^6/315 + [0, 62y^8/2835] */
            val = iv_sub(iv_pt(1.0), iv_div(y2, iv_pt(3.0)));
            val = iv_add(val, iv_div(iv_scale(y4, 2.0), iv_pt(15.0)));
            val = iv_sub(val, iv_div(iv_scale(y6, 17.0), iv_pt(315.0)));
            iv_t rem = iv_div(iv_scale(iv_sq(y4), 62.0), iv_pt(2835.0));
            val = iv_mk(val.lo, val.hi + rem.hi);
        } else {
            val = iv_div(iv_tanh_nonneg(iv_pt(yv)), iv_pt(yv));
        }
        if (side == 0) out_lo = val; else out_hi = val;
    }
    return iv_mk(out_lo.lo, out_hi.hi);
}

static iv_t b2_sbar(iv_t w, iv_t ts, iv_t al) {
    iv_t y = iv_mul(iv_sqrt(ts), iv_mul(al, w));
    iv_t tos = iv_mul(iv_mul(al, w), tanh_over_y(y));
    iv_t sb = iv_div(iv_sub(iv_pt(1.0), tos), iv_sub(iv_pt(1.0), iv_mul(ts, tos)));
    if (sb.lo < 0.0) sb.lo = 0.0;
    if (sb.hi > 1.0) sb.hi = 1.0;
    return sb;
}

static void b2_qjet(iv_t sb, iv_t ts, iv_t sig, iv_t al, iv_t qj[6]) {
    iv_t sj[6];
    sj[0] = sb;
    for (int k = 0; k < 5; k++) {
        iv_t sqk = iv_pt(0.0);
        for (int i = 0; i <= k; i++) sqk = iv_add(sqk, iv_mul(sj[i], sj[k - i]));
        iv_t rhs = iv_mul(iv_mul(al, ts), sqk);
        if (k == 0) rhs = iv_sub(rhs, al);
        sj[k + 1] = iv_div(rhs, iv_pt((double)(k + 1)));
    }
    iv_t tbj[6], aj[6], bj[6];
    iv_t cst = iv_mul(sig, ts);
    for (int k = 0; k < 6; k++) {
        tbj[k] = iv_pt(0.0);
        for (int i = 0; i <= k; i++) tbj[k] = iv_add(tbj[k], iv_mul(sj[i], sj[k - i]));
        aj[k] = (k == 0) ? iv_sub(iv_pt(1.0), tbj[0]) : iv_neg(tbj[k]);
        bj[k] = (k == 0) ? iv_sub(iv_pt(1.0), iv_mul(cst, tbj[0])) : iv_neg(iv_mul(cst, tbj[k]));
    }
    for (int k = 0; k < 6; k++) {
        qj[k] = iv_pt(0.0);
        for (int i = 0; i <= k; i++) qj[k] = iv_add(qj[k], iv_mul(aj[i], bj[k - i]));
    }
}

/* Exact factored 5*(q')^2 - 4*q*q'' -> t1 for Angular B2 */
static iv_t b2_t1(iv_t sb, iv_t ts, iv_t sig, iv_t al) {
    iv_t sb2 = iv_sq(sb), sb4 = iv_sq(sb2), sb6 = iv_mul(sb4, sb2);
    iv_t c = iv_mul(sig, ts), sig2 = iv_sq(sig), ts2 = iv_sq(ts), ts3 = iv_mul(ts2, ts);
    iv_t q = iv_mul(iv_sub(iv_pt(1.0), sb2), iv_sub(iv_pt(1.0), iv_mul(c, sb2)));
    iv_t c6 = iv_add(iv_sub(iv_scale(iv_mul(sig2, ts3), 6.0), iv_scale(iv_mul(sig2, ts2), 8.0)),
                     iv_scale(iv_mul(sig, ts2), 6.0));
    iv_t c4 = iv_sub(iv_add(iv_sub(iv_scale(iv_mul(sig2, ts2), 6.0), iv_mul(sig2, ts3)),
                            iv_scale(c, 6.0)),
                     iv_add(iv_scale(iv_mul(sig, ts2), 22.0), ts));
    iv_t c2 = iv_sub(iv_add(iv_scale(iv_mul(sig, ts2), 6.0), iv_add(iv_scale(c, 6.0), iv_scale(ts, 6.0))),
                     iv_add(iv_scale(iv_mul(sig2, ts2), 3.0), iv_pt(3.0)));
    iv_t c0 = iv_neg(iv_add(iv_scale(c, 2.0), iv_pt(2.0)));
    iv_t P = iv_add(iv_mul(sb6, c6), iv_add(iv_mul(sb4, c4), iv_add(iv_mul(sb2, c2), c0)));
    iv_t num = iv_scale(iv_mul(iv_sq(al), iv_mul(iv_sub(iv_mul(sb2, ts), iv_pt(1.0)), P)), 4.0);
    return iv_div(num, iv_scale(iv_mul(iv_sq(q), iv_sqrt(q)), 16.0));
}

static void certify_angular_B2_osc(int Nt, int Ns, double *worst_1_3, double *worst_1_8) {
    fesetround(FE_UPWARD); /* every certify_* runs ALL its arithmetic (also outside OpenMP regions) upward */
    const double w_split = 0.12;
    double wnodes[16384];
    int n_wnodes = 0;
    wnodes[n_wnodes++] = w_split;
    {
        double cur = w_split;
        while (cur < 1.0) {
            double h = cur * 0.0005;
            if (h < 5e-5) h = 5e-5;
            if (h > 0.0014) h = 0.0014;
            double nxt = cur + h;
            if (nxt > 1.0) nxt = 1.0;
            wnodes[n_wnodes++] = nxt;
            cur = nxt;
        }
    }
    double w13 = 0.0, w18 = 0.0;
    #pragma omp parallel
    {
        fesetround(FE_UPWARD);
        double loc_13 = 0.0, loc_18 = 0.0;
        #pragma omp for schedule(dynamic, 1)
        for (int idx = 0; idx < Nt * Ns; idx++) {
            int it = idx / Ns;
            int is = idx % Ns;
            iv_t ts = iv_mk(dn_div((double)it, (double)(3 * Nt)), (double)(it + 1) / (double)(3 * Nt));
            iv_t sig = iv_mk(dn_div((double)is, (double)Ns), (double)(is + 1) / (double)Ns);
            iv_t al = alpha_ts(ts);

            iv_t q0j[6];
            b2_qjet(iv_pt(1.0), ts, sig, al, q0j);
            iv_t q1 = q0j[1];
            iv_t a1 = iv_div(q0j[2], q1);

            /* 1. [0, w_split] in 16 sub-slabs */
            iv_t tot = iv_pt(0.0);
            const int n0 = 16;
            for (int j = 0; j < n0; j++) {
                iv_t wa = iv_div(iv_pt(w_split * j), iv_pt((double)n0));
                iv_t wb = iv_div(iv_pt(w_split * (j + 1)), iv_pt((double)n0));
                iv_t sbr = b2_sbar(iv_mk(wa.lo, wb.hi), ts, al);
                iv_t sbf = b2_sbar(iv_mk(0.0, wb.hi), ts, al);
                iv_t qrj[6], qfj[6];
                b2_qjet(sbr, ts, sig, al, qrj);
                b2_qjet(sbf, ts, sig, al, qfj);
                iv_t k = iv_div(qrj[3], q1);
                iv_t kp = iv_div(qrj[4], q1);
                iv_t kpp = iv_div(iv_scale(qrj[5], 2.0), q1);
                iv_t kf = iv_div(qfj[3], q1);
                iv_t wf = iv_mk(0.0, wb.hi);
                iv_t ff = iv_add(iv_pt(1.0), iv_add(iv_mul(a1, wf), iv_mul(iv_sq(wf), kf)));
                iv_t xi = iv_mk(ff.lo < 1.0 ? ff.lo : 1.0, ff.hi > 1.0 ? ff.hi : 1.0);
                iv_t us = iv_add(a1, iv_mul(wf, kf));
                iv_t r_sq = iv_sub(iv_scale(kf, 0.5), iv_div(iv_sq(us), iv_scale(iv_mul(xi, iv_sqrt(xi)), 8.0)));
                tot = iv_add(tot, near_zero_N_t2_sub(wa, wb, q1, a1, k, kp, kpp, r_sq));
            }

            /* 2. Monotonic Phi on [0, w_split] */
            iv_t Phi = iv_pt(0.0);
            const int m0 = 200;
            for (int j = 0; j < m0; j++) {
                iv_t wa = iv_div(iv_pt(w_split * j), iv_pt((double)m0));
                iv_t wb = iv_div(iv_pt(w_split * (j + 1)), iv_pt((double)m0));
                iv_t dw = iv_sub(wb, wa);
                iv_t sba = b2_sbar(wa, ts, al);
                iv_t sbb = b2_sbar(wb, ts, al);
                iv_t c = iv_mul(sig, ts);
                iv_t qa = iv_mul(iv_sub(iv_pt(1.0), iv_sq(sba)), iv_sub(iv_pt(1.0), iv_mul(c, iv_sq(sba))));
                iv_t qb = iv_mul(iv_sub(iv_pt(1.0), iv_sq(sbb)), iv_sub(iv_pt(1.0), iv_mul(c, iv_sq(sbb))));
                if (qa.lo < 0.0) qa.lo = 0.0;
                if (qb.lo < 0.0) qb.lo = 0.0;
                Phi = iv_add(Phi, iv_mul(dw, iv_mk(iv_sqrt(qa).lo, iv_sqrt(qb).hi)));
            }

            /* 3. Integrate [w_split, 1.0] */
            iv_t c = iv_mul(sig, ts);
            for (int j = 0; j < n_wnodes - 1; j++) {
                iv_t wa = iv_pt(wnodes[j]), wb = iv_pt(wnodes[j + 1]);
                iv_t dw = iv_sub(wb, wa);
                iv_t sba = b2_sbar(wa, ts, al);
                iv_t sbb = b2_sbar(wb, ts, al);
                iv_t sb_sl = iv_mk(sbb.lo, sba.hi); /* sbar is strictly decreasing in w */
                iv_t qa = iv_mul(iv_sub(iv_pt(1.0), iv_sq(sba)), iv_sub(iv_pt(1.0), iv_mul(c, iv_sq(sba))));
                iv_t qb = iv_mul(iv_sub(iv_pt(1.0), iv_sq(sbb)), iv_sub(iv_pt(1.0), iv_mul(c, iv_sq(sbb))));
                iv_t Phi_end = iv_add(Phi, iv_mul(dw, iv_mk(iv_sqrt(qa).lo, iv_sqrt(qb).hi)));

                iv_t t1 = b2_t1(sb_sl, ts, sig, al);
                iv_t t2 = iv_div(iv_scale(iv_sqrt(qa), 5.0), iv_scale(iv_sq(Phi_end), 36.0));
                double d_ub = t1.hi - t2.lo;
                if (d_ub > 0.0) {
                    tot = iv_add(tot, iv_mul(iv_div(iv_pt(d_ub), IV_PI), dw));
                }
                Phi = Phi_end;
            }
            iv_t Ith_ub = iv_div(iv_scale(iv_pt(Phi.hi), 2.0), IV_PI);
            iv_t prod = iv_mul(Ith_ub, tot);
            if (prod.hi > loc_13) loc_13 = prod.hi;
            if (ts.lo < 0.125 && prod.hi > loc_18) loc_18 = prod.hi;
        }
        #pragma omp critical
        {
            if (loc_13 > w13) w13 = loc_13;
            if (loc_18 > w18) w18 = loc_18;
        }
        fesetround(FE_UPWARD); /* master thread must stay upward after the region */
    }
    *worst_1_3 = w13;
    *worst_1_8 = w18;
}

/* ==============================================================================
 * 4. ANGULAR B1 (t* in [1/3, 1], lambda in [0, 1])
 * ============================================================================== */
static void b1_qtilde_jet(iv_t u, iv_t ts, iv_t lam, iv_t qj[6]) {
    iv_t s0 = iv_sqrt(ts);
    iv_t th0 = iv_tanh_nonneg(u);
    iv_t thj[6];
    thj[0] = th0;
    for (int k = 0; k < 5; k++) {
        iv_t sqk = iv_pt(0.0);
        for (int i = 0; i <= k; i++) sqk = iv_add(sqk, iv_mul(thj[i], thj[k - i]));
        iv_t rhs = (k == 0) ? iv_sub(iv_pt(1.0), sqk) : iv_neg(sqk);
        thj[k + 1] = iv_div(rhs, iv_pt((double)(k + 1)));
    }
    iv_t denj[6], invd[6], invd2[6], fA[6], numA[6], Aj[6], omth2[6], rB[6], Bj[6];
    iv_t opt = iv_add(iv_pt(1.0), ts);
    iv_t oml = iv_sub(iv_pt(1.0), lam);
    for (int k = 0; k < 6; k++) {
        denj[k] = (k == 0) ? iv_sub(iv_pt(1.0), iv_mul(s0, thj[0])) : iv_neg(iv_mul(s0, thj[k]));
    }
    invd[0] = iv_div(iv_pt(1.0), denj[0]);
    for (int k = 1; k < 6; k++) {
        iv_t s = iv_pt(0.0);
        for (int i = 1; i <= k; i++) s = iv_add(s, iv_mul(denj[i], invd[k - i]));
        invd[k] = iv_neg(iv_mul(invd[0], s));
    }
    for (int k = 0; k < 6; k++) {
        invd2[k] = iv_pt(0.0);
        for (int i = 0; i <= k; i++) invd2[k] = iv_add(invd2[k], iv_mul(invd[i], invd[k - i]));
        fA[k] = (k == 0) ? iv_sub(iv_scale(s0, 2.0), iv_mul(opt, thj[0])) : iv_neg(iv_mul(opt, thj[k]));
        iv_t th2k = iv_pt(0.0);
        for (int i = 0; i <= k; i++) th2k = iv_add(th2k, iv_mul(thj[i], thj[k - i]));
        omth2[k] = (k == 0) ? iv_sub(iv_pt(1.0), th2k) : iv_neg(th2k);
    }
    for (int k = 0; k < 6; k++) {
        numA[k] = iv_pt(0.0);
        for (int i = 0; i <= k; i++) numA[k] = iv_add(numA[k], iv_mul(thj[i], fA[k - i]));
    }
    for (int k = 0; k < 6; k++) {
        Aj[k] = iv_pt(0.0);
        rB[k] = iv_pt(0.0);
        for (int i = 0; i <= k; i++) {
            Aj[k] = iv_add(Aj[k], iv_mul(numA[i], invd2[k - i]));
            rB[k] = iv_add(rB[k], iv_mul(omth2[i], invd2[k - i]));
        }
        Bj[k] = (k == 0) ? iv_add(lam, iv_mul(oml, rB[0])) : iv_mul(oml, rB[k]);
    }
    for (int k = 0; k < 6; k++) {
        qj[k] = iv_pt(0.0);
        for (int i = 0; i <= k; i++) qj[k] = iv_add(qj[k], iv_mul(Aj[i], Bj[k - i]));
    }
}

static inline iv_t b1_qhat_from_s(iv_t s, iv_t ts, iv_t lam) {
    iv_t s2 = iv_sq(s);
    iv_t omts = iv_sub(iv_pt(1.0), ts);
    iv_t A = iv_div(iv_sub(ts, s2), omts);
    iv_t B = iv_add(lam, iv_mul(iv_sub(iv_pt(1.0), lam), iv_div(iv_sub(iv_pt(1.0), s2), omts)));
    iv_t q = iv_mul(A, B);
    if (q.lo < 0.0) q.lo = 0.0;
    return q;
}

static void b1_qhat_jet2_from_s(iv_t s, iv_t ts, iv_t lam, iv_t xs, iv_t *q_out, iv_t *qp_out, iv_t *qpp_out) {
    iv_t s2 = iv_sq(s);
    iv_t oms2 = iv_sub(iv_pt(1.0), s2);
    iv_t sp = iv_neg(iv_mul(xs, oms2));
    iv_t spp = iv_scale(iv_mul(xs, iv_mul(s, sp)), 2.0);
    iv_t omts = iv_sub(iv_pt(1.0), ts);
    iv_t inv_omts = iv_div(iv_pt(1.0), omts);
    iv_t A = iv_mul(iv_sub(ts, s2), inv_omts);
    iv_t t_p = iv_scale(iv_mul(s, sp), 2.0);
    iv_t t_pp = iv_scale(iv_add(iv_sq(sp), iv_mul(s, spp)), 2.0);
    iv_t Ap = iv_mul(iv_neg(t_p), inv_omts);
    iv_t App = iv_mul(iv_neg(t_pp), inv_omts);
    iv_t oml = iv_sub(iv_pt(1.0), lam);
    iv_t B = iv_add(lam, iv_mul(oml, iv_mul(oms2, inv_omts)));
    iv_t Bp = iv_mul(oml, Ap);
    iv_t Bpp = iv_mul(oml, App);
    *q_out = iv_mul(A, B);
    *qp_out = iv_add(iv_mul(Ap, B), iv_mul(A, Bp));
    *qpp_out = iv_add(iv_mul(App, B), iv_add(iv_scale(iv_mul(Ap, Bp), 2.0), iv_mul(A, Bpp)));
}

static inline iv_t b1_qtilde_val(iv_t u, iv_t ts, iv_t lam) {
    iv_t s0 = iv_sqrt(ts);
    iv_t th = iv_tanh_nonneg(u);
    iv_t den = iv_sub(iv_pt(1.0), iv_mul(s0, th));
    iv_t invd2 = iv_div(iv_pt(1.0), iv_sq(den));
    iv_t A = iv_mul(iv_mul(th, iv_sub(iv_scale(s0, 2.0), iv_mul(iv_add(iv_pt(1.0), ts), th))), invd2);
    iv_t B = iv_add(lam, iv_mul(iv_sub(iv_pt(1.0), lam), iv_mul(iv_sub(iv_pt(1.0), iv_sq(th)), invd2)));
    iv_t q = iv_mul(A, B);
    if (q.lo < 0.0) q.lo = 0.0;
    return q;
}

static void certify_angular_B1_osc(int Nt_4a, int Nt_4b, int Nt_4c, int Nl, double *worst_1_3, double *worst_1_8) {
    fesetround(FE_UPWARD); /* every certify_* runs ALL its arithmetic (also outside OpenMP regions) upward */
    double w13 = 0.0, w18 = 0.0;

    /* Region 4a: t* in [1/8, 0.50], sigma in [0, 1] using exact factored B2 representation:
     *   q_u(u) = ts * qbar(u / x_*)  =>  m * eps_osc = (sqrt((1 - ts)*(1 - sig)) / (ts * al)) * tot_B2! */
    const double w_split = 0.12;
    double wnodes[16384];
    int n_wnodes = 0;
    wnodes[n_wnodes++] = w_split;
    {
        double cur = w_split;
        while (cur < 1.0) {
            double h = cur * 0.0005;
            if (h < 5e-5) h = 5e-5;
            if (h > 0.0014) h = 0.0014;
            double nxt = cur + h;
            if (nxt > 1.0) nxt = 1.0;
            wnodes[n_wnodes++] = nxt;
            cur = nxt;
        }
    }

    #pragma omp parallel
    {
        fesetround(FE_UPWARD);
        double loc_13 = 0.0, loc_18 = 0.0;
        #pragma omp for schedule(dynamic, 1)
        for (int idx = 0; idx < Nt_4a * Nl; idx++) {
            int it = idx / Nl;
            int is = idx % Nl;
            double t0_lo = dn_add(0.125, dn_mul(dn_sub(0.50, 0.125), dn_div((double)it, (double)Nt_4a)));
            double t0_hi = 0.125 + (0.50 - 0.125) * ((double)(it + 1) / (double)Nt_4a);
            if (it == 0) t0_lo = 0.125;
            if (it == Nt_4a - 1) t0_hi = 0.50;
            iv_t ts = iv_mk(t0_lo, t0_hi);
            iv_t sig = iv_mk(dn_div((double)is, (double)Nl), (double)(is + 1) / (double)Nl);
            iv_t al = alpha_ts(ts);
            iv_t pref = iv_div(iv_sqrt(iv_mul(iv_sub(iv_pt(1.0), iv_pt(ts.lo)), iv_sub(iv_pt(1.0), iv_pt(sig.lo)))),
                               iv_mul(iv_pt(ts.lo), iv_pt(al.lo)));

            iv_t q0j[6];
            b2_qjet(iv_pt(1.0), ts, sig, al, q0j);
            iv_t q1 = q0j[1];
            iv_t a1 = iv_div(q0j[2], q1);

            iv_t tot = iv_pt(0.0);
            const int n0 = 16;
            for (int j = 0; j < n0; j++) {
                iv_t wa = iv_div(iv_pt(w_split * j), iv_pt((double)n0));
                iv_t wb = iv_div(iv_pt(w_split * (j + 1)), iv_pt((double)n0));
                iv_t sbr = b2_sbar(iv_mk(wa.lo, wb.hi), ts, al);
                iv_t sbf = b2_sbar(iv_mk(0.0, wb.hi), ts, al);
                iv_t qrj[6], qfj[6];
                b2_qjet(sbr, ts, sig, al, qrj);
                b2_qjet(sbf, ts, sig, al, qfj);
                iv_t k = iv_div(qrj[3], q1);
                iv_t kp = iv_div(qrj[4], q1);
                iv_t kpp = iv_div(iv_scale(qrj[5], 2.0), q1);
                iv_t kf = iv_div(qfj[3], q1);
                iv_t wf = iv_mk(0.0, wb.hi);
                iv_t ff = iv_add(iv_pt(1.0), iv_add(iv_mul(a1, wf), iv_mul(iv_sq(wf), kf)));
                iv_t xi = iv_mk(ff.lo < 1.0 ? ff.lo : 1.0, ff.hi > 1.0 ? ff.hi : 1.0);
                iv_t us = iv_add(a1, iv_mul(wf, kf));
                iv_t r_sq = iv_sub(iv_scale(kf, 0.5), iv_div(iv_sq(us), iv_scale(iv_mul(xi, iv_sqrt(xi)), 8.0)));
                tot = iv_add(tot, near_zero_N_t2_sub(wa, wb, q1, a1, k, kp, kpp, r_sq));
            }

            iv_t Phi = iv_pt(0.0);
            const int m0 = 200;
            iv_t c = iv_mul(sig, ts);
            for (int j = 0; j < m0; j++) {
                iv_t wa = iv_div(iv_pt(w_split * j), iv_pt((double)m0));
                iv_t wb = iv_div(iv_pt(w_split * (j + 1)), iv_pt((double)m0));
                iv_t dw = iv_sub(wb, wa);
                iv_t sba = b2_sbar(wa, ts, al);
                iv_t sbb = b2_sbar(wb, ts, al);
                iv_t qa = iv_mul(iv_sub(iv_pt(1.0), iv_sq(sba)), iv_sub(iv_pt(1.0), iv_mul(c, iv_sq(sba))));
                iv_t qb = iv_mul(iv_sub(iv_pt(1.0), iv_sq(sbb)), iv_sub(iv_pt(1.0), iv_mul(c, iv_sq(sbb))));
                if (qa.lo < 0.0) qa.lo = 0.0;
                if (qb.lo < 0.0) qb.lo = 0.0;
                Phi = iv_add(Phi, iv_mul(dw, iv_mk(iv_sqrt(qa).lo, iv_sqrt(qb).hi)));
            }

            for (int j = 0; j < n_wnodes - 1; j++) {
                iv_t wa = iv_pt(wnodes[j]), wb = iv_pt(wnodes[j + 1]);
                iv_t dw = iv_sub(wb, wa);
                iv_t sba = b2_sbar(wa, ts, al);
                iv_t sbb = b2_sbar(wb, ts, al);
                iv_t sb_sl = iv_mk(sbb.lo, sba.hi);
                iv_t qa = iv_mul(iv_sub(iv_pt(1.0), iv_sq(sba)), iv_sub(iv_pt(1.0), iv_mul(c, iv_sq(sba))));
                iv_t qb = iv_mul(iv_sub(iv_pt(1.0), iv_sq(sbb)), iv_sub(iv_pt(1.0), iv_mul(c, iv_sq(sbb))));
                iv_t Phi_end = iv_add(Phi, iv_mul(dw, iv_mk(iv_sqrt(qa).lo, iv_sqrt(qb).hi)));

                iv_t t1 = b2_t1(sb_sl, ts, sig, al);
                iv_t t2 = iv_div(iv_scale(iv_sqrt(qa), 5.0), iv_scale(iv_sq(Phi_end), 36.0));
                double d_ub = t1.hi - t2.lo;
                if (d_ub > 0.0) {
                    tot = iv_add(tot, iv_mul(iv_div(iv_pt(d_ub), IV_PI), dw));
                }
                Phi = Phi_end;
            }
            iv_t val = iv_mul(pref, tot);
            if (val.hi > loc_18) loc_18 = val.hi;
            if (ts.hi > dn_div(1.0, 3.0) && val.hi > loc_13) loc_13 = val.hi;
        }
        #pragma omp critical
        {
            if (loc_18 > w18) w18 = loc_18;
            if (loc_13 > w13) w13 = loc_13;
        }
        fesetround(FE_UPWARD); /* master thread must stay upward after the region */
    }

    /* Region 4b: t* in [0.50, 0.96], lambda in [0, 1], normalized w in [0, 1] with u = x_*(t*)*w */
    const double w_split_b = 0.08;
    double wnodes_b[16384];
    int n_wnodes_b = 0;
    wnodes_b[n_wnodes_b++] = w_split_b;
    {
        double cur = w_split_b;
        while (cur < 1.0) {
            double h = cur * 0.0005;
            if (h < 5e-5) h = 5e-5;
            if (h > 0.0014) h = 0.0014;
            double nxt = cur + h;
            if (nxt > 1.0) nxt = 1.0;
            wnodes_b[n_wnodes_b++] = nxt;
            cur = nxt;
        }
    }

    #pragma omp parallel
    {
        fesetround(FE_UPWARD);
        double loc_worst = 0.0;
        #pragma omp for schedule(dynamic, 1)
        for (int idx = 0; idx < Nt_4b * Nl; idx++) {
            int it = idx / Nl;
            int il = idx % Nl;
            double t0_lo = dn_add(0.50, dn_mul(dn_sub(0.96, 0.50), dn_div((double)it, (double)Nt_4b)));
            double t0_hi = 0.50 + (0.96 - 0.50) * ((double)(it + 1) / (double)Nt_4b);
            if (it == 0) t0_lo = 0.50;
            if (it == Nt_4b - 1) t0_hi = 0.96;
            iv_t ts = iv_mk(t0_lo, t0_hi);
            iv_t lam = iv_mk(dn_div((double)il, (double)Nl), (double)(il + 1) / (double)Nl);
            iv_t pref = iv_sqrt(iv_pt(lam.hi));
            iv_t xs = iv_atanh_nonneg(iv_sqrt(ts));
            iv_t xs2 = iv_sq(xs), xs3 = iv_mul(xs2, xs), xs4 = iv_sq(xs2);

            iv_t q0j[6];
            b1_qtilde_jet(iv_pt(0.0), ts, lam, q0j);
            iv_t q1 = iv_mul(xs, q0j[1]);
            iv_t a1 = iv_div(iv_mul(xs, q0j[2]), q0j[1]);

            iv_t tot = iv_pt(0.0);
            const int n0 = 16;
            for (int j = 0; j < n0; j++) {
                iv_t wa = iv_div(iv_pt(w_split_b * j), iv_pt((double)n0));
                iv_t wb = iv_div(iv_pt(w_split_b * (j + 1)), iv_pt((double)n0));
                iv_t qrj[6], qfj[6];
                b1_qtilde_jet(iv_mul(xs, iv_mk(wa.lo, wb.hi)), ts, lam, qrj);
                b1_qtilde_jet(iv_mul(xs, iv_mk(0.0, wb.hi)), ts, lam, qfj);
                iv_t k = iv_div(iv_mul(xs2, qrj[3]), q0j[1]);
                iv_t kp = iv_div(iv_mul(xs3, qrj[4]), q0j[1]);
                iv_t kpp = iv_div(iv_scale(iv_mul(xs4, qrj[5]), 2.0), q0j[1]);
                iv_t kf = iv_div(iv_mul(xs2, qfj[3]), q0j[1]);
                iv_t wf = iv_mk(0.0, wb.hi);
                iv_t ff = iv_add(iv_pt(1.0), iv_add(iv_mul(a1, wf), iv_mul(iv_sq(wf), kf)));
                iv_t xi = iv_mk(ff.lo < 1.0 ? ff.lo : 1.0, ff.hi > 1.0 ? ff.hi : 1.0);
                iv_t us = iv_add(a1, iv_mul(wf, kf));
                iv_t r_sq = iv_sub(iv_scale(kf, 0.5), iv_div(iv_sq(us), iv_scale(iv_mul(xi, iv_sqrt(xi)), 8.0)));
                tot = iv_add(tot, near_zero_N_t2_sub(wa, wb, q1, a1, k, kp, kpp, r_sq));
            }

            iv_t Phi = iv_pt(0.0);
            const int m0 = 200;
            for (int j = 0; j < m0; j++) {
                iv_t wa = iv_div(iv_pt(w_split_b * j), iv_pt((double)m0));
                iv_t wb = iv_div(iv_pt(w_split_b * (j + 1)), iv_pt((double)m0));
                iv_t dw = iv_sub(wb, wa);
                iv_t qa = b1_qtilde_val(iv_mul(xs, wa), ts, lam);
                iv_t qb = b1_qtilde_val(iv_mul(xs, wb), ts, lam);
                Phi = iv_add(Phi, iv_mul(dw, iv_mk(iv_sqrt(qa).lo, iv_sqrt(qb).hi)));
            }

            for (int j = 0; j < n_wnodes_b - 1; j++) {
                iv_t wa = iv_pt(wnodes_b[j]), wb = iv_pt(wnodes_b[j + 1]);
                iv_t dw = iv_sub(wb, wa);
                iv_t qa, qb, q, qp, qpp;
                if (wa.lo < 0.50) {
                    qa = b1_qtilde_val(iv_mul(xs, wa), ts, lam);
                    qb = b1_qtilde_val(iv_mul(xs, wb), ts, lam);
                    iv_t qj[6];
                    b1_qtilde_jet(iv_mul(xs, iv_mk(wa.lo, wb.hi)), ts, lam, qj);
                    q = qj[0]; qp = iv_mul(xs, qj[1]); qpp = iv_scale(iv_mul(xs2, qj[2]), 2.0);
                } else {
                    iv_t sa = iv_tanh_nonneg(iv_mul(xs, iv_sub(iv_pt(1.0), wa)));
                    iv_t sb = iv_tanh_nonneg(iv_mul(xs, iv_sub(iv_pt(1.0), wb)));
                    iv_t s_sl = iv_mk(sb.lo, sa.hi);
                    qa = b1_qhat_from_s(sa, ts, lam);
                    qb = b1_qhat_from_s(sb, ts, lam);
                    b1_qhat_jet2_from_s(s_sl, ts, lam, xs, &q, &qp, &qpp);
                }
                iv_t Phi_end = iv_add(Phi, iv_mul(dw, iv_mk(iv_sqrt(qa).lo, iv_sqrt(qb).hi)));
                iv_t t1 = iv_div(iv_sub(iv_scale(iv_sq(qp), 5.0), iv_scale(iv_mul(q, qpp), 4.0)),
                                 iv_scale(iv_mul(iv_sq(q), iv_sqrt(q)), 16.0));
                iv_t t2 = iv_div(iv_scale(iv_sqrt(qa), 5.0), iv_scale(iv_sq(Phi_end), 36.0));
                double d_ub = t1.hi - t2.lo;
                if (d_ub > 0.0) {
                    tot = iv_add(tot, iv_mul(iv_div(iv_pt(d_ub), IV_PI), dw));
                }
                Phi = Phi_end;
            }
            iv_t val = iv_mul(pref, iv_div(tot, iv_pt(xs.lo)));
            if (val.hi > loc_worst) loc_worst = val.hi;
        }
        #pragma omp critical
        {
            if (loc_worst > w18) w18 = loc_worst;
            if (loc_worst > w13) w13 = loc_worst;
        }
        fesetround(FE_UPWARD); /* master thread must stay upward after the region */
    }

    /* Region 4c: t* in [0.96, 1.00], direct u in [0, 2.00] (since x_*(0.96) = 2.292 > 2.00)
     * + exact positive-factor antiderivative tail */
    const double u_split = 0.14;
    const double u_end = 2.00;
    double unodes[16384];
    int n_unodes = 0;
    unodes[n_unodes++] = u_split;
    {
        double cur = u_split;
        while (cur < u_end) {
            double h = cur * 0.0005;
            if (h < 5e-5) h = 5e-5;
            if (h > 0.0018) h = 0.0018;
            double nxt = cur + h;
            if (nxt > u_end) nxt = u_end;
            unodes[n_unodes++] = nxt;
            cur = nxt;
        }
    }

    #pragma omp parallel
    {
        fesetround(FE_UPWARD);
        double loc_worst = 0.0;
        #pragma omp for schedule(dynamic, 1)
        for (int idx = 0; idx < Nt_4c * Nl; idx++) {
            int it = idx / Nl;
            int il = idx % Nl;
            double t0_lo = dn_add(0.96, dn_mul(0.04, dn_div((double)it, (double)Nt_4c)));
            double t0_hi = 0.96 + 0.04 * ((double)(it + 1) / (double)Nt_4c);
            if (it == 0) t0_lo = 0.96;
            if (it == Nt_4c - 1) t0_hi = 1.0;
            iv_t ts = iv_mk(t0_lo, t0_hi);
            iv_t lam = iv_mk(dn_div((double)il, (double)Nl), (double)(il + 1) / (double)Nl);
            iv_t pref = iv_sqrt(iv_pt(lam.hi));

            iv_t q0j[6];
            b1_qtilde_jet(iv_pt(0.0), ts, lam, q0j);
            iv_t q1 = q0j[1];
            iv_t a1 = iv_div(q0j[2], q1);

            iv_t tot = iv_pt(0.0);
            const int n0 = 20;
            for (int j = 0; j < n0; j++) {
                iv_t ua = iv_div(iv_pt(u_split * j), iv_pt((double)n0));
                iv_t ub = iv_div(iv_pt(u_split * (j + 1)), iv_pt((double)n0));
                iv_t qrj[6], qfj[6];
                b1_qtilde_jet(iv_mk(ua.lo, ub.hi), ts, lam, qrj);
                b1_qtilde_jet(iv_mk(0.0, ub.hi), ts, lam, qfj);
                iv_t k = iv_div(qrj[3], q1);
                iv_t kp = iv_div(qrj[4], q1);
                iv_t kpp = iv_div(iv_scale(qrj[5], 2.0), q1);
                iv_t kf = iv_div(qfj[3], q1);
                iv_t uf = iv_mk(0.0, ub.hi);
                iv_t ff = iv_add(iv_pt(1.0), iv_add(iv_mul(a1, uf), iv_mul(iv_sq(uf), kf)));
                iv_t xi = iv_mk(ff.lo < 1.0 ? ff.lo : 1.0, ff.hi > 1.0 ? ff.hi : 1.0);
                iv_t us = iv_add(a1, iv_mul(uf, kf));
                iv_t r_sq = iv_sub(iv_scale(kf, 0.5), iv_div(iv_sq(us), iv_scale(iv_mul(xi, iv_sqrt(xi)), 8.0)));
                tot = iv_add(tot, near_zero_N_t2_sub(ua, ub, q1, a1, k, kp, kpp, r_sq));
            }

            iv_t Phi = iv_pt(0.0);
            const int m0 = 200;
            for (int j = 0; j < m0; j++) {
                iv_t ua = iv_div(iv_pt(u_split * j), iv_pt((double)m0));
                iv_t ub = iv_div(iv_pt(u_split * (j + 1)), iv_pt((double)m0));
                iv_t du = iv_sub(ub, ua);
                iv_t qa = b1_qtilde_val(ua, ts, lam);
                iv_t qb = b1_qtilde_val(ub, ts, lam);
                Phi = iv_add(Phi, iv_mul(du, iv_mk(iv_sqrt(qa).lo, iv_sqrt(qb).hi)));
            }

            for (int j = 0; j < n_unodes - 1; j++) {
                iv_t ua = iv_pt(unodes[j]), ub = iv_pt(unodes[j + 1]);
                iv_t du = iv_sub(ub, ua);
                iv_t qa = b1_qtilde_val(ua, ts, lam);
                iv_t qb = b1_qtilde_val(ub, ts, lam);
                iv_t Phi_end = iv_add(Phi, iv_mul(du, iv_mk(iv_sqrt(qa).lo, iv_sqrt(qb).hi)));

                iv_t qj[6];
                b1_qtilde_jet(iv_mk(ua.lo, ub.hi), ts, lam, qj);
                iv_t q = qj[0], qp = qj[1], qpp = iv_scale(qj[2], 2.0);
                iv_t t1 = iv_div(iv_sub(iv_scale(iv_sq(qp), 5.0), iv_scale(iv_mul(q, qpp), 4.0)),
                                 iv_scale(iv_mul(iv_sq(q), iv_sqrt(q)), 16.0));
                iv_t t2 = iv_div(iv_scale(iv_sqrt(qa), 5.0), iv_scale(iv_sq(Phi_end), 36.0));
                double d_ub = t1.hi - t2.lo;
                if (d_ub > 0.0) {
                    tot = iv_add(tot, iv_mul(iv_div(iv_pt(d_ub), IV_PI), du));
                }
                Phi = Phi_end;
            }

            /* Exact positive-factor antiderivative tail at u_end = 2.00:
             * A'(u) = 2*s*(1 - th^2)/(1 - s0*th)^2, s = (s0 - th)/(1 - s0*th) > 0,
             * qtilde'(u) = A'(u) * (B(u) + (1 - lam)*A(u)) > 0 (ZERO subtraction!).
             * The tail bounds int t1 on [u_end, w*]; since t1 >= 0 there (proved in
             * polya_3d_prolate_region4c_tail_proof.py: 5 q'^2 - 4 q q'' >= 0 and q > 0 on
             * [u_end, w*]), (t1 - t2)_+ <= t1, so the tail also bounds int (t1 - t2)_+. */
            iv_t s0 = iv_sqrt(ts);
            iv_t th = iv_tanh_nonneg(iv_pt(u_end));
            iv_t den = iv_sub(iv_pt(1.0), iv_mul(s0, th));
            iv_t invd2 = iv_div(iv_pt(1.0), iv_sq(den));
            iv_t s_val = iv_div(iv_sub(s0, th), den);
            iv_t A_val = iv_mul(iv_mul(th, iv_sub(iv_scale(s0, 2.0), iv_mul(iv_add(iv_pt(1.0), ts), th))), invd2);
            iv_t B_val = iv_add(lam, iv_mul(iv_sub(iv_pt(1.0), lam), iv_mul(iv_sub(iv_pt(1.0), iv_sq(th)), invd2)));
            iv_t Ap_val = iv_mul(iv_scale(s_val, 2.0), iv_mul(iv_sub(iv_pt(1.0), iv_sq(th)), invd2));
            iv_t qp_val = iv_mul(Ap_val, iv_add(B_val, iv_mul(iv_sub(iv_pt(1.0), lam), A_val)));
            iv_t q_val = iv_mul(A_val, B_val);
            if (qp_val.lo <= 0.0 || q_val.lo <= 0.0) {
                fprintf(stderr, "FATAL: Region 4c tail non-positive\n");
                exit(2);
            }
            iv_t tail = iv_div(iv_pt(qp_val.hi), iv_mul(iv_scale(IV_PI, 4.0), iv_mul(iv_pt(q_val.lo), iv_sqrt(iv_pt(q_val.lo)))));
            iv_t val = iv_mul(pref, iv_add(tot, tail));
            if (val.hi > loc_worst) loc_worst = val.hi;
        }
        #pragma omp critical
        {
            if (loc_worst > w18) w18 = loc_worst;
            if (loc_worst > w13) w13 = loc_worst;
        }
        fesetround(FE_UPWARD); /* master thread must stay upward after the region */
    }

    *worst_1_3 = w13;
    *worst_1_8 = w18;
}

int main(int argc, char **argv) {
    int selftest = (argc > 1 && strcmp(argv[1], "--selftest") == 0);
    int Nb = selftest ? 16 : 384;
    int Ng = selftest ? 16 : 256;
    int Nt_b2 = selftest ? 16 : 512;
    int Ns_b2 = selftest ? 16 : 256;
    int Nt_4a = selftest ? 16 : 384;
    int Nt_4b = selftest ? 16 : 384;
    int Nt_4c = selftest ? 16 : 384;
    int Nl_b1 = selftest ? 16 : 256;

    double bes_tot = 0, bes_in = 0, bes_tail = 0;
    double rad_tot = 0, rad_in = 0, rad_tail = 0;
    double b2_13 = 0, b2_18 = 0, b1_13 = 0, b1_18 = 0;

    certify_bessel_osc(&bes_tot, &bes_in, &bes_tail);
    certify_radial_prolate_osc(Nb, Ng, &rad_tot, &rad_in, &rad_tail);
    certify_angular_B2_osc(Nt_b2, Ns_b2, &b2_13, &b2_18);
    certify_angular_B1_osc(Nt_4a, Nt_4b, Nt_4c, Nl_b1, &b1_13, &b1_18);
    fesetround(FE_TONEAREST); /* only for decimal printing; all certification arithmetic is done */

    if (selftest) {
        printf("SELFTEST %.17g %.17g %.17g %.17g %.17g %.17g\n", bes_tot, rad_tot, b2_13, b2_18, b1_13, b1_18);
        return 0;
    }

    printf("=== PILLAR 1B: C99 DIRECTED-ROUNDING AIRY-PRUFER OSCILLATORY PERTURBATION CERTIFIER ===\n");
    printf("  1. Bessel J_nu:              C_osc_bessel  <= %.10f / nu   (inner=%.8f, tail=%.8f)\n", bes_tot, bes_in, bes_tail);
    printf("  2. Radial Prolate (%dx%d):    C_osc_rad     <= %.10f / m    (inner=%.8f, tail=%.8f)\n", Nb, Ng, rad_tot, rad_in, rad_tail);
    printf("  3. Angular B2 (t*<=1/3):     C_osc_B2_1_3  <= %.10f / I_th\n", b2_13);
    printf("     Angular B2 (t*<=1/8):     C_osc_B2_1_8  <= %.10f / I_th\n", b2_18);
    printf("  4. Angular B1 (t*>=1/3):     C_osc_B1_1_3  <= %.10f / m\n", b1_13);
    printf("     Angular B1 (t*>=1/8):     C_osc_B1_1_8  <= %.10f / m\n", b1_18);

    const char *out_path = (argc > 1) ? argv[1] : "results/polya_4d_prop34_osc_cert.json";
    FILE *fp = fopen(out_path, "w");
    if (!fp) {
        fprintf(stderr, "Cannot open %s for writing\n", out_path);
        return 1;
    }
    fprintf(fp, "{\n");
    fprintf(fp, "  \"certificate\": \"polya_4d_prop34_osc_cert\",\n");
    fprintf(fp, "  \"status\": \"CERTIFIED\",\n");
    fprintf(fp, "  \"method\": \"C99 IEEE-754 FE_UPWARD pure +,-,*,/,sqrt interval arithmetic (zero libm transcendentals, FMA=0, -O2==-O0)\",\n");
    fprintf(fp, "  \"grid\": {\"rad\": [%d, %d], \"B2\": [%d, %d], \"B1_4a\": [%d, %d], \"B1_4b\": [%d, %d], \"B1_4c\": [%d, %d]},\n",
            Nb, Ng, Nt_b2, Ns_b2, Nt_4a, Nl_b1, Nt_4b, Nl_b1, Nt_4c, Nl_b1);
    fprintf(fp, "  \"bessel_osc\": {\n");
    fprintf(fp, "    \"C_osc_bessel_ub\": %.17g,\n", bes_tot);
    fprintf(fp, "    \"C_osc_bessel_ub_str\": \"%.17g\",\n", nextafter(bes_tot, INFINITY));
    fprintf(fp, "    \"inner_ub\": %.17g,\n", bes_in);
    fprintf(fp, "    \"tail_ub\": %.17g\n", bes_tail);
    fprintf(fp, "  },\n");
    fprintf(fp, "  \"radial_prolate_osc\": {\n");
    fprintf(fp, "    \"C_osc_rad_ub\": %.17g,\n", rad_tot);
    fprintf(fp, "    \"C_osc_rad_ub_str\": \"%.17g\",\n", nextafter(rad_tot, INFINITY));
    fprintf(fp, "    \"inner_ub\": %.17g,\n", rad_in);
    fprintf(fp, "    \"tail_ub\": %.17g\n", rad_tail);
    fprintf(fp, "  },\n");
    fprintf(fp, "  \"angular_B2_osc_half\": {\n");
    fprintf(fp, "    \"C_osc_B2_ub\": %.17g,\n", b2_13);
    fprintf(fp, "    \"C_osc_B2_ub_str\": \"%.17g\",\n", nextafter(b2_13, INFINITY));
    fprintf(fp, "    \"C_osc_B2_1_8_ub\": %.17g,\n", b2_18);
    fprintf(fp, "    \"C_osc_B2_1_8_ub_str\": \"%.17g\"\n", nextafter(b2_18, INFINITY));
    fprintf(fp, "  },\n");
    fprintf(fp, "  \"angular_B1_osc_half\": {\n");
    fprintf(fp, "    \"C_osc_B1_ub\": %.17g,\n", b1_13);
    fprintf(fp, "    \"C_osc_B1_ub_str\": \"%.17g\",\n", nextafter(b1_13, INFINITY));
    fprintf(fp, "    \"C_osc_B1_1_8_ub\": %.17g,\n", b1_18);
    fprintf(fp, "    \"C_osc_B1_1_8_ub_str\": \"%.17g\"\n", nextafter(b1_18, INFINITY));
    fprintf(fp, "  }\n");
    fprintf(fp, "}\n");
    fclose(fp);
    printf("\nSaved certified JSON to %s\n", out_path);
    return 0;
}
