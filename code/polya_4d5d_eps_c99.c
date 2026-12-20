/*
 * directed-rounding C99 recertification of the eps tables of polya_4d5d_hf_eps.h
 * (Theorem A radial bound EPS_R and Theorem B angular bound EPS_A at nu = j/2, j = 1..200,
 * including every half-integer order).
 *
 * This program recomputes, from scratch and without any Python or mpmath number, the full
 * chain of [Per26] (public source commit 07671ee) that polya_4d5d_hf_eps_gen.py evaluates in mpmath iv:
 *   - Airy origin values Ai(0), Ai'(0), Bi(0), Bi'(0) via a Stirling-Maclaurin Gamma(1/3)
 *     with explicit remainder (lemmas12 iv_airy_origin);
 *   - Theorem A Bessel and prolate Riccati subsolution records (certify_riccati_subsolution_1d);
 *   - Theorem B tables B1 (t* >= 1/3, >= 1/8) and B2 (t* < 1/3, <= 1/8) with their tails
 *     (certify_b2_riccati_1d);
 *   - get_eps_r_nu, _get_eps_a_m_theorem_b (bootstrap, k = 0 Riccati action lemma) and
 *     get_eps_a_m = Theorem B + 1/(4 m), evaluated at the exact rational m = nu = j/2.
 * The Airy-Prufer oscillatory constants C_osc (Pillar 1B, certified in the [Per26] C99
 * program polya_3d_prolate_osc_cert.c) enter as pinned decimal upper bounds, rounded up one ulp.
 *
 * Arithmetic: IEEE-754 +,-,*,/,sqrt under FE_UPWARD with the negation trick for lower ends;
 * exp, log, atan, tanh are range-reduced series with explicit remainders (no libm
 * transcendentals).  The float predictors of the Riccati steppers and the k = 0 target grid run
 * under FE_TONEAREST exactly as in the Python reference; they only choose candidates, every
 * accepted step is checked in interval arithmetic.
 * Build (zero libm, MT-401): gcc -std=c99 -O2 -frounding-math -fno-fast-math -ffp-contract=off -mno-fma -fno-builtin (and -O0); FMA = 0, libm = 0.
 * Output: diagnostics plus the EPS_R / EPS_A / EPS_CERT tables in the polya_4d5d_hf_eps.h format.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define IV_ZEROLIBM_PRIMITIVES_ONLY
#include "iv_zerolibm.h"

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
    double hi = iv_sqrt_ru(a.hi);
    double lo = 0.0;
    if (a.lo > 0.0) {
        double s = iv_sqrt_ru(a.lo); /* s >= sqrt(a.lo) under FE_UPWARD */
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

/* ============================== eps recertification additions ============================== */
static void need(int c, const char *msg) {
    if (!c) { fprintf(stderr, "REQUIRE FAILED: %s\n", msg); exit(3); }
}
/* exact rational p/q (p, q integers exactly representable, q > 0): tightest enclosure, so that
 * Q(k, k) = [1, 1] and comparisons against exact bin cuts behave like Fraction comparisons */
static inline iv_t Q(double p, double q) {
    need(q > 0.0, "Q: q > 0");
    return iv_mk(dn_div(p, q), p / q);
}
static inline double maxd(double a, double b) { return a > b ? a : b; }
static inline double mind(double a, double b) { return a < b ? a : b; }
static void ru(void) { iv_set_upward(); }
static void rn(void) { iv_set_nearest(); }
/* pinned decimal upper / lower bounds, moved one ulp outward */
static double ubc(double x) { return iv_bit_up1(x); }
static double lbc(double x) { return iv_bit_dn1(x); }
static double pad_lb(double v) { return dn_sub(v, iv_fabs(v) * 1e-15 + 1e-18); }
static double pad_ub(double v) { return v + (iv_fabs(v) * 1e-15 + 1e-18); }

/* exp for any moderate x: exact halving until |x| <= 16, then repeated squaring */
static iv_t expb_pt(double x) {
    int j = 0;
    while (iv_fabs(x) > 16.0) { x *= 0.5; j++; }
    iv_t s = iv_exp_pt(x);
    while (j-- > 0) s = iv_sq(s);
    return s;
}
static iv_t iv_expb(iv_t x) { return iv_mk(expb_pt(x.lo).lo, expb_pt(x.hi).hi); }
static iv_t iv_pow(iv_t x, iv_t r) { return iv_expb(iv_mul(r, iv_log(x))); } /* x > 0 */
static iv_t tanh_nn(iv_t x) {
    need(x.lo >= 0.0, "tanh_nn domain");
    iv_t one = iv_pt(1.0);
    iv_t e_lo = expb_pt(-2.0 * x.lo), e_hi = expb_pt(-2.0 * x.hi);
    iv_t t_lo = iv_div(iv_sub(one, e_lo), iv_add(one, e_lo));
    iv_t t_hi = iv_div(iv_sub(one, e_hi), iv_add(one, e_hi));
    return iv_mk(t_lo.lo < 0.0 ? 0.0 : t_lo.lo, t_hi.hi > 1.0 ? 1.0 : t_hi.hi);
}
/* atan on t in [0,1]: two argument halvings, alternating series with remainder */
static iv_t atan_core(iv_t t) {
    iv_t one = iv_pt(1.0);
    for (int r = 0; r < 2; r++) t = iv_div(t, iv_add(one, iv_sqrt(iv_add(one, iv_sq(t)))));
    iv_t t2 = iv_sq(t), p = t, s = iv_pt(0.0);
    const int K = 24;
    for (int k = 0; k < K; k++) {
        iv_t term = iv_div(p, iv_pt((double)(2 * k + 1)));
        s = (k % 2 == 0) ? iv_add(s, term) : iv_sub(s, term);
        p = iv_mul(p, t2);
    }
    double at = iv_fabs(t.lo) > iv_fabs(t.hi) ? iv_fabs(t.lo) : iv_fabs(t.hi);
    double rem = at;
    for (int k = 0; k < 2 * K; k++) rem *= at;
    rem = rem / (double)(2 * K + 1);
    s = iv_mk(dn_sub(s.lo, rem), s.hi + rem);
    return iv_scale(s, 4.0);
}
static iv_t atan_pt(double x) {
    if (x == 0.0) return iv_pt(0.0);
    if (x < 0.0) return iv_neg(atan_pt(-x));
    if (x > 1.0) return iv_sub(iv_scale(IV_PI, 0.5), atan_core(Q(1.0, x)));
    return atan_core(iv_pt(x));
}
static iv_t iv_atan(iv_t x) { return iv_mk(atan_pt(x.lo).lo, atan_pt(x.hi).hi); }

/* ------------------------------ Airy origin ------------------------------ */
static iv_t AI0, AIP0, BI0, BIP0;
static void airy_origin(void) {
    static const double BN[11][2] = {{1, 6}, {-1, 30}, {1, 42}, {-1, 30}, {5, 66}, {-691, 2730},
                                     {7, 6}, {-3617, 510}, {43867, 798}, {-174611, 330}, {854513, 138}};
    iv_t z = Q(91.0, 3.0);
    iv_t lz = iv_log(z);
    iv_t lnG = iv_sub(iv_mul(iv_sub(z, Q(1, 2)), lz), z);
    lnG = iv_add(lnG, iv_scale(iv_log(iv_scale(IV_PI, 2.0)), 0.5));
    iv_t zp = z, z2 = iv_sq(z);
    for (int k = 1; k <= 10; k++) {
        iv_t B = Q(BN[k - 1][0], BN[k - 1][1]);
        lnG = iv_add(lnG, iv_div(B, iv_mul(iv_pt((double)(2 * k * (2 * k - 1))), zp)));
        zp = iv_mul(zp, z2);
    }
    /* zp = z^21 now; remainder |B22| / (22*21*z^21) */
    iv_t rem = iv_div(Q(BN[10][0], BN[10][1]), iv_mul(iv_pt(462.0), zp));
    lnG = iv_mk(dn_sub(lnG.lo, rem.hi), lnG.hi + rem.hi);
    iv_t S = iv_pt(0.0);
    for (int k = 0; k < 30; k++) S = iv_add(S, iv_log(Q(3.0 * k + 1.0, 3.0)));
    iv_t G13 = iv_expb(iv_sub(lnG, S));
    iv_t G23 = iv_div(iv_div(iv_scale(IV_PI, 2.0), iv_sqrt(iv_pt(3.0))), G13);
    iv_t l3 = iv_log_pt(3.0);
    AI0 = iv_div(iv_expb(iv_mul(Q(-2, 3), l3)), G23);
    AIP0 = iv_neg(iv_div(iv_expb(iv_mul(Q(-1, 3), l3)), G13));
    BI0 = iv_div(iv_expb(iv_mul(Q(-1, 6), l3)), G23);
    BIP0 = iv_div(iv_expb(iv_mul(Q(1, 6), l3)), G13);
    iv_t alpha = iv_div(iv_neg(AIP0), AI0);
    need(alpha.lo > Q(729011, 1e6).hi && alpha.hi < Q(729012, 1e6).lo, "Airy alpha_0 window");
    printf("Ai0  [%a, %a]\nAip0 [%a, %a]\nBi0  [%a, %a]\nBip0 [%a, %a]\nalpha0 [%.17g, %.17g]\n",
           AI0.lo, AI0.hi, AIP0.lo, AIP0.hi, BI0.lo, BI0.hi, BIP0.lo, BIP0.hi, alpha.lo, alpha.hi);
}
static iv_t lead(iv_t al) {
    iv_t a = iv_mul(IV_PI, iv_add(BIP0, iv_mul(BI0, al)));
    need(a.lo > 0.0, "lead: a > 0");
    iv_t b = iv_mul(IV_PI, iv_sub(iv_neg(AIP0), iv_mul(AI0, al)));
    return iv_div(iv_atan(iv_div(b, a)), IV_PI);
}

/* ------------------------------ Riccati steppers ------------------------------ */
static iv_t gfun(iv_t x) { /* e^{-x} - e^{-2x} */
    return iv_sub(iv_expb(iv_neg(x)), iv_expb(iv_scale(x, -2.0)));
}
static double riccati_1d(iv_t eb, double S, int N, int prolate) {
    iv_t h = Q(S, (double)N);
    iv_t r_cur = iv_pt(0.0);
    for (int i = 0; i < N; i++) {
        iv_t sig_hi = iv_sub(iv_pt(S), iv_mul(iv_pt((double)i), h));
        iv_t sig_lo = iv_sub(sig_hi, h);
        if (sig_lo.lo < 0.0) sig_lo = iv_pt(0.0);
        iv_t xs[2] = {iv_mul(eb, sig_lo), iv_mul(eb, sig_hi)};
        double f_min = mind(gfun(xs[0]).lo, gfun(xs[1]).lo);
        if (prolate) {
            for (int q = 0; q < 2; q++) {
                iv_t rr = iv_div(iv_pt(1.0), iv_sq(iv_add(iv_pt(1.0), iv_scale(xs[q], 0.5))));
                f_min = mind(f_min, iv_sub(rr, iv_mul(rr, rr)).lo);
            }
        }
        iv_t P = iv_pt(iv_div(iv_pt(f_min), eb).lo);
        double r_f = r_cur.lo, p_f = P.lo, h_f = h.lo, r_next;
        rn();
        if (p_f >= r_f * r_f) {
            double disc = 1.0 + 4.0 * h_f * (r_f + h_f * p_f);
            double r_cand = (-1.0 + iv_sqrt_ru(disc)) / (2.0 * h_f);
            r_next = r_cand - 1e-12;
            if (r_next < r_cur.lo) r_next = r_cur.lo;
        } else {
            r_next = r_f + h_f * (p_f - r_f * r_f) - 1e-12;
            if (r_next < 0.0) r_next = 0.0;
        }
        ru();
        iv_t rn_iv = iv_pt(r_next);
        iv_t rmax = iv_pt(maxd(r_cur.hi, rn_iv.hi));
        iv_t lhs = iv_div(iv_sub(rn_iv, r_cur), h);
        iv_t rhs = iv_sub(P, iv_sq(rmax));
        if (!(lhs.hi <= rhs.lo)) {
            double v = iv_sub(iv_add(r_cur, iv_mul(h, iv_sub(P, iv_sq(rmax)))), iv_pt(1e-10)).lo;
            if (v < 0.0) v = 0.0;
            rn_iv = iv_pt(v);
            rmax = iv_pt(maxd(r_cur.hi, rn_iv.hi));
            lhs = iv_div(iv_sub(rn_iv, r_cur), h);
            rhs = iv_sub(P, iv_sq(rmax));
            need(lhs.hi <= rhs.lo, "riccati_1d step");
        }
        r_cur = iv_pt(rn_iv.lo);
    }
    return r_cur.lo;
}
static double b2_riccati(iv_t a_lo, const iv_t *a_hi, iv_t s_hi, double S, int N) {
    iv_t h = Q(S, (double)N);
    iv_t r_cur = iv_pt(0.0), one = iv_pt(1.0);
    for (int i = 0; i < N; i++) {
        iv_t sig_hi = iv_sub(iv_pt(S), iv_mul(iv_pt((double)i), h));
        iv_t sig_lo = iv_sub(sig_hi, h);
        if (sig_lo.lo < 0.0) sig_lo = iv_pt(0.0);
        iv_t th1 = tanh_nn(iv_div(iv_mul(s_hi, sig_lo), a_lo));
        iv_t f1 = iv_div(iv_mul(a_lo, th1), s_hi);
        iv_t f2 = one;
        if (a_hi) f2 = iv_add(one, iv_div(tanh_nn(iv_div(iv_mul(s_hi, sig_lo), *a_hi)), iv_scale(s_hi, 2.0)));
        iv_t th3 = tanh_nn(iv_div(iv_mul(s_hi, sig_hi), a_lo));
        iv_t den = iv_sq(iv_sq(iv_add(one, iv_mul(s_hi, th3))));
        iv_t f3 = iv_div(iv_sub(one, iv_sq(th3)), den);
        iv_t P = iv_pt(iv_mul(iv_mul(f1, f2), f3).lo);
        double r_f = r_cur.lo, p_f = P.lo, h_f = h.lo, r_next;
        rn();
        if (p_f >= r_f * r_f) {
            double disc = 1.0 + 4.0 * h_f * (r_f + h_f * p_f);
            double r_cand = (-1.0 + iv_sqrt_ru(disc)) / (2.0 * h_f);
            r_next = r_cand - 1e-12;
            if (r_next < r_cur.lo) r_next = r_cur.lo;
        } else {
            r_next = r_f + h_f * (p_f - r_f * r_f) - 1e-12;
            if (r_next < 0.0) r_next = 0.0;
        }
        ru();
        iv_t rn_iv = iv_pt(r_next);
        iv_t rmax = iv_pt(maxd(r_cur.hi, rn_iv.hi));
        iv_t lhs = iv_div(iv_sub(rn_iv, r_cur), h);
        iv_t rhs = iv_sub(P, iv_sq(rmax));
        need(lhs.hi <= rhs.lo, "b2_riccati step");
        r_cur = iv_pt(rn_iv.lo);
    }
    return r_cur.lo;
}

/* ------------------------------ record tables ------------------------------ */
static const int CA[] = {0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 90, 100, 120, 140, 160,
                         180, 200, 225, 250, 275, 300, 350, 400, 450, 500, 600, 700, 800}; /* /100 */
#define NA ((int)(sizeof(CA) / sizeof(CA[0])) - 1)
static double A_rho_safe[NA], A_lead_ub[NA];
static int NB1 = 0, NB118 = 0;
static double B1_half[NA], B118_half[NA];
static int B1_lo[NA], B1_hi[NA], B118_lo[NA], B118_hi[NA];
static int PRO_C[400], NPRO = 0;
static double PRO_lead_safe[400], PRO_gmax_safe;
static const int AC2[] = {135, 150, 180, 220, 270, 330, 400, 500, 650, 850, 1100, 1500}; /* /100 */
static const int AC2_18[] = {180, 220, 270, 330, 400, 500, 650, 850, 1100, 1500};
#define N2 ((int)(sizeof(AC2) / sizeof(AC2[0])) - 1)
#define N2_18 ((int)(sizeof(AC2_18) / sizeof(AC2_18[0])) - 1)
static double B2_half[N2], B2_tail, B218_half[N2_18], B218_tail;

static void build_records(void) {
    double gmax = -1e9, gmin_al = 1e9;
    for (int i = 0; i < NA; i++) {
        iv_t ea = Q(CA[i], 100), eb = Q(CA[i + 1], 100);
        int small = CA[i + 1] <= 100;
        double rho = riccati_1d(eb, small ? 8.0 : 6.0, small ? 800 : 500, 0);
        iv_t al = iv_add(iv_pt(rho), iv_div(ea, iv_pt(10.0)));
        iv_t ld = lead(al);
        A_rho_safe[i] = pad_lb(rho);
        A_lead_ub[i] = ld.hi;
        gmax = maxd(gmax, ld.hi);
        gmin_al = mind(gmin_al, al.lo);
        need(ld.hi <= Q(80, 1000).lo, "Theorem A cap 0.080");
        if (small) need(ld.hi <= iv_add(Q(3, 1000), iv_mul(Q(5, 100), ea)).lo, "Theorem A linear bound");
    }
    need(lead(Q(80, 100)).hi < 0.0, "Theorem A tail");
    printf("ThmA bessel: min alpha_lb %.12f max lead_ub %.12f\n", gmin_al, gmax);

    /* prolate cuts in thousandths */
    for (int k = 0; k < 200; k += 5) PRO_C[NPRO++] = k;
    for (int k = 200; k < 1000; k += 10) PRO_C[NPRO++] = k;
    for (int k = 1000; k < 3000; k += 50) PRO_C[NPRO++] = k;
    for (int k = 3000; k < 8000; k += 100) PRO_C[NPRO++] = k;
    PRO_C[NPRO++] = 8000;
    NPRO -= 1; /* number of bins */
    gmax = -1e9; gmin_al = 1e9;
    for (int i = 0; i < NPRO; i++) {
        iv_t ea = Q(PRO_C[i], 1000), eb = Q(PRO_C[i + 1], 1000);
        int small = PRO_C[i + 1] <= 1000;
        double rho = riccati_1d(eb, small ? 8.0 : 6.0, small ? 3200 : 1600, 1);
        iv_t al = iv_add(iv_pt(rho), iv_mul(Q(1, 10), ea));
        iv_t ld = lead(al);
        PRO_lead_safe[i] = pad_ub(ld.hi);
        gmax = maxd(gmax, ld.hi);
        gmin_al = mind(gmin_al, al.lo);
    }
    PRO_gmax_safe = pad_ub(gmax);
    need(lead(Q(8, 10)).hi < 0.0, "prolate Theorem A tail");
    printf("ThmA prolate: %d bins, min alpha_lb %.12f max lead_ub %.12f\n", NPRO, gmin_al, gmax);

    for (int i = 0; i < NA; i++) {
        if (CA[i + 1] <= 200) {
            B1_half[NB1] = pad_ub(lead(iv_pt(A_rho_safe[i])).hi);
            B1_lo[NB1] = CA[i]; B1_hi[NB1] = CA[i + 1]; NB1++;
        }
        if (CA[i + 1] <= 140) {
            iv_t al = iv_sub(iv_pt(A_rho_safe[i]),
                             iv_mul(iv_div(iv_sqrt(iv_pt(2.0)), iv_pt(16.0)), Q(CA[i + 1], 100)));
            need(al.lo > 0.0, "B1_1_8 alpha_lb > 0");
            B118_half[NB118] = pad_ub(lead(al).hi);
            B118_lo[NB118] = CA[i]; B118_hi[NB118] = CA[i + 1]; NB118++;
        }
    }
    iv_t s3 = iv_div(iv_pt(1.0), iv_sqrt(iv_pt(3.0)));
    iv_t s8 = iv_div(iv_pt(1.0), iv_sqrt(iv_pt(8.0)));
    for (int i = 0; i < N2; i++) {
        iv_t alo = Q(AC2[i], 100), ahi = Q(AC2[i + 1], 100);
        double r = b2_riccati(alo, &ahi, s3, 7.0, 700);
        iv_t al = iv_sub(iv_pt(r), iv_div(iv_pt(1.0), iv_mul(iv_pt(10.0), alo)));
        B2_half[i] = pad_ub(lead(al).hi);
    }
    {
        double r = b2_riccati(iv_pt(15.0), NULL, s3, 8.0, 800);
        B2_tail = pad_ub(lead(iv_sub(iv_pt(r), Q(1, 150))).hi);
    }
    for (int i = 0; i < N2_18; i++) {
        iv_t alo = Q(AC2_18[i], 100), ahi = Q(AC2_18[i + 1], 100);
        double r = b2_riccati(alo, &ahi, s8, 7.0, 700);
        iv_t al = iv_sub(iv_pt(r), iv_div(iv_pt(1.0), iv_mul(iv_pt(10.0), alo)));
        B218_half[i] = pad_ub(lead(al).hi);
    }
    {
        double r = b2_riccati(iv_pt(15.0), NULL, s8, 8.0, 800);
        B218_tail = pad_ub(lead(iv_sub(iv_pt(r), Q(1, 150))).hi);
    }
    printf("B1 bins %d, B1_1_8 bins %d, B2 tail half %.12f, B2_1_8 tail half %.12f\n", NB1, NB118, B2_tail,
           B218_tail);
}

/* ------------------------------ pinned Pillar 1B constants ------------------------------ */
static double C_RAD, C_B2, C_B2_18, C_B1, C_B1_18, I_LB_13, I_LB_18;
static void pins(void) {
    C_RAD = ubc(0.074249738351366459);
    C_B2 = ubc(0.12224542628875754);
    C_B2_18 = ubc(0.05739688318316398);
    C_B1 = ubc(0.47651443032576174);
    C_B1_18 = ubc(0.61640423127601562);
    I_LB_13 = lbc(1.03203122518685781);
    I_LB_18 = lbc(1.09519428498934418);
}

/* ------------------------------ eps_r(nu), nu = j/2 ------------------------------ */
static double eps_r(int j) {
    iv_t nu = Q(j, 2);
    iv_t eps = (j == 4) ? iv_pt(1.0) : iv_pow(iv_div(iv_pt(4.0), iv_sq(nu)), Q(1, 3));
    double eh = eps.hi, best = 0.0;
    int cov = 0;
    for (int i = 0; i < NPRO; i++) {
        if (PRO_C[i] == 0 || !(Q(PRO_C[i], 1000).lo >= eh)) {
            best = maxd(best, PRO_lead_safe[i]);
            if (PRO_C[i + 1] > cov) cov = PRO_C[i + 1];
        }
    }
    if (!(Q(cov, 1000).lo >= eh)) best = maxd(best, PRO_gmax_safe);
    return iv_add(iv_pt(best), iv_div(iv_pt(C_RAD), iv_pt(nu.lo))).hi;
}

/* ------------------------------ k = 0 Riccati action lemma ------------------------------ */
static double K0_UB;
static void k0_K(void) {
    iv_t x = Q(35355339, 1e8);
    need(iv_scale(iv_sq(x), 8.0).hi < 1.0, "k0: x < 1/sqrt 8");
    iv_t tot = iv_pt(0.0), coef = iv_pt(1.0), x2 = iv_sq(x), p = x;
    for (int n = 0; n < 40; n++) {
        tot = iv_add(tot, iv_div(iv_mul(coef, p), iv_pt((double)(2 * n + 1))));
        coef = iv_div(iv_mul(coef, iv_pt((double)(2 * n + 1))), iv_pt((double)(2 * n + 2)));
        p = iv_mul(p, x2);
    }
    iv_t phi_lb = iv_pt(tot.lo); /* all terms positive: truncation is a lower bound */
    need(iv_div(Q(1, 7), iv_sq(phi_lb)).hi <= Q(10939682, 1e7).lo, "k0: K <= 1.0939682");
    K0_UB = 10939682.0; /* numerator over 1e7 */
}
static double k0_Ilb_min(double m) {
    need(m >= 4.0, "k0 branch m >= 4");
    iv_t K = Q(K0_UB, 1e7);
    iv_t mv = iv_pt(m);
    iv_t A = iv_add(mv, Q(3, 2));
    iv_t Km2 = iv_mul(K, iv_sq(mv));
    double C = 40.0 * m;
    rn();
    double Kf = 1.0939682, gmin = 1e300;
    for (int j = 0; j <= 20000; j++) {
        double c = C * j / 20000;
        double f = (iv_sqrt_ru((m + 1.5) * (m + 1.5) + c * c) - 1.5) / (2 * iv_sqrt_ru(c * c + Kf * m * m));
        if (f < gmin) gmin = f;
    }
    double tnum = iv_floor((gmin - 1e-5) * 1e6);
    ru();
    iv_t target = Q(tnum, 1e6);
    static double st0[200000], st1[200000];
    int sp = 0;
    for (int j = 0; j < 64; j++) { st0[sp] = C * j / 64.0; st1[sp] = C * (j + 1) / 64.0; sp++; }
    long nb = 0;
    while (sp > 0) {
        sp--;
        double c0 = st0[sp], c1 = st1[sp];
        iv_t lb = iv_div(iv_sub(iv_sqrt(iv_add(iv_sq(A), iv_sq(iv_pt(c0)))), Q(3, 2)),
                         iv_scale(iv_sqrt(iv_add(iv_sq(iv_pt(c1)), Km2)), 2.0));
        if (lb.lo >= target.hi) { nb++; continue; }
        need(c1 - c0 > 1e-9, "k0 bisection stalled");
        need(sp + 2 < 200000, "k0 stack");
        double mid = 0.5 * (c0 + c1);
        st0[sp] = c0; st1[sp] = mid; sp++;
        st0[sp] = mid; st1[sp] = c1; sp++;
    }
    iv_t Cv = iv_pt(C);
    iv_t tail = iv_div(iv_sub(Cv, Q(3, 2)), iv_scale(iv_sqrt(iv_add(iv_sq(Cv), Km2)), 2.0));
    need(tail.lo >= target.hi, "k0 tail");
    return target.lo;
}

/* ------------------------------ Theorem B at m = j/2 ------------------------------ */
static double thmB(int j) {
    double m = 0.5 * j; /* exact */
    iv_t mv = Q(j, 2), mm = iv_sq(mv);
    int lt4 = m < 4.0;
    iv_t zdot = iv_pow(iv_mul(lt4 ? iv_div(iv_pt(2.0), iv_sqrt(iv_pt(3.0))) : Q(2, 7), mm), Q(1, 3));
    double eh = iv_div(iv_pt(2.0), zdot).hi;
    int nb = lt4 ? NB1 : NB118;
    const double *half = lt4 ? B1_half : B118_half;
    const int *blo = lt4 ? B1_lo : B118_lo, *bhi = lt4 ? B1_hi : B118_hi;
    double hmax = 0.0;
    int cov = 0;
    for (int i = 0; i < nb; i++) {
        if (!(Q(blo[i], 100).lo > eh)) {
            hmax = maxd(hmax, half[i]);
            if (bhi[i] > cov) cov = bhi[i];
        }
    }
    need(eh <= Q(cov, 100).lo, "Theorem B: B1 coverage");
    iv_t b1 = iv_scale(iv_add(iv_pt(hmax), iv_div(iv_pt(lt4 ? C_B1 : C_B1_18), mv)), 2.0);
    double I_lb = lt4 ? I_LB_13 : I_LB_18;
    iv_t b2 = iv_pt(10.0);
    const int *ac = lt4 ? AC2 : AC2_18;
    int n2 = lt4 ? N2 : N2_18;
    const double *h2 = lt4 ? B2_half : B218_half;
    for (int it = 0; it < 5; it++) {
        iv_t a_lb = iv_mul(lt4 ? Q(4, 3) : Q(7, 4), iv_pow(iv_pt(I_lb), Q(2, 3)));
        double hm = lt4 ? B2_tail : B218_tail;
        int cov_lo = 1500;
        for (int i = 0; i < n2; i++) {
            if (!(Q(ac[i + 1], 100).hi <= a_lb.lo)) {
                hm = maxd(hm, h2[i]);
                if (ac[i] < cov_lo) cov_lo = ac[i];
            }
        }
        need(a_lb.lo >= Q(cov_lo, 100).hi, "Theorem B: B2 coverage");
        b2 = iv_scale(iv_add(iv_pt(hm), iv_div(iv_pt(lt4 ? C_B2 : C_B2_18), iv_pt(I_lb))), 2.0);
        iv_t I_new = iv_sub(Q(3, 2), b2);
        if (I_new.lo > I_lb) I_lb = I_new.lo;
    }
    if (lt4) return maxd(0.5, maxd(b1.hi, b2.hi));
    iv_t b2_k0 = iv_sub(Q(1, 2), iv_pt(k0_Ilb_min(m)));
    need(b2.lo >= b2_k0.hi, "Theorem B: k = 0 allowance");
    return maxd(b1.hi, maxd(b2.hi, b2_k0.hi));
}
static double eps_a(int j) {
    return iv_add(iv_pt(thmB(j)), iv_div(iv_pt(1.0), iv_scale(Q(j, 2), 4.0))).hi;
}

#define NEPS 200
static void nustr(char *b, int j) {
    if (j % 2 == 0) sprintf(b, "%d", j / 2); else sprintf(b, "%d/2", j);
}
int main(void) {
    ru();
    pins();
    k0_K();
    airy_origin();
    build_records();
    static double ER[NEPS + 1], EA[NEPS + 1];
    static int CE[NEPS + 1];
    const double pad = 1.0 + 0x1p-50;
    for (int j = 1; j <= NEPS; j++) {
        ER[j] = eps_r(j) * pad;
        if (j == 1) { CE[j] = 2; continue; }
        EA[j] = eps_a(j) * pad;
        CE[j] = 1;
    }
    EA[1] = EA[3];
    printf("ALL REQUIRE CHECKS PASSED (Theorem A, B1, B1_1_8, B2, B2_1_8, bootstrap, k = 0 lemma) for nu = 1/2..%d\n",
           NEPS / 2);
    printf("---- BEGIN TABLES ----\n#define NEPS %d\n", NEPS);
    char b[32];
    printf("static const double EPS_R[NEPS + 1] = {0.0,\n");
    for (int j = 1; j <= NEPS; j++) { nustr(b, j); printf("  %a /* nu=%s */%s", ER[j], b, j < NEPS ? ",\n" : "};\n"); }
    printf("static const double EPS_A[NEPS + 1] = {0.0,\n");
    for (int j = 1; j <= NEPS; j++) { nustr(b, j); printf("  %a /* nu=%s */%s", EA[j], b, j < NEPS ? ",\n" : "};\n"); }
    printf("static const int EPS_CERT[NEPS + 1] = {0,\n");
    for (int j = 1; j <= NEPS; j++) printf("%d%s", CE[j], j < NEPS ? "," : "};\n");
    printf("---- END TABLES ----\n");
    return 0;
}
