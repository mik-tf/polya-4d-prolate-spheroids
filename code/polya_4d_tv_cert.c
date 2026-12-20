/*
 * Directed-rounding C99 certificate for the Abel total-variation term err_tv of the 4D
 * Dirichlet prolate spheroid Polya proof (Piece 2).
 *
 * Exact 4D reduction: on E = {z^2/a^2 + |y|^2/b^2 < 1} in R^4, y in R^3, u = r^{-1} h Y_l
 * (Y_l a spherical harmonic on S^2, multiplicity 2l+1) turns the 4D problem of degree l into
 * the 3D meridian problem of [Per26] at REAL azimuthal order nu = l + 1/2, weight M_4 = 2 nu.
 * The row path of [Per26] depends on (rho, t, q) only, with
 * t = nu/N, N = bR, and is valid for real t; rows with t >= 1 are empty.  Hence the same
 * majorant V(t) >= sup_{rho in [rl, rh]} rho T_rho(t), V nonincreasing on [0, 1], serves.
 *
 * 4D row sum.  The midpoint step gives (1/8) TV_+(M_nu) per radial row, and degree l has
 * weight 2 nu, so err_tv = (1/8) sum_{nu >= 3/2} 2 nu TV_+(M_nu) (the nu = 1/2 row is charged
 * whole by the rectangle bound in polya_4d5d_hf_cert.c).  For nu = k + 1/2, k >= 1, put
 * t_nu = nu/N <= 1 (else the row is empty); on [t_nu - 1/N, t_nu] (inside [0, 1], pairwise
 * disjoint) V(t_nu) <= V(t) and t_nu <= t + 1/N, so
 *     t_nu V(t_nu) <= N int_{t_nu - 1/N}^{t_nu} (t + 1/N) V(t) dt,
 * and with T_rho <= V / rl:
 *     err_tv = (N/4) sum t_nu T(t_nu) <= (N/(4 rl)) sum t_nu V(t_nu) <= (N/(4 rl)) (N I1 + I0),
 *     I0 >= int_0^1 V(t) dt,   I1 >= int_0^1 t V(t) dt.
 * With N = b R: err_tv <= (b^2 R^2 I1 + b R I0) / (4 rl).
 *
 * Method: identical to [Per26] polya_3d_prolate_tv_cert.c (box bound Ubox, Psi tail on
 * [0, tmin]); new is only the accumulation of I1: on a t-box [t0, t1] with constant V,
 * int t V = V (t1 - t0)(t1 + t0)/2, and on [0, tmin] int t (Psi + V0) <= tmin psi + tmin^2 V0/2.
 *
 * Arithmetic soundness: only IEEE-754 +, -, *, /, sqrt under FE_UPWARD (lower bounds by the
 * negation trick), no libm transcendentals, -frounding-math -fno-fast-math -ffp-contract=off,
 * FMA = 0 and -O2 == -O0 checked.
 *
 * Usage:  polya_4d_tv_cert RL_HEX RH_HEX     (prints I0 I1 V0 nbox in %a)
 *         polya_4d_tv_cert --selftest
 */
/* ---- primitives using zero-libm hardware rounding (MT-401) ---- */
#include <omp.h>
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

static inline double up_max(double a, double b) { return a > b ? a : b; }
static inline double dn_min(double a, double b) { return a < b ? a : b; }

/* ------------------------------------------------------------------------------------------
 * phi(z) = asinh(z)/z, decreasing on z >= 0, phi(0) = 1.
 * For 0 <= z < 1/4 the alternating series gives 1 - z^2/6 <= phi(z) <= 1 - z^2/6 + 3 z^4/40.
 * Otherwise asinh(z) = log(z + sqrt(z^2 + 1)).
 * ---------------------------------------------------------------------------------------- */
static double phi_lo_pt(double z) { /* lower bound of phi(z), z >= 0 */
    if (z < 0.25) return dn_sub(1.0, (z * z) / 6.0);
    iv_t Z = iv_pt(z);
    iv_t a = iv_log_pt(dn_add(z, iv_sqrt(iv_add(iv_sq(Z), iv_pt(1.0))).lo));
    return dn_div(a.lo, z);
}
static double phi_hi_pt(double z) { /* upper bound of phi(z), z >= 0 */
    if (z <= 0.0) return 1.0;
    if (z < 0.25) {
        double t2 = dn_div(dn_mul(z, z), 6.0); /* t2 <= z^2/6 */
        double z4 = (z * z) * (z * z);
        return (1.0 - t2) + (3.0 * z4) / 40.0;
    }
    iv_t Z = iv_pt(z);
    double arg = z + iv_sqrt(iv_add(iv_sq(Z), iv_pt(1.0))).hi;
    return iv_log_pt(arg).hi / z;
}
static inline iv_t iv_phi(iv_t z) { return iv_mk(phi_lo_pt(z.hi), phi_hi_pt(z.lo)); }

/* ------------------------------------------------------------------------------------------
 * P0 = int_a^b dx / sqrt(f + k^2 x^2) = Wz * phi(z), with sf = sqrt f, y_i = k a_i / sf,
 *   Wz = (b - a)(b + a) / (sf (b sqrt(1 + y_a^2) + a sqrt(1 + y_b^2))),  z = k Wz.
 * (asinh(y_b) - asinh(y_a) = asinh(y_b sqrt(1+y_a^2) - y_a sqrt(1+y_b^2)) and the argument
 *  equals k^2 (b^2 - a^2) / (f D) with D = y_b sqrt(1+y_a^2) + y_a sqrt(1+y_b^2) = k(...)/sf.)
 * P1 = int_a^b x dx / sqrt(f + k^2 x^2) = (b^2 - a^2) / (sqrt(f + k^2 b^2) + sqrt(f + k^2 a^2)).
 * f is a point double > 0, K2 an interval containing k^2 = 1 - f.
 * ---------------------------------------------------------------------------------------- */
static void p01(double a, double b, double f, iv_t K2, iv_t *P0, iv_t *P1) {
    iv_t F = iv_pt(f);
    iv_t SF = iv_sqrt(F);
    iv_t K = iv_sqrt(K2);
    iv_t A = iv_pt(a), B = iv_pt(b);
    iv_t ya = iv_div(iv_mul(K, A), SF), yb = iv_div(iv_mul(K, B), SF);
    iv_t ra = iv_sqrt(iv_add(iv_pt(1.0), iv_sq(ya)));
    iv_t rb = iv_sqrt(iv_add(iv_pt(1.0), iv_sq(yb)));
    iv_t den = iv_mul(SF, iv_add(iv_mul(B, ra), iv_mul(A, rb)));
    iv_t num = iv_mul(iv_sub(B, A), iv_add(B, A));
    iv_t Wz = iv_div(num, den);
    iv_t z = iv_mul(K, Wz);
    if (z.lo < 0.0) z.lo = 0.0;
    *P0 = iv_mul(Wz, iv_phi(z));
    iv_t qa = iv_sqrt(iv_add(F, iv_mul(K2, iv_sq(A))));
    iv_t qb = iv_sqrt(iv_add(F, iv_mul(K2, iv_sq(B))));
    *P1 = iv_div(num, iv_add(qa, qb));
}

static const double XJ[9] = { 0.0, 0.19509032201612825, 0.3826834323650898, 0.5555702330196022,
                              0.7071067811865476, 0.8314696123025452, 0.9238795325112867,
                              0.9807852804032304, 1.0 };

static inline iv_t k2_of_f(double f) { return iv_mk(dn_sub(1.0, f), 1.0 - f); }

/* Upper bound of J(k) = int_0^1 sqrt(1-x^2)/sqrt(k'^2 + k^2 x^2) dx at k'^2 = f (J decreasing in f).
 * sqrt(1-x^2) <= (1 - m x)/sqrt(1 - m^2) (concave tangent) on each piece. */
static double Jub(double f) {
    if (!(f > 0.0)) { fprintf(stderr, "FATAL: Jub f=%g\n", f); exit(2); }
    iv_t K2 = k2_of_f(f);
    iv_t tot = iv_pt(0.0);
    for (int i = 0; i < 8; i++) {
        double a = XJ[i], b = XJ[i + 1];
        double m = 0.5 * (a + b); /* exact (power-of-2 scaling of a rounded-up sum, m in [a, b]) */
        iv_t M = iv_pt(m);
        iv_t sm = iv_sqrt(iv_sub(iv_pt(1.0), iv_sq(M)));
        iv_t al = iv_div(iv_pt(1.0), sm);
        iv_t be = iv_mul(iv_mk(-m, -m), al);
        iv_t P0, P1;
        p01(a, b, f, K2, &P0, &P1);
        tot = iv_add(tot, iv_add(iv_mul(al, P0), iv_mul(be, P1)));
    }
    return tot.hi;
}

/* Lower bound of S = int_0^c dx/(sqrt(1-x^2) sqrt(f + k^2 x^2)), k^2 = 1 - f.
 * g(x) = (1-x^2)^{-1/2} >= g(m) + g'(m)(x - m) (convex tangent), g' = m g^3. */
static double Slb(double f, double c) {
    if (!(f > 0.0)) { fprintf(stderr, "FATAL: Slb f=%g\n", f); exit(2); }
    iv_t K2 = k2_of_f(f);
    iv_t tot = iv_pt(0.0);
    double y[9];
    for (int i = 0; i < 9; i++) y[i] = c * XJ[i];
    y[0] = 0.0;
    y[8] = c;
    for (int i = 0; i < 8; i++) {
        double a = y[i], b = y[i + 1];
        if (!(b > a)) continue;
        double m = 0.5 * (a + b);
        if (m < a) m = a;
        if (m > b) m = b;
        iv_t M = iv_pt(m);
        iv_t g = iv_div(iv_pt(1.0), iv_sqrt(iv_sub(iv_pt(1.0), iv_sq(M))));
        iv_t gp = iv_mul(M, iv_mul(g, iv_sq(g)));
        iv_t al = iv_sub(g, iv_mul(gp, M));
        iv_t P0, P1;
        p01(a, b, f, K2, &P0, &P1);
        tot = iv_add(tot, iv_add(iv_mul(al, P0), iv_mul(gp, P1)));
    }
    return tot.lo;
}

/* Upper bound of rho/S for rho <= rh at k'^2 = f, gamma >= glo:
 * S >= asinh(k rho gamma / k')/k, so rho/S <= k' / (gamma phi(k rho gamma / k')),
 * increasing in rho (x/asinh(a x) increasing), decreasing in gamma, decreasing in k. */
static double Rb(double f, double rh, double glo) {
    iv_t K = iv_sqrt(k2_of_f(f));
    iv_t KP = iv_sqrt(iv_pt(f));
    iv_t G = iv_pt(glo);
    iv_t z = iv_div(iv_mul(K, iv_mul(iv_pt(rh), G)), KP);
    if (z.lo < 0.0) z.lo = 0.0;
    iv_t r = iv_div(KP, iv_mul(G, iv_phi(z)));
    return r.hi;
}

/* f(q, s) = (q^2 + s)/(q + s) as an interval at points q, s (s finite). */
static inline iv_t fqs(double q, double s) {
    iv_t Q = iv_pt(q), S = iv_pt(s);
    return iv_div(iv_add(iv_sq(Q), S), iv_add(Q, S));
}

/* q*(s) = sqrt(s^2 + s) - s = s/(s + sqrt(s^2+s)): the zero of w in q (w > 0 iff q > q*). */
static inline iv_t qstar(double s) {
    if (s == 0.0) return iv_pt(0.0);
    iv_t S = iv_pt(s);
    return iv_div(S, iv_add(S, iv_sqrt(iv_add(iv_sq(S), S))));
}

/* Upper bound of w = q/(q^2+s) - 1/(2(q+s)) on q in [ql, qh], s in [sl, sh] (sh may be +inf). */
static double whi(double ql, double qh, double sl, double sh) {
    double t1;
    if (sl == 0.0) {
        t1 = 1.0 / ql;
    } else {
        iv_t r = iv_sqrt(iv_pt(sl));
        if (r.hi < ql) {
            t1 = iv_div(iv_pt(ql), iv_add(iv_sq(iv_pt(ql)), iv_pt(sl))).hi;
        } else if (r.lo > qh) {
            t1 = iv_div(iv_pt(qh), iv_add(iv_sq(iv_pt(qh)), iv_pt(sl))).hi;
        } else {
            t1 = 1.0 / dn_mul(2.0, r.lo);
        }
    }
    double t2 = 0.0;
    if (!iv_isinf(sh)) t2 = dn_div(1.0, (2.0 * (qh + sh)));
    return t1 - t2;
}

/* Lower bound of k'^2 = f(q, s) over q in [ql, qh], s >= sl (f increases in s, unimodal in q
 * with minimum 2 q*(s) at q = q*(s)). */
static double fmin_lo(double ql, double qh, double sl) {
    if (sl == 0.0) return ql;
    iv_t z = qstar(sl);
    if (z.hi < ql) return fqs(ql, sl).lo;
    if (z.lo > qh) return fqs(qh, sl).lo;
    double v = dn_mul(2.0, z.lo);
    v = dn_min(v, fqs(ql, sl).lo);
    v = dn_min(v, fqs(qh, sl).lo);
    return v;
}

/* Upper bound of k'^2 over q in [ql, qh], s <= sh (maximum at an endpoint, at s = sh). */
static double fmax_hi(double ql, double qh, double sh) {
    if (iv_isinf(sh)) return 1.0;
    double v = up_max(fqs(ql, sh).hi, fqs(qh, sh).hi);
    return v > 1.0 ? 1.0 : v;
}

#define ETA 1e-6
#define VRATIO 1.03
#define TRATIO 1.02
#define TMIN 1e-7

/* Upper bound of sup_{t in [tl, th], rho in [rl, rh]} rho T_rho(t). */
static double Ubox(double tl, double th, double rl, double rh) {
    double tl2 = dn_mul(tl, tl), th2 = th * th;
    double Al = (rl == 0.0) ? 0.0 : dn_div(dn_mul(rl, rl), (1.0 - rl * rl));
    double Ah = (rh >= 1.0) ? IV_INF_VAL : (rh * rh) / dn_sub(1.0, dn_mul(rh, rh));
    double sl = dn_mul(Al, tl2);
    double sh = iv_isinf(Ah) ? IV_INF_VAL : Ah * th2;
    iv_t qs = qstar(sl);
    double vs = dn_sub(qs.lo, th2);
    double v0 = dn_mul(ETA, tl2);
    double tot = 0.0;
    double v;
    if (vs < v0) {
        /* singular cell v in [0, v0]: S >= c, so rho/S <= sqrt(t^2+v)/sqrt(v) */
        double ql = tl2, qh = th2 + v0;
        if (qh > 1.0) qh = 1.0;
        double w = whi(ql, qh, sl, sh);
        if (w > 0.0) {
            double fl = fmin_lo(ql, qh, sl);
            double J = Jub(fl);
            double c = 2.0 * J * w * iv_sqrt_ru(th2 + v0) * 2.0 * iv_sqrt_ru(v0);
            tot += c;
        }
        v = v0;
    } else {
        v = vs;
    }
    double vend = 1.0 - tl2;
    while (v < vend) {
        double v2 = v * VRATIO;
        if (v2 > vend) v2 = vend;
        double ql = dn_add(tl2, v);
        double qh = th2 + v2;
        if (qh > 1.0) qh = 1.0;
        double w = whi(ql, qh, sl, sh);
        if (w > 0.0) {
            double fl = fmin_lo(ql, qh, sl);
            double fh = fmax_hi(ql, qh, sh);
            double glo = iv_sqrt(iv_div(iv_pt(v), iv_add(iv_pt(th2), iv_pt(v)))).lo;
            double c = dn_mul(rl, glo);
            double r = Rb(fh, rh, glo);
            if (rl > 0.0 && c > 0.0) {
                double s = Slb(fh, c);
                if (s > 0.0) {
                    double ra = rh / s;
                    if (ra < r) r = ra;
                }
            }
            tot += ((v2 - v) * (2.0 * Jub(fl))) * w * r;
        }
        v = v2;
    }
    return tot;
}

static int make_ts(double **out) {
    int cap = 4096, n = 0;
    double *ts = (double *)malloc(sizeof(double) * cap);
    ts[n++] = TMIN;
    while (ts[n - 1] < 1.0) {
        double nx = ts[n - 1] * TRATIO;
        if (nx > 1.0) nx = 1.0;
        if (n == cap) { cap *= 2; ts = (double *)realloc(ts, sizeof(double) * cap); }
        ts[n++] = nx;
    }
    *out = ts;
    return n;
}

/* psi >= int_0^tmin Psi(t) dt with Psi(t) <= 4 sqrt2 ln(2/t)^2 + 2 (t <= tmin):
 * int_0^tm ln(2/t)^2 dt = tm (L^2 + 2L + 2), L = ln(2/tm). */
static double psi_ub(double tm) {
    double L = iv_log_pt(2.0 / tm).hi;
    double s2 = iv_sqrt_ru(2.0);
    return (4.0 * s2) * (tm * ((L * L + 2.0 * L) + 2.0)) + 2.0 * tm;
}

static double Istrip(double rl, double rh, double *I1out, double *V0out, int *nbox) {
    double *ts;
    int n = make_ts(&ts);
    int nb = n - 1;
    double *U = (double *)malloc(sizeof(double) * nb);
#pragma omp parallel
    {
        iv_set_upward();
#pragma omp for schedule(dynamic, 1)
        for (int i = 0; i < nb; i++) U[i] = Ubox(ts[i], ts[i + 1], rl, rh);
    }
    double V = 0.0, I = 0.0, I1 = 0.0;
    for (int i = nb - 1; i >= 0; i--) {
        if (U[i] > V) V = U[i];
        I += (ts[i + 1] - ts[i]) * V;
        I1 += (((ts[i + 1] - ts[i]) * (ts[i + 1] + ts[i])) * 0.5) * V;
    }
    double ps = psi_ub(ts[0]);
    I += ps + ts[0] * V;
    I1 += ts[0] * ps + ((ts[0] * ts[0]) * 0.5) * V;
    *I1out = I1;
    *V0out = V;
    *nbox = nb;
    free(U);
    free(ts);
    return I;
}

int main(int argc, char **argv) {
    iv_set_upward();
    if (argc > 1 && strcmp(argv[1], "--selftest") == 0) {
        omp_set_num_threads(1);
        const double rr[3][2] = { { 0.0, 0.02 }, { 0.5, 0.55 }, { 0.99, 0.995 } };
        const double tt[4] = { 1e-7, 1e-3, 0.3, 0.9 };
        for (int a = 0; a < 3; a++)
            for (int b = 0; b < 4; b++)
                printf("U %a %a %a\n", rr[a][0], tt[b], Ubox(tt[b], tt[b] * TRATIO, rr[a][0], rr[a][1]));
        printf("J %a S %a R %a psi %a\n", Jub(0.37), Slb(0.37, 0.4), Rb(0.37, 0.6, 0.5), psi_ub(TMIN));
        return 0;
    }
    if (argc != 3) {
        fprintf(stderr, "usage: %s RL_HEX RH_HEX | --selftest\n", argv[0]);
        return 1;
    }
    double rl = strtod(argv[1], NULL), rh = strtod(argv[2], NULL);
    if (!(rl >= 0.0 && rh > rl && rh <= 1.0)) {
        fprintf(stderr, "FATAL: bad strip\n");
        return 2;
    }
    double V0, I1;
    int nb;
    double I = Istrip(rl, rh, &I1, &V0, &nb);
    printf("%a %a %a %d\n", I, I1, V0, nb);
    return 0;
}
