/*
 * polya_4d_needle_hf_cert.c  (needle variant of polya_4d5d_hf_cert.c, d = 4 only)
 *
 * needle mode. One run covers rho in [nl/den, nh/den] split into K rational sub-strips,
 * with the TV term charged by one certified run of polya_4d_tv_cert.c on [0, r], r >= nh/den
 * (its I0, I1 passed as exact hex doubles): err_tv <= X (X I1 + I0) / (4 rho_lo). Every split cap
 * in {12, 18, 24, 30, 38} is tried and the lowest certified R_start kept; HF-1 rectangles run from
 * R_start to R_tail <= 46000 and HF-2 certifies Net/R^3 > 0 beyond. x_hi = ceil(sqrt(rho_hi) lam_hi)
 * is informational: the seam verifier rechecks the mesh with P2 in exact rationals.
 * Usage: polya_4d_needle_hf_cert <out> <R_tail> <nl> <nh> <den> <K> <I0hex> <I1hex>
 *
 * Inherited header of polya_4d5d_hf_cert.c:
 *
 * Pillar P3: directed-rounding C99 port of the [Per26] high-frequency
 * certifier ([HF-1] rectangles and [HF-2] tail) from the 3D prolate spheroid to the
 * volume-normalized prolate spheroids E_rho in R^d, d = 4 or 5,
 *   E_rho = { z^2/a^2 + |x|^2/b^2 < 1 },  b = rho^{1/d},  a = b^{-(d-1)},  b/a = rho,
 * so mu0 = atanh(rho) and e^2 = 1 - rho^2 are unchanged from 3D.  The order m of the
 * 3D axisymmetric reduction becomes the real order nu = m + (d-3)/2 with multiplicity
 * M_4(nu) = 2 nu (nu = 1/2, 3/2, ...) and M_5(nu) = nu^2 (nu = 1, 2, ...).
 *
 * For each rho strip it certifies Net(rho, R) > 0 on contiguous rectangles
 * [R_start, 320] (lam = R^2) and Net/R^{d-1} > 0 for all R >= 320, giving the
 * high-frequency threshold lam_hi(strip) = R_start^2.
 * a 31st strip (199/200, 1] closes the near-ball seam with the P1 ball transfer;
 * strips 29 = (99/100, 199/200] and 30 = (199/200, 1] both use the 3D [0.99, 1] TV bound (d = 5).
 * (d = 4 only): the TV term uses the 4D certified table polya_4d_tv_table.h
 * (weights 2 nu, err_tv <= X (X I1 + I0) / (4 rho_lo)), produced by polya_4d_tv_cert.c.
 * (d = 4, sub mode): each run strip i0..i1-1 is split into K equal rational
 * sub-strips (the parent TV entry is pointwise in rho, so it holds on every sub-strip);
 * the R cover is extended downward rectangle by rectangle; per sub-strip the split order
 * cap x <= xcap is chosen from {12, 18, 24, 30, 38} (every cap gives a valid bound, the
 * one with the lowest R_start is kept and written to the JSON).
 *
 * Inputs: EPS_R/EPS_A at half-integer orders nu >= 3/2 are [Per26]'s certified Theorem A/B
 * routines evaluated at the exact rational m = nu; the d = 4 row nu = 1/2 is charged by the
 * half-ellipse rectangle count a b R^2/(2 pi).  CONDITIONAL inputs (recorded in the JSON
 * header): the d-dimensional master inequality is
 * ported, not proved (d = 4: derivation written in pass7_4d_master.md, its action-area and
 * Abel steps inherited from [Per26]'s sketch); d = 5: the TV coefficient reuses the 3D I_ub
 * strip bound; the 3D +-m factor 2 is kept on top of M_d(nu) (an overcount, conservative).
 *
 * Arithmetic: FE_UPWARD everywhere, dn_* via negation, libm only under FE_TONEAREST with
 * 64 eps padding, sqrt and b = x^{1/d} self-verified by nextafter loops.
 * Compile: gcc -std=c99 -O2 -fopenmp -frounding-math -fno-fast-math -ffp-contract=off -mno-fma -lm
 * objdump FMA count 0; -O2 output must be byte identical to -O0.
 * Usage: polya_4d5d_hf_cert <d> <out_json> [R_tail]   (R_tail default 320)
 *        polya_4d5d_hf_cert sub <out_json> <R_tail> <i0> <i1> <K> [xcap]  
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

#include "polya_4d5d_hf_eps_c99.h"
/* needle: TV constants supplied at run time (one polya_4d_tv_cert run on [0, rho_max]) */
static double TV_I0_D4[1], TV_I1_D4[1];

static const double PI_LO = 3.141592653589793115997963468544185161590576171875; /* <= pi */
static const double PI_UP = 3.141592653589793560087173318606801331043243408203; /* >= pi */

static inline double up_add(double a, double b) { return a + b; }
static inline double dn_add(double a, double b) { return -((-a) + (-b)); }
static inline double up_sub(double a, double b) { return a - b; }
static inline double dn_sub(double a, double b) { return -(b - a); }
static inline double up_mul(double a, double b) { return a * b; }
static inline double dn_mul(double a, double b) { return -((-a) * b); }
static inline double up_div(double a, double b) { return a / b; }
static inline double dn_div(double a, double b) { return -((-a) / b); }

static inline double up_sqrt(double a) {
    if (a <= 0.0) return 0.0;
    double s = sqrt(a);
    while (dn_mul(s, s) < a) s = nextafter(s, INFINITY);
    return s;
}
static inline double dn_sqrt(double a) {
    if (!(a > 0.0)) return 0.0;
    double s = sqrt(a);
    while (s > 0.0 && up_mul(s, s) > a) s = nextafter(s, 0.0);
    return s;
}

static int D = 4;
#define NSLAB 60
#define NPIECE 8
static int R_TAIL = 320;  /* HF-2 tail radius, optional argv[3] */
static int EXTEND_DOWN = 0; /* sub-strip mode only */
static double XCAP = 38.0;  /* cap on x for the split order; sub mode may raise it (2 XCAP <= NEPS) */
#define NAREA 20000

static inline double ipow_up(double x, int n) { double r = 1.0; for (int i = 0; i < n; i++) r = up_mul(r, x); return r; }
static inline double ipow_dn(double x, int n) { double r = 1.0; for (int i = 0; i < n; i++) r = dn_mul(r, x); return r; }

/* b = x^{1/D}, x in (0, 1]: self-verified upper and lower bounds */
static double b_up(double x) {
    fesetround(FE_TONEAREST);
    double g = pow(x, 1.0 / D);
    fesetround(FE_UPWARD);
    while (ipow_dn(g, D) < x) g = nextafter(g, INFINITY);
    return g;
}
static double b_dn(double x) {
    fesetround(FE_TONEAREST);
    double g = pow(x, 1.0 / D);
    fesetround(FE_UPWARD);
    while (g > 0.0 && ipow_up(g, D) > x) g = nextafter(g, 0.0);
    return g;
}

/* ---------------- interval arithmetic ---------------- */
typedef struct { double lo, hi; } I;
static const I INAN = {NAN, NAN};
static inline I ip(double x) { I r = {x, x}; return r; }
static inline I iv2(double lo, double hi) { I r = {lo, hi}; return r; }
static inline int ibad(I a) { return isnan(a.lo) || isnan(a.hi); }
static inline I iadd(I a, I b) { return iv2(dn_add(a.lo, b.lo), up_add(a.hi, b.hi)); }
static inline I isub(I a, I b) { return iv2(dn_sub(a.lo, b.hi), up_sub(a.hi, b.lo)); }
static I imul(I a, I b) {
    double p[4] = {dn_mul(a.lo, b.lo), dn_mul(a.lo, b.hi), dn_mul(a.hi, b.lo), dn_mul(a.hi, b.hi)};
    double q[4] = {up_mul(a.lo, b.lo), up_mul(a.lo, b.hi), up_mul(a.hi, b.lo), up_mul(a.hi, b.hi)};
    for (int i = 0; i < 4; i++) if (isnan(p[i]) || isnan(q[i])) return INAN;
    double lo = p[0], hi = q[0];
    for (int i = 1; i < 4; i++) { if (p[i] < lo) lo = p[i]; if (q[i] > hi) hi = q[i]; }
    return iv2(lo, hi);
}
static I idiv(I a, I b) {
    if (!(b.lo > 0.0) || ibad(a)) return INAN;
    double p[4] = {dn_div(a.lo, b.lo), dn_div(a.lo, b.hi), dn_div(a.hi, b.lo), dn_div(a.hi, b.hi)};
    double q[4] = {up_div(a.lo, b.lo), up_div(a.lo, b.hi), up_div(a.hi, b.lo), up_div(a.hi, b.hi)};
    for (int i = 0; i < 4; i++) if (isnan(p[i]) || isnan(q[i])) return INAN;
    double lo = p[0], hi = q[0];
    for (int i = 1; i < 4; i++) { if (p[i] < lo) lo = p[i]; if (q[i] > hi) hi = q[i]; }
    return iv2(lo, hi);
}
static I isq(I a) {
    if (ibad(a)) return INAN;
    if (a.lo >= 0.0) return iv2(dn_mul(a.lo, a.lo), up_mul(a.hi, a.hi));
    if (a.hi <= 0.0) return iv2(dn_mul(a.hi, a.hi), up_mul(a.lo, a.lo));
    double h1 = up_mul(a.lo, a.lo), h2 = up_mul(a.hi, a.hi);
    return iv2(0.0, h1 > h2 ? h1 : h2);
}
static I isqrt_(I a) {
    if (ibad(a) || a.hi < 0.0) return INAN;
    return iv2(dn_sqrt(a.lo), up_sqrt(a.hi));
}
static inline double pad_of(double v) { return up_mul(64.0 * DBL_EPSILON, up_add(1.0, fabs(v))); }
static I ilog(I a) {
    if (ibad(a) || !(a.lo > 0.0) || isinf(a.hi)) return INAN;
    fesetround(FE_TONEAREST);
    double l = log(a.lo), h = log(a.hi);
    fesetround(FE_UPWARD);
    return iv2(dn_sub(l, pad_of(l)), up_add(h, pad_of(h)));
}
/* x^p for p > 0 on x >= 0 (monotone increasing) */
static I ipow_pos(I a, double p) {
    if (ibad(a) || a.lo < 0.0 || isinf(a.hi)) return INAN;
    fesetround(FE_TONEAREST);
    double l = pow(a.lo, p), h = pow(a.hi, p);
    fesetround(FE_UPWARD);
    double lo = dn_sub(l, pad_of(l));
    if (lo < 0.0) lo = 0.0;
    return iv2(lo, up_add(h, pad_of(h)));
}
static inline void sinh_cosh_iv(double x, double *sh_lo, double *sh_hi, double *ch_lo, double *ch_hi) {
    if (x <= 0.0) { *sh_lo = 0.0; *sh_hi = 0.0; *ch_lo = 1.0; *ch_hi = 1.0; return; }
    fesetround(FE_TONEAREST);
    double sh = sinh(x), ch = cosh(x);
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
/* sinh, cosh on an interval inside (0, inf) */
static I isinh(I x) {
    if (ibad(x) || !(x.lo > 0.0) || isinf(x.hi)) return INAN;
    double a, b, c, d, e, f, g, h;
    sinh_cosh_iv(x.lo, &a, &b, &c, &d);
    sinh_cosh_iv(x.hi, &e, &f, &g, &h);
    return iv2(a, f);
}
static I icosh(I x) {
    if (ibad(x) || !(x.lo > 0.0) || isinf(x.hi)) return INAN;
    double a, b, c, d, e, f, g, h;
    sinh_cosh_iv(x.lo, &a, &b, &c, &d);
    sinh_cosh_iv(x.hi, &e, &f, &g, &h);
    return iv2(c, h);
}
static inline void sin_cos_iv(double x, double *s_lo, double *s_hi, double *c_lo, double *c_hi) {
    fesetround(FE_TONEAREST);
    double s = sin(x), c = cos(x);
    fesetround(FE_UPWARD);
    const double pad = 64.0 * DBL_EPSILON;
    *s_lo = dn_sub(s, pad); *s_hi = up_add(s, pad);
    if (*s_lo < -1.0) *s_lo = -1.0;
    if (*s_hi > 1.0) *s_hi = 1.0;
    *c_lo = dn_sub(c, pad); *c_hi = up_add(c, pad);
    if (*c_lo < -1.0) *c_lo = -1.0;
    if (*c_hi > 1.0) *c_hi = 1.0;
}
static inline double dmax(double a, double b) { return a > b ? a : b; }
static I IPI(void) { return iv2(PI_LO, PI_UP); }

/* ---------------- strip geometry ---------------- */
typedef struct {
    double rl, rh;                     /* rho_lo (down), rho_hi (up) */
    double b_lb, b_ub, a_lb, a_ub, ab_ub;
    I mu0_lo, mu0_hi;                  /* atanh(rl), atanh(rh) */
    int rh_lt1;
    double area_lb;
    double xcap;                       /* cap on x for the split order (any value is sound) */
} Geo;

static I iatanh_pt(double r) {
    I num = iv2(dn_add(1.0, r), up_add(1.0, r));
    I den = iv2(dn_sub(1.0, r), up_sub(1.0, r));
    I l = ilog(idiv(num, den));
    return imul(ip(0.5), l);
}

static double numin(void) { return D == 4 ? 0.5 : 1.0; }
/* upper bound on multiplicity M_d at order x: d=4: 2x, d=5: x^2 */
static double Mup(double x) { if (x < 0.0) x = 0.0; return D == 4 ? up_mul(2.0, x) : up_mul(x, x); }

/* ---------------- window bootstrap ---------------- */
typedef struct { double bf, wf; } Cand;
static int cmp_cand(const void *p, const void *q) {
    const Cand *a = p, *b = q;
    if (a->bf < b->bf) return -1;
    if (a->bf > b->bf) return 1;
    if (a->wf < b->wf) return -1;
    if (a->wf > b->wf) return 1;
    return 0;
}

static int window_test(const Geo *g, double wf, double Rlo, double Rhi, I m_lo, I m_hi, I first, I cd, double *base_hi) {
    if (!(wf < g->mu0_lo.lo)) return 0;
    I w = ip(wf);
    I x = isub(g->mu0_lo, w);
    if (!(x.lo > 0.0)) return 0;
    I sx = isinh(x);
    I Gh = iadd(first, idiv(imul(isq(m_hi), icosh(x)), imul(sx, isq(sx))));
    I base = ipow_pos(Gh, 2.0 / 3.0);
    I rl = ip(g->rl);
    I P = isub(imul(imul(ip(2.0), rl), icosh(w)), imul(iadd(ip(1.0), isq(rl)), isinh(w)));
    if (!(P.lo > 0.0)) return 0;
    I mterm = ip(0.0);
    if (g->rh_lt1) {
        I y = isub(g->mu0_hi, w);
        if (!(y.lo > 0.0)) return 0;
        mterm = idiv(isq(m_lo), imul(isq(ip(g->rh)), isq(isinh(y))));
    }
    I dstar = imul(imul(isinh(w), P), iadd(isq(imul(ip(g->a_lb), ip(Rlo))), mterm));
    I lhs = imul(cd, base);
    if (ibad(lhs) || ibad(dstar)) return 0;
    if (lhs.hi < dstar.lo) { *base_hi = base.hi; return 1; }
    return 0;
}

static int window_base(const Geo *g, double Rlo, double Rhi, double tlo, double thi, I cd, double *base_hi) {
    I m_lo = imul(imul(ip(tlo), ip(g->b_lb)), ip(Rlo));
    I m_hi = imul(imul(ip(thi), ip(g->b_ub)), ip(Rhi));
    I first = imul(ip(g->ab_ub), isq(ip(Rhi)));
    double W = g->mu0_lo.lo;
    Cand cands[400];
    int nc = 0;
    double grid[400];
    fesetround(FE_TONEAREST);
    double rl = g->rl, rh = g->rh, al = g->a_lb;
    double mlf = m_lo.lo, mhf = m_hi.hi, ff = first.hi, cdf = cd.hi;
    double mu0h = g->rh_lt1 ? 0.5 * log((1 + rh) / (1 - rh)) : 0.0;
    for (int k = 1; k < 400; k++) {
        double wf = W * pow(0.98, k);
        grid[k] = wf;
        double x = W - wf;
        if (x <= 0) continue;
        double sx = sinh(x);
        double basef = pow(ff + mhf * mhf * cosh(x) / (sx * sx * sx), 2.0 / 3.0);
        double P = 2 * rl * cosh(wf) - (1 + rl * rl) * sinh(wf);
        if (P <= 0) continue;
        double mt = 0.0;
        if (g->rh_lt1) { double s2 = sinh(mu0h - wf); mt = mlf * mlf / (rh * rh * s2 * s2); }
        if (cdf * basef < sinh(wf) * P * (al * al * Rlo * Rlo + mt)) {
            cands[nc].bf = basef; cands[nc].wf = wf; nc++;
        }
    }
    fesetround(FE_UPWARD);
    qsort(cands, (size_t)nc, sizeof(Cand), cmp_cand);
    for (int i = 0; i < nc && i < 6; i++) {
        double b;
        if (window_test(g, cands[i].wf, Rlo, Rhi, m_lo, m_hi, first, cd, &b)) { *base_hi = b; return 1; }
    }
    int found = 0;
    double best = 0.0;
    for (int k = 1; k < 400; k++) {
        double b;
        if (window_test(g, grid[k], Rlo, Rhi, m_lo, m_hi, first, cd, &b)) {
            if (!found || b < best) { best = b; found = 1; }
        }
    }
    if (found) *base_hi = best;
    return found;
}

/* ---------------- unconditional companion bound ---------------- */
typedef struct { double k1, k2, wf; } Key;
static int cmp_k1(const void *p, const void *q) {
    const Key *a = p, *b = q;
    if (a->k1 != b->k1) return a->k1 < b->k1 ? -1 : 1;
    if (a->k2 != b->k2) return a->k2 < b->k2 ? -1 : 1;
    if (a->wf != b->wf) return a->wf < b->wf ? -1 : 1;
    return 0;
}
static int cmp_k2(const void *p, const void *q) {
    const Key *a = p, *b = q;
    if (a->k2 != b->k2) return a->k2 < b->k2 ? -1 : 1;
    if (a->k1 != b->k1) return a->k1 < b->k1 ? -1 : 1;
    if (a->wf != b->wf) return a->wf < b->wf ? -1 : 1;
    return 0;
}

static int alt_bound(const Geo *g, double Rhi, double thi, I delta, double *dl_hi, double *it_hi) {
    I m_hi = imul(imul(ip(thi), ip(g->b_ub)), ip(Rhi));
    double W = g->mu0_lo.lo;
    Key sc[400];
    int ns = 0;
    fesetround(FE_TONEAREST);
    double rl = g->rl, rh = g->rh, af = g->a_ub, mf = m_hi.hi, Rf = Rhi, df = delta.hi;
    for (int k = 1; k < 400; k++) {
        double wf = W * pow(0.98, k);
        if (wf >= W) continue;
        double P = 2 * rh * cosh(wf) - (1 + rl * rl) * sinh(wf);
        double s2 = sinh(W - wf);
        double dsf = sinh(wf) * P * (af * af * Rf * Rf + mf * mf / (rl * rl * s2 * s2));
        double t = 3.141592653589793 * df / wf;
        sc[ns].k1 = dsf + t * t;
        sc[ns].k2 = df * dsf + 9.869604401089358 * df * df * df / (3 * wf * wf);
        sc[ns].wf = wf;
        ns++;
    }
    fesetround(FE_UPWARD);
    double pick[6];
    int np = 0;
    qsort(sc, (size_t)ns, sizeof(Key), cmp_k1);
    for (int i = 0; i < ns && i < 3; i++) pick[np++] = sc[i].wf;
    qsort(sc, (size_t)ns, sizeof(Key), cmp_k2);
    for (int i = 0; i < ns && i < 3; i++) {
        int dup = 0;
        for (int j = 0; j < np; j++) if (pick[j] == sc[i].wf) dup = 1;
        if (!dup) pick[np++] = sc[i].wf;
    }
    int found = 0;
    double bd = 0.0, bi = 0.0;
    I PI = IPI();
    for (int i = 0; i < np; i++) {
        double wf = pick[i];
        if (!(wf < g->mu0_lo.lo)) continue;
        I w = ip(wf);
        I y = isub(g->mu0_lo, w);
        if (!(y.lo > 0.0)) continue;
        I rlI = ip(g->rl);
        I P = isub(imul(imul(ip(2.0), ip(g->rh)), icosh(w)), imul(iadd(ip(1.0), isq(rlI)), isinh(w)));
        I inner = iadd(isq(imul(ip(g->a_ub), ip(Rhi))), idiv(isq(m_hi), imul(isq(rlI), isq(isinh(y)))));
        I ds = imul(imul(isinh(w), P), inner);
        I dl = iadd(ds, isq(idiv(imul(PI, delta), w)));
        I it = iadd(imul(delta, ds), idiv(imul(isq(PI), imul(delta, isq(delta))), imul(ip(3.0), isq(w))));
        if (ibad(dl) || ibad(it) || isinf(dl.hi) || isinf(it.hi)) continue;
        if (!found || dl.hi < bd) bd = dl.hi;
        if (!found || it.hi < bi) bi = it.hi;
        found = 1;
    }
    if (!found) return 0;
    *dl_hi = bd; *it_hi = bi;
    return 1;
}

/* ---------------- exact-root T bound ---------------- */
static double K_hi(double m) {
    if (m <= 0.0) return up_div(PI_UP, 2.0);
    double a = 1.0, b = dn_sqrt(dn_sub(1.0, m));
    for (int i = 0; i < 20; i++) {
        double an = dn_div(dn_add(a, b), 2.0);
        double bn = dn_sqrt(dn_mul(a, b));
        a = an; b = bn;
    }
    if (!(b > 0.0)) return INFINITY;
    return up_div(PI_UP, dn_mul(2.0, b));
}

static I X_lb(double L, I C, I m2) {
    I Li = ip(L);
    I s = isqrt_(iadd(isq(isub(Li, C)), imul(imul(ip(4.0), m2), C)));
    return idiv(iadd(iadd(Li, C), s), ip(2.0));
}

static int T_exact(const Geo *g, double Rlo, double Rhi, double tlo, double thi, double dlam, int clamp, double *T) {
    I e2_lo = isub(ip(1.0), isq(ip(g->rh)));
    I e2_hi = isub(ip(1.0), isq(ip(g->rl)));
    I alR2 = isq(imul(ip(g->a_lb), ip(Rlo)));
    I auR2 = isq(imul(ip(g->a_ub), ip(Rhi)));
    I C_lo = imul(e2_lo, alR2), C_hi = imul(e2_hi, auR2);
    I m_lo = imul(imul(ip(tlo), ip(g->b_lb)), ip(Rlo));
    if (clamp && m_lo.lo < numin()) m_lo = ip(numin());
    if (m_lo.lo < 0.0) m_lo = ip(0.0);
    I m2 = isq(m_lo);
    I Lmax_lo = imul(alR2, isub(ip(1.0), imul(e2_hi, isq(ip(thi)))));
    I Lmax_hi = imul(auR2, isub(ip(1.0), imul(e2_lo, isq(ip(tlo)))));
    if (ibad(C_lo) || ibad(C_hi) || ibad(m2) || ibad(Lmax_lo) || ibad(Lmax_hi)) return 0;
    double Lbot = dmax(dmax(dn_sub(Lmax_lo.lo, dlam), m2.lo), 0.0);
    double Ltop = Lmax_hi.hi;
    if (Lbot >= Ltop) Lbot = Ltop;
    double dlo = dn_sub(Ltop, Lbot), dhi = up_sub(Ltop, Lbot);
    double Tmax = 0.0;
    for (int i = 0; i < NPIECE; i++) {
        double Lp_lo = dn_add(Lbot, dn_div(dn_mul(dlo, (double)i), (double)NPIECE));
        double Lp_hi = up_add(Lbot, up_div(up_mul(dhi, (double)(i + 1)), (double)NPIECE));
        I Xl = X_lb(Lp_lo, C_lo, m2);
        if (ibad(Xl) || !(Xl.lo > 0.0)) return 0;
        I XlI = ip(Xl.lo);
        I k2 = idiv(imul(C_hi, isub(ip(Lp_hi), m2)), isq(XlI));
        if (ibad(k2)) return 0;
        double k2hi = k2.hi;
        if (m2.lo > 0.0) {
            double Mx = dmax(Lp_hi, C_hi.hi);
            I q = imul(isqrt_(m2), isqrt_(C_lo));
            I k2b = isub(ip(1.0), idiv(imul(ip(2.0), q), iadd(ip(Mx), q)));
            if (!ibad(k2b) && k2b.hi < k2hi) k2hi = k2b.hi;
        }
        if (k2hi < 0.0) k2hi = 0.0;
        if (!(k2hi < 1.0)) return 0;
        double Kh = K_hi(k2hi);
        double den = dn_mul(PI_LO, dn_sqrt(Xl.lo));
        if (!(den > 0.0) || isinf(Kh)) return 0;
        double t = up_div(Kh, den);
        if (t > Tmax) Tmax = t;
    }
    *T = Tmax;
    return 1;
}

/* slab 0 log-sum: sum over orders nu in (0, M] of T(nu), M = dt b_ub R0 (+1/2 for d = 4) */
static int slab0_logsum(const Geo *g, double R0, double dt, double dlam, double *S) {
    I e2_lo = isub(ip(1.0), isq(ip(g->rh)));
    I e2_hi = isub(ip(1.0), isq(ip(g->rl)));
    I alR2 = isq(imul(ip(g->a_lb), ip(R0)));
    I auR2 = isq(imul(ip(g->a_ub), ip(R0)));
    I C_lo = imul(e2_lo, alR2), C_hi = imul(e2_hi, auR2);
    if (ibad(C_lo) || !(C_lo.lo > 0.0)) return 0;
    I Lmax_lo = imul(alR2, isub(ip(1.0), imul(e2_hi, isq(ip(dt)))));
    double Lmax_hi = auR2.hi;
    double Lbot = dmax(dn_sub(Lmax_lo.lo, dlam), 0.0);
    if (!(Lbot > 0.0)) return 0;
    I Xl = X_lb(Lbot, C_lo, ip(0.0));
    if (ibad(Xl) || !(Xl.lo > 0.0)) return 0;
    double Mx = dmax(Lmax_hi, C_hi.hi);
    double A = up_div(Mx, dn_mul(2.0, dn_sqrt(C_lo.lo)));  /* upper bound for A (G is increasing in A) */
    double Mv = up_mul(up_mul(dt, g->b_ub), R0);
    if (D == 4) Mv = up_add(Mv, 0.5);
    if (!(A > 0.0) || !(Mv > 0.0) || !(Mv <= dn_mul(2.0, A))) return 0;
    I AI = ip(A), MI = ip(Mv), PI = IPI();
    I G = iadd(imul(imul(ip(2.0), AI), ilog(iadd(ip(1.0), idiv(MI, imul(ip(2.0), AI))))),
               imul(MI, ilog(iadd(idiv(AI, MI), ip(0.5)))));
    I Sv = idiv(iadd(idiv(imul(MI, PI), ip(2.0)), idiv(G, ip(2.0))), imul(PI, ip(dn_sqrt(Xl.lo))));
    if (ibad(Sv) || isinf(Sv.hi)) return 0;
    *S = Sv.hi;
    return 1;
}

/* ---------------- bottom strip ---------------- */
static void bot_constants(I delta, I *cy, I *cd) {
    I PI3 = imul(ip(3.0), IPI());
    I d23 = ipow_pos(delta, 2.0 / 3.0);
    *cy = imul(imul(idiv(ip(3.0), ip(5.0)), imul(delta, d23)), ipow_pos(PI3, 2.0 / 3.0));
    *cd = ipow_pos(imul(PI3, delta), 2.0 / 3.0);
}

static int iv_bot_abel_2d(const Geo *g, double Rlo, double Rhi, I delta, double *err) {
    I cy, cd;
    bot_constants(delta, &cy, &cd);
    double MB[NSLAB];
    double dt_up = up_div(1.0, (double)NSLAB);
    for (int j = 0; j < NSLAB; j++) {
        double tlo = dn_div((double)j, (double)NSLAB), thi = up_div((double)(j + 1), (double)NSLAB);
        double mtop = up_mul(up_mul(thi, g->b_ub), Rhi);
        if (mtop < numin()) { MB[j] = 0.0; continue; }
        double base = 0.0, dl = 0.0, it = 0.0;
        int okw = window_base(g, Rlo, Rhi, tlo, thi, cd, &base);
        int oka = alt_bound(g, Rhi, thi, delta, &dl, &it);
        if (!okw && !oka) return 0;
        if (okw) {
            double dw = imul(cd, ip(base)).hi, iw = imul(cy, ip(base)).hi;
            if (!oka || dw < dl) dl = dw;
            if (!oka || iw < it) it = iw;
        }
        double T;
        if (!T_exact(g, Rlo, Rhi, tlo, thi, dl, 1, &T)) return 0;
        MB[j] = up_mul(up_mul(Mup(mtop), it), T);
    }
    double sum = 0.0, tv = 0.0;
    for (int j = 0; j < NSLAB; j++) sum = up_add(sum, MB[j]);
    for (int k = 1; k < NSLAB; k++) { double d = up_sub(MB[k], MB[k - 1]); if (d > 0.0) tv = up_add(tv, d); }
    double e = up_mul(2.0, up_add(up_mul(up_mul(up_mul(g->b_ub, Rhi), dt_up), sum), tv));
    if (D == 4) e = up_add(e, up_mul(2.0, MB[0]));
    if (!isfinite(e)) return 0;
    *err = e;
    return 1;
}

static int bot_tail_R0(const Geo *g, double R0, I delta, double *V) {
    I cy, cd;
    bot_constants(delta, &cy, &cd);
    double dt_up = up_div(1.0, (double)NSLAB);
    double MB[NSLAB];
    int Q[NSLAB];
    MB[0] = 0.0; Q[0] = 1;
    double s0M = 0.0;
    for (int j = 0; j < NSLAB; j++) {
        double tlo = dn_div((double)j, (double)NSLAB), thi = up_div((double)(j + 1), (double)NSLAB);
        double base = 0.0, dl = 0.0, it = 0.0;
        int q;
        if (window_base(g, R0, R0, tlo, thi, cd, &base)) {
            dl = imul(cd, ip(base)).hi; it = imul(cy, ip(base)).hi; q = 1;
        } else {
            if (!alt_bound(g, R0, thi, delta, &dl, &it)) return 0;
            q = 3;
        }
        double T;
        int okT = T_exact(g, R0, R0, tlo, thi, dl, 0, &T);
        if (j == 0) {
            double S, best = INFINITY;
            int any = 0;
            if (slab0_logsum(g, R0, dt_up, dl, &S)) { best = up_mul(it, S); any = 1; }
            if (okT) {
                double cnt = up_mul(up_mul(dt_up, g->b_ub), R0);
                if (D == 4) cnt = up_add(cnt, 0.5);
                double c2 = up_mul(up_mul(it, T), cnt);
                if (!any || c2 < best) best = c2;
                any = 1;
            }
            if (!any) return 0;
            s0M = up_mul(best, Mup(up_mul(up_mul(dt_up, g->b_ub), R0)));
            continue;
        }
        if (!okT) return 0;
        MB[j] = up_mul(up_mul(Mup(up_mul(up_mul(thi, g->b_ub), R0)), it), T);
        Q[j] = q;
    }
    double sum = 0.0, tv = 0.0;
    for (int j = 1; j < NSLAB; j++) sum = up_add(sum, MB[j]);
    for (int k = 1; k < NSLAB; k++) {
        if (Q[k] <= Q[k - 1]) { double d = up_sub(MB[k], MB[k - 1]); if (d > 0.0) tv = up_add(tv, d); }
        else tv = up_add(tv, MB[k]);
    }
    double v = up_add(up_add(s0M, up_mul(up_mul(up_mul(g->b_ub, R0), dt_up), sum)), tv);
    if (!isfinite(v)) return 0;
    *V = v;
    return 1;
}

/* ---------------- area, kappa, split ---------------- */
static double area_lb(const Geo *g) {
    double hdn = dn_div(PI_LO, 2.0 * NAREA);
    double sum = 0.0;
    double bl2 = dn_mul(g->b_lb, g->b_lb), al2 = dn_mul(g->a_lb, g->a_lb);
    for (int k = 0; k < NAREA; k++) {
        double th = dn_mul((double)k, hdn), th1 = dn_mul((double)(k + 1), hdn);
        double w = dn_sub(th1, th);
        double slo, shi, clo, chi;
        sin_cos_iv(th, &slo, &shi, &clo, &chi);
        if (slo < 0.0) slo = 0.0;
        if (clo < 0.0) clo = 0.0;
        double r = ipow_dn(dn_mul(g->b_lb, slo), D - 2);
        double f = dn_mul(r, dn_sqrt(dn_add(dn_mul(bl2, dn_mul(clo, clo)), dn_mul(al2, dn_mul(slo, slo)))));
        sum = dn_add(sum, dn_mul(w, f));
    }
    double sd = (D == 4) ? dn_mul(4.0, PI_LO) : dn_mul(2.0, dn_mul(PI_LO, PI_LO));
    return dn_mul(dn_mul(sd, 2.0), sum);
}

static double kappa_lo(const Geo *g, double er, double ea) {
    I delta = isub(ip(0.25), ip(er));
    I PI = IPI();
    I Cd = (D == 4) ? idiv(ip(1.0), imul(ip(6.0), isq(PI))) : idiv(ip(1.0), imul(ip(32.0), isq(PI)));
    I om = (D == 4) ? idiv(imul(ip(4.0), PI), ip(3.0)) : idiv(isq(PI), ip(2.0));
    I bpow = ip(ipow_up(g->b_ub, D - 1));
    bpow.lo = ipow_dn(g->b_ub, D - 1);
    I inner = isub(imul(delta, ip(g->area_lb)), imul(imul(iadd(ip(0.5), ip(ea)), om), bpow));
    I k = imul(Cd, inner);
    if (ibad(k)) return -1.0;
    return k.lo;
}

/* doubled split order tn = 2 nu_split, or -1 */
static int choose_tn(const Geo *g, double R) {
    double x = dn_mul(g->b_lb, R);
    if (x > g->xcap) x = g->xcap;
    int tn = (int)floor(dn_mul(2.0, x));
    if (D == 4) { if (tn % 2 == 0) tn--; if (tn < 21) return -1; }
    else { if (tn % 2 == 1) tn--; if (tn < 20) return -1; }
    if (tn > NEPS) return -1;
    return tn;
}

/* all R-dependent error terms (upper bounds) except the bottom strip, at R = Rhi */
static double err_nonbot(const Geo *g, int strip, int tn, double Rhi, I delta) {
    double er = EPS_R[tn], ea = EPS_A[tn];
    double X = up_mul(g->b_ub, Rhi);
    double Mmax = Mup(up_add(X, 1.0));
    double aR = up_mul(g->a_ub, Rhi);
    double seam;
    if (D == 4) {
        seam = up_div(up_add(up_div(aR, PI_LO), up_div(up_mul(up_mul(aR, g->b_ub), Rhi), 8.0)), 6.0);
    } else {
        seam = up_div(up_mul(up_mul(up_mul(aR, g->b_ub), g->b_ub), up_mul(Rhi, Rhi)), up_mul(18.0, PI_LO));
    }
    seam = up_add(seam, up_mul(up_mul(up_mul(2.0, delta.hi), aR), Mmax));
    double top_hi = up_mul(up_add(0.5, ea), up_add(0.25, er));
    double top_lo = dn_mul(dn_add(0.5, ea), dn_add(0.25, er));
    double SM;
    if (D == 4) { double t = up_add(X, 0.5); SM = up_mul(t, t); }
    else { double t = up_add(X, 1.0); SM = up_div(up_mul(up_mul(t, t), t), 3.0); }
    double top = up_mul(up_mul(2.0, top_hi), SM);
    double sm = 0.0;
    for (int t = (D == 4 ? 1 : 2); t < tn; t += 2) {
        double er_m = EPS_R[t], ea_m = EPS_A[t];
        double der = dmax(0.0, up_sub(er_m, er));
        double dea = dmax(0.0, up_sub(ea_m, ea));
        double dtop = dmax(0.0, up_sub(up_mul(up_add(0.5, ea_m), up_add(0.25, er_m)), top_lo));
        double Mnu = (D == 4) ? (double)t : up_mul(t / 2.0, t / 2.0);
        double term = up_add(up_add(up_mul(up_mul(2.0, der), aR), up_div(up_mul(up_mul(2.0, dea), X), PI_LO)), up_mul(2.0, dtop));
        sm = up_add(sm, up_mul(Mnu, term));
    }
    double tv;
    if (D == 4) {
        /* exact 4D Abel TV bound (code/polya_4d_tv_cert.c header): weight 2 nu, rows
           nu >= 3/2, err_tv <= (X/(4 rl)) (X I1 + I0), X = b R, I0/I1 from polya_4d_tv_table.h */
        tv = up_div(up_mul(X, up_add(up_mul(X, TV_I1_D4[strip]), TV_I0_D4[strip])), up_mul(4.0, g->rl));
    } else {
        tv = up_div(up_mul(up_mul(up_mul(Mmax, g->b_ub), TV_IUB[strip < NSTRIP ? strip : NSTRIP - 1]), Rhi), up_mul(4.0, g->rl));
    }
    double half = 0.0;
    if (D == 4) {
        /* nu = 1/2 row (4D degree l = 0, weight 1): Dirichlet modes of the half ellipse
           {z^2/a^2 + r^2/b^2 < 1, r > 0} inside the rectangle (-a,a) x (0,b), a plane tile, so
           N_{1/2}(R^2) <= 2ab R^2 / (4 pi).  The ported row bound it replaces is >= 0. */
        half = up_div(up_mul(g->ab_ub, up_mul(Rhi, Rhi)), up_mul(2.0, PI_LO));
    }
    return up_add(up_add(up_add(up_add(seam, top), sm), tv), half);
}

/* Net lower bound on the rectangle [Rlo, Rhi]; returns 1 and *net if computable */
static int eval_rect(const Geo *g, int strip, double Rlo, double Rhi, double *net) {
    int tn = choose_tn(g, Rlo);
    if (tn < 0) return 0;
    if (dn_mul(g->b_lb, Rlo) < tn / 2.0) return 0;
    double er = EPS_R[tn], ea = EPS_A[tn];
    I delta = isub(ip(0.25), ip(er));
    double kap = kappa_lo(g, er, ea);
    if (!(kap > 0.0)) return 0;
    double gain = dn_mul(kap, ipow_dn(Rlo, D - 1));
    double bot;
    if (!iv_bot_abel_2d(g, Rlo, Rhi, delta, &bot)) return 0;
    double e = up_add(err_nonbot(g, strip, tn, Rhi, delta), bot);
    double n = dn_sub(gain, e);
    if (!isfinite(n)) return 0;
    *net = n;
    return 1;
}

static int hf2_tail(const Geo *g, int strip, double *net, int *tn_out) {
    double R0 = (double)R_TAIL;
    int tn = choose_tn(g, R0);
    *tn_out = tn;
    if (tn < 0) return 0;
    double er = EPS_R[tn], ea = EPS_A[tn];
    I delta = isub(ip(0.25), ip(er));
    double kap = kappa_lo(g, er, ea);
    if (!(kap > 0.0)) return 0;
    double Rd = ipow_dn(R0, D - 1);
    double V;
    if (!bot_tail_R0(g, R0, delta, &V)) return 0;
    double e = up_div(up_add(err_nonbot(g, strip, tn, R0, delta), up_mul(2.0, V)), Rd);
    double n = dn_sub(kap, e);
    if (!isfinite(n)) return 0;
    *net = n;
    return n > 0.0;
}

/* scaling tail for R >= R0 = R_TAIL (Lemma 8.6 tail).
   All pieces are evaluated at R0 with tn = choose_tn(g, R0) held fixed; with s = R/R0 >= 1
   each piece is shown in the md to be <= s^3 times its R0 value, so dividing by R^3 the
   R0 value bounds every R >= R0.  Slab 0 is split at t0 = 1/T0_DEN into piece A (rows
   3/2 <= nu <= t0 bR, D_nu <= delta aR) and piece B (t0 < t < dt, one window/alt bound). */
#ifndef T0_DEN
#define T0_DEN 600
#endif
static int slab_MB(const Geo *g, double R0, I delta, I cy, I cd, double tlo, double thi, double mtop, double *MB) {
    double base = 0.0, dl = 0.0, it = 0.0;
    int okw = window_base(g, R0, R0, tlo, thi, cd, &base);
    int oka = alt_bound(g, R0, thi, delta, &dl, &it);
    if (!okw && !oka) return 0;
    if (okw) {
        double dw = imul(cd, ip(base)).hi, iw = imul(cy, ip(base)).hi;
        if (!oka || dw < dl) dl = dw;
        if (!oka || iw < it) it = iw;
    }
    double T;
    if (!T_exact(g, R0, R0, tlo, thi, dl, 0, &T)) return 0;
    *MB = up_mul(up_mul(Mup(mtop), it), T);
    return isfinite(*MB) && *MB >= 0.0;
}

static int bot_tail_scaled(const Geo *g, double R0, I delta, double *V, double *det) {
    I cy, cd;
    bot_constants(delta, &cy, &cd);
    double dt_up = up_div(1.0, (double)NSLAB);
    double bR = up_mul(g->b_ub, R0);
    double MB[NSLAB];
    MB[0] = 0.0;
    for (int j = 1; j < NSLAB; j++) {
        double tlo = dn_div((double)j, (double)NSLAB), thi = up_div((double)(j + 1), (double)NSLAB);
        if (!slab_MB(g, R0, delta, cy, cd, tlo, thi, up_mul(thi, bR), &MB[j])) return 0;
    }
    double sum = 0.0, tv = 0.0;
    for (int j = 1; j < NSLAB; j++) sum = up_add(sum, MB[j]);
    for (int k = 2; k < NSLAB; k++) { double d = up_sub(MB[k], MB[k - 1]); if (d > 0.0) tv = up_add(tv, d); }
    double S1 = up_add(up_add(up_mul(up_mul(bR, dt_up), sum), MB[1]), tv);
    double t0_lo = dn_div(1.0, (double)T0_DEN), t0_hi = up_div(1.0, (double)T0_DEN);
    double MBB;
    if (!slab_MB(g, R0, delta, cy, cd, t0_lo, dt_up, up_mul(dt_up, bR), &MBB)) return 0;
    double B0 = up_mul(MBB, up_add(up_mul(up_sub(dt_up, t0_lo), bR), 1.0));
    double c = up_add(up_mul(t0_hi, bR), 0.5);
    double A0 = up_mul(up_mul(up_mul(delta.hi, g->a_ub), R0), up_mul(c, c));
    double v = up_add(up_add(A0, B0), S1);
    if (!isfinite(v)) return 0;
    det[0] = A0; det[1] = B0; det[2] = S1;
    *V = v;
    return 1;
}

/* det: A0, B0, S1, E0 = err_nonbot(R0), net2 (factor 2 on the bottom piece) */
static int hf2_tail_scaled(const Geo *g, int strip, double *net, int *tn_out, double *det) {
    double R0 = (double)R_TAIL;
    int tn = choose_tn(g, R0);
    *tn_out = tn;
    if (tn < 0) return 0;
    if (dn_mul(g->b_lb, R0) < tn / 2.0) return 0;
    double er = EPS_R[tn], ea = EPS_A[tn];
    I delta = isub(ip(0.25), ip(er));
    double kap = kappa_lo(g, er, ea);
    if (!(kap > 0.0)) return 0;
    double Rd = ipow_dn(R0, D - 1);
    double V;
    if (!bot_tail_scaled(g, R0, delta, &V, det)) return 0;
    double E0 = err_nonbot(g, strip, tn, R0, delta);
    det[3] = E0;
    double n = dn_sub(kap, up_div(up_add(E0, V), Rd));
    det[4] = dn_sub(kap, up_div(up_add(E0, up_mul(2.0, V)), Rd));
    if (!isfinite(n)) return 0;
    *net = n;
    return n > 0.0;
}

/* ---------------- strip driver ---------------- */
#define NRUN (NSTRIP + 1)
typedef struct {
    int ok_hf1, ok_hf2, R_start, rects, tn_split, tn_tail;
    double min_net, hf2_net, xcap, tail[5];
    char note[200];
} Res;

static void run_geo(double rl, double rh, int i, Res *res, double XCAP_RUN);

static void run_strip(int i, Res *res) {
    fesetround(FE_UPWARD);
    double rl, rh;
    /* strips 0..28 as tabulated; 29 = (99/100, 199/200]; 30 = (199/200, 1] (near-ball seam).
       Strips 29 and 30 both lie in the 3D TV strip [99/100, 1] and use TV_IUB[29]. */
    if (i == NRUN - 1) { rl = dn_div(199.0, 200.0); rh = 1.0; }
    else {
        rl = dn_div((double)STRIP_NUM[i], (double)STRIP_DEN[i]);
        if (i == NSTRIP - 1) rh = up_div(199.0, 200.0);
        else rh = up_div((double)STRIP_NUM[i + 1], (double)STRIP_DEN[i + 1]);
    }
    run_geo(rl, rh, i, res, XCAP);
}

/* one rho interval [rl, rh] inside run strip i (TV table entry i is valid on any
   sub-interval: it is applied pointwise in rho with T_rho <= V / rho <= V / rl). */
static void run_geo(double rl, double rh, int i, Res *res, double XCAP_RUN) {
    fesetround(FE_UPWARD);
    Geo g;
    memset(res, 0, sizeof(*res));
    g.rl = rl; g.rh = rh;
    g.b_lb = b_dn(g.rl);
    g.b_ub = b_up(g.rh);
    g.a_ub = up_div(1.0, ipow_dn(g.b_lb, D - 1));
    g.a_lb = dn_div(1.0, ipow_up(g.b_ub, D - 1));
    g.ab_ub = up_div(1.0, ipow_dn(g.b_lb, D - 2));
    g.mu0_lo = iatanh_pt(g.rl);
    g.rh_lt1 = g.rh < 1.0;
    g.mu0_hi = g.rh_lt1 ? iatanh_pt(g.rh) : ip(INFINITY);
    g.area_lb = area_lb(&g);
    g.xcap = XCAP_RUN;
    res->xcap = XCAP_RUN;

    int lo = 35, hi = R_TAIL - 2;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        double n;
        if (dn_mul(g.b_lb, (double)mid) >= 10.0 && eval_rect(&g, i, (double)mid, (double)(mid + 2), &n) && n > 0.0) {
            hi = mid; continue;
        }
        lo = mid + 1;
    }
    res->R_start = lo;
    res->tn_split = choose_tn(&g, (double)lo);
    int cur = lo;
    double mn = 1e300;
    int nr = 0, ok = 1;
    while (cur < R_TAIL) {
        int step = R_TAIL - cur;
        int s12 = (int)(cur * 0.12);
        if (s12 < step) step = s12;
        if (step < 2) step = 2;
        int done = 0;
        while (step >= 1) {
            double n;
            if (eval_rect(&g, i, (double)cur, (double)(cur + step), &n) && n > 0.0) {
                if (n < mn) mn = n;
                cur += step; nr++; done = 1;
                break;
            }
            step /= 2;
        }
        if (!done) { ok = 0; snprintf(res->note, sizeof res->note, "HF-1 cover failed at R=%d", cur); break; }
    }
    if (ok && EXTEND_DOWN) {
        /* extend the certified cover below the bisection start, rectangle by
           rectangle (each rectangle certified independently, so lam_hi = R_start^2 holds). */
        int lo2 = res->R_start;
        while (lo2 > 2) {
            int stepd = (int)(lo2 * 0.06); if (stepd < 1) stepd = 1;
            int got = 0;
            while (stepd >= 1) {
                double n;
                if (eval_rect(&g, i, (double)(lo2 - stepd), (double)lo2, &n) && n > 0.0) {
                    if (n < mn) mn = n;
                    lo2 -= stepd; nr++; got = 1; break;
                }
                stepd /= 2;
            }
            if (!got) break;
        }
        res->R_start = lo2;
        res->tn_split = choose_tn(&g, (double)lo2);
    }
    res->ok_hf1 = ok;
    res->rects = nr;
    res->min_net = mn;
    double hn = 0.0;
    int tt;
    res->ok_hf2 = hf2_tail_scaled(&g, i, &hn, &tt, res->tail);
    res->hf2_net = hn;
    res->tn_tail = tt;
    if (!res->ok_hf2 && res->note[0] == 0) snprintf(res->note, sizeof res->note, "HF-2 tail failed at R0=%d", R_TAIL);
}

static void frac_str(char *buf, size_t n, long num, long den) {
    if (den == 1) snprintf(buf, n, "%ld", num);
    else snprintf(buf, n, "%ld/%ld", num, den);
}

/* term breakdown at one R (upper bounds of each error term, lower bound of the gain) */
static void breakdown(const Geo *g, int strip, double R, FILE *f) {
    int tn = choose_tn(g, R);
    if (tn < 0) { fprintf(f, "\"tn\": -1"); return; }
    double er = EPS_R[tn], ea = EPS_A[tn];
    I delta = isub(ip(0.25), ip(er));
    double kap = kappa_lo(g, er, ea);
    double gain = dn_mul(kap, ipow_dn(R, D - 1));
    double bot = -1.0;
    if (!iv_bot_abel_2d(g, R, R, delta, &bot)) bot = -1.0;
    double X = up_mul(g->b_ub, R), aR = up_mul(g->a_ub, R), Mmax = Mup(up_add(X, 1.0));
    double seam = up_div(up_add(up_div(aR, PI_LO), up_div(up_mul(up_mul(aR, g->b_ub), R), 8.0)), 6.0);
    seam = up_add(seam, up_mul(up_mul(up_mul(2.0, delta.hi), aR), Mmax));
    double t5 = up_add(X, 0.5);
    double top = up_mul(up_mul(2.0, up_mul(up_add(0.5, ea), up_add(0.25, er))), up_mul(t5, t5));
    double tv = up_div(up_mul(X, up_add(up_mul(X, TV_I1_D4[strip]), TV_I0_D4[strip])), up_mul(4.0, g->rl));
    double half = up_div(up_mul(g->ab_ub, up_mul(R, R)), up_mul(2.0, PI_LO));
    double all = err_nonbot(g, strip, tn, R, delta);
    double sm = up_sub(all, up_add(up_add(up_add(seam, top), tv), half));
    fprintf(f, "\"R\": %g, \"x_lb\": %.6g, \"nu_split\": %g, \"eps_r\": %.6g, \"eps_a\": %.6g, \"kappa\": %.6g, \"gain\": %.6g, "
               "\"seam\": %.6g, \"top\": %.6g, \"sm\": %.6g, \"tv\": %.6g, \"half\": %.6g, \"bot\": %.6g",
            R, dn_mul(g->b_lb, R), tn / 2.0, er, ea, kap, gain, seam, top, sm, tv, half, bot);
}

/* sub-strip mode (d = 4): run strips i0..i1-1 each split into K equal rational pieces */
static int sub_main(const char *out, int i0, int i1, int K) {
    int nj = (i1 - i0) * K;
    Res *res = calloc((size_t)nj, sizeof(Res));
    long *nl = calloc((size_t)nj, sizeof(long)), *nh = calloc((size_t)nj, sizeof(long)), *dd = calloc((size_t)nj, sizeof(long));
    int *par = calloc((size_t)nj, sizeof(int));
    for (int j = 0; j < nj; j++) {
        int i = i0 + j / K, k = j % K;
        /* run strip ends as in run_strip: 29 = (99/100, 199/200], 30 = (199/200, 1] */
        long n0 = STRIP_NUM[i], d0 = STRIP_DEN[i], n1, d1;
        if (i == NRUN - 1) { n0 = 199; d0 = 200; n1 = 1; d1 = 1; }
        else if (i == NSTRIP - 1) { n1 = 199; d1 = 200; }
        else { n1 = STRIP_NUM[i + 1]; d1 = STRIP_DEN[i + 1]; }
        dd[j] = d0 * d1 * K;
        nl[j] = n0 * d1 * (K - k) + n1 * d0 * k;
        nh[j] = n0 * d1 * (K - k - 1) + n1 * d0 * (k + 1);
        par[j] = i;
    }
    EXTEND_DOWN = 1;
    #pragma omp parallel for schedule(dynamic, 1)
    for (int j = 0; j < nj; j++) {
        fesetround(FE_UPWARD);
        /* every cap gives a valid certificate; keep the one with the lowest R_start */
        static const double CAPS[5] = {12.0, 18.0, 24.0, 30.0, 38.0};
        int have = 0;
        for (int c = 0; c < 5; c++) {
            Res t;
            run_geo(dn_div((double)nl[j], (double)dd[j]), up_div((double)nh[j], (double)dd[j]), par[j], &t, CAPS[c]);
            if (!(t.ok_hf1 && t.ok_hf2)) continue;
            if (!have || t.R_start < res[j].R_start) { res[j] = t; have = 1; }
        }
        if (!have) run_geo(dn_div((double)nl[j], (double)dd[j]), up_div((double)nh[j], (double)dd[j]), par[j], &res[j], 38.0);
    }
    fesetround(FE_UPWARD);
    FILE *f = fopen(out, "w");
    if (!f) { perror("fopen"); return 2; }
    int all1 = 1, all2 = 1, worst = 0;
    for (int j = 0; j < nj; j++) { all1 &= res[j].ok_hf1; all2 &= res[j].ok_hf2; if (res[j].R_start > worst) worst = res[j].R_start; }
    fprintf(f, "{\n  \"certificate\": \"polya_4d5d_hf_cert_substrip\",\n  \"d\": %d,\n  \"conditional\": true,\n", D);
    fprintf(f, "  \"note\": \"run strips %d..%d split into %d equal rational sub-strips; TV entry of the parent strip; cover extended downward rectangle by rectangle\",\n", i0, i1 - 1, K);
    fprintf(f, "  \"R_tail\": %d,\n  \"xcap\": %g,\n  \"all_hf1_ok\": %s,\n  \"all_hf2_ok\": %s,\n  \"max_lam_hi\": %d,\n  \"sub\": [\n",
            R_TAIL, XCAP, all1 ? "true" : "false", all2 ? "true" : "false", worst * worst);
    for (int j = 0; j < nj; j++) {
        Res *r = &res[j];
        Geo g; memset(&g, 0, sizeof g);
        g.rl = dn_div((double)nl[j], (double)dd[j]); g.rh = up_div((double)nh[j], (double)dd[j]);
        g.b_lb = b_dn(g.rl); g.b_ub = b_up(g.rh);
        g.a_ub = up_div(1.0, ipow_dn(g.b_lb, D - 1)); g.a_lb = dn_div(1.0, ipow_up(g.b_ub, D - 1));
        g.ab_ub = up_div(1.0, ipow_dn(g.b_lb, D - 2));
        g.mu0_lo = iatanh_pt(g.rl); g.rh_lt1 = g.rh < 1.0; g.mu0_hi = g.rh_lt1 ? iatanh_pt(g.rh) : ip(INFINITY);
        g.area_lb = area_lb(&g);
        g.xcap = r->xcap;
        fprintf(f, "    {\"j\": %d, \"parent\": %d, \"rho_lo\": \"%ld/%ld\", \"rho_hi\": \"%ld/%ld\", \"hf1_ok\": %s, \"R_start\": %d, "
                   "\"lam_hi\": %d, \"xcap\": %g, \"rects\": %d, \"min_net\": %.17g, \"hf2_ok\": %s, \"hf2_net\": %.17g, \"note\": \"%s\", \"at_R_start\": {",
                j, par[j], nl[j], dd[j], nh[j], dd[j], r->ok_hf1 ? "true" : "false", r->R_start, r->R_start * r->R_start, r->xcap,
                r->rects, r->ok_hf1 ? r->min_net : 0.0, r->ok_hf2 ? "true" : "false", r->hf2_net, r->note);
        breakdown(&g, par[j], (double)r->R_start, f);
        fprintf(f, "}}%s\n", j + 1 < nj ? "," : "");
    }
    fprintf(f, "  ]\n}\n");
    fclose(f);
    fesetround(FE_TONEAREST);
    printf("sub d=%d strips %d..%d K=%d all_hf1_ok=%d all_hf2_ok=%d max_lam_hi=%d\n", D, i0, i1 - 1, K, all1, all2, worst * worst);
    for (int i = i0; i < i1; i++) {
        int w = 0; for (int k = 0; k < K; k++) if (res[(i - i0) * K + k].R_start > w) w = res[(i - i0) * K + k].R_start;
        printf("  strip %2d max lam_hi over sub = %d\n", i, w * w);
    }
    return 0;
}

/* needle driver (d = 4).
   usage: needle <out_json> <R_tail> <nl> <nh> <den> <K> <I0_hex> <I1_hex>
   covers rho in [nl/den, nh/den] by K equal rational pieces; I0, I1 must come from one
   polya_4d_tv_cert run on an interval [0, r] with r >= nh/den (the TV majorant V is a sup
   over a superset of rho, so it is valid pointwise on every piece; err_tv <= X(X I1 + I0)/(4 rl)).
   Each piece: run_geo over the caps, lowest certified R_start kept, cover extended downward.
   Output per piece: lam_hi = R_start^2 (b = rho^(1/4) normalization) and the needle scale
   x_hi = ceil_up(sqrt(rho_hi) lam_hi) (x = sqrt(rho) lam). */
int main(int argc, char **argv) {
    if (argc != 9) { fprintf(stderr, "usage: %s <out> <R_tail> <nl> <nh> <den> <K> <I0hex> <I1hex>\n", argv[0]); return 2; }
    D = 4; R_TAIL = atoi(argv[2]);
    if (R_TAIL < 40 || R_TAIL > 46000) return 2;  /* keeps R_start^2 < 2^31 */
    long nl0 = atol(argv[3]), nh0 = atol(argv[4]), den = atol(argv[5]);
    int K = atoi(argv[6]);
    if (nl0 < 1 || nh0 <= nl0 || den < nh0 || K < 1 || K > 4000) return 2;
    TV_I0_D4[0] = strtod(argv[7], NULL); TV_I1_D4[0] = strtod(argv[8], NULL);
    if (!(TV_I0_D4[0] > 0.0) || !(TV_I1_D4[0] > 0.0)) return 2;
    Res *res = calloc((size_t)K, sizeof(Res));
    long dd = den * K;
    EXTEND_DOWN = 1;
    #pragma omp parallel for schedule(dynamic, 1)
    for (int k = 0; k < K; k++) {
        fesetround(FE_UPWARD);
        long a = nl0 * K + (nh0 - nl0) * k, b = nl0 * K + (nh0 - nl0) * (k + 1);
        static const double CAPS[5] = {12.0, 18.0, 24.0, 30.0, 38.0};
        int have = 0;
        for (int c = 0; c < 5; c++) {
            Res t;
            run_geo(dn_div((double)a, (double)dd), up_div((double)b, (double)dd), 0, &t, CAPS[c]);
            if (!(t.ok_hf1 && t.ok_hf2)) continue;
            if (!have || t.R_start < res[k].R_start) { res[k] = t; have = 1; }
        }
        if (!have) run_geo(dn_div((double)a, (double)dd), up_div((double)b, (double)dd), 0, &res[k], 38.0);
    }
    fesetround(FE_UPWARD);
    FILE *f = fopen(argv[1], "w");
    if (!f) { perror("fopen"); return 2; }
    int all1 = 1, all2 = 1; double xw = 0.0; long lw = 0;
    double *xh = calloc((size_t)K, sizeof(double));
    for (int k = 0; k < K; k++) {
        long b = nl0 * K + (nh0 - nl0) * (k + 1);
        double lam = (double)res[k].R_start * (double)res[k].R_start;
        xh[k] = ceil(up_mul(sqrt(up_div((double)b, (double)dd)), lam));
        all1 &= res[k].ok_hf1; all2 &= res[k].ok_hf2;
        if (xh[k] > xw) xw = xh[k];
        if ((long)lam > lw) lw = (long)lam;
    }
    fprintf(f, "{\n  \"certificate\": \"polya_4d_needle_hf_cert\",\n  \"d\": 4,\n  \"rho_lo\": \"%ld/%ld\",\n  \"rho_hi\": \"%ld/%ld\",\n  \"K\": %d,\n"
               "  \"tv_I0\": \"%a\",\n  \"tv_I1\": \"%a\",\n  \"R_tail\": %d,\n  \"all_hf1_ok\": %s,\n  \"all_hf2_ok\": %s,\n  \"max_lam_hi\": %ld,\n  \"max_x_hi\": %.0f,\n  \"sub\": [\n",
            nl0, den, nh0, den, K, TV_I0_D4[0], TV_I1_D4[0], R_TAIL, all1 ? "true" : "false", all2 ? "true" : "false", lw, xw);
    for (int k = 0; k < K; k++) {
        long a = nl0 * K + (nh0 - nl0) * k, b = nl0 * K + (nh0 - nl0) * (k + 1);
        Res *r = &res[k];
        fprintf(f, "    {\"k\": %d, \"rho_lo\": \"%ld/%ld\", \"rho_hi\": \"%ld/%ld\", \"hf1_ok\": %s, \"R_start\": %d, \"lam_hi\": %d, \"x_hi\": %.0f, "
                   "\"xcap\": %g, \"rects\": %d, \"min_net\": %.17g, \"hf2_ok\": %s, \"hf2_net\": %.17g, \"hf2_net2\": %.17g, "
                   "\"tail_A0\": %.17g, \"tail_B0\": %.17g, \"tail_S1\": %.17g, \"tail_E0\": %.17g, \"note\": \"%s\"}%s\n",
                k, a, dd, b, dd, r->ok_hf1 ? "true" : "false", r->R_start, r->R_start * r->R_start, xh[k], r->xcap, r->rects,
                r->ok_hf1 ? r->min_net : 0.0, r->ok_hf2 ? "true" : "false", r->hf2_net, r->tail[4],
                r->tail[0], r->tail[1], r->tail[2], r->tail[3], r->note, k + 1 < K ? "," : "");
    }
    fprintf(f, "  ]\n}\n");
    fclose(f);
    fesetround(FE_TONEAREST);
    printf("needle [%ld/%ld, %ld/%ld] K=%d hf1=%d hf2=%d max_lam_hi=%ld max_x_hi=%.0f\n", nl0, den, nh0, den, K, all1, all2, lw, xw);
    for (int k = 0; k < K; k++) printf("  %d R_start=%d x_hi=%.0f hf1=%d hf2=%d hf2_net=%.6g hf2_net2=%.6g %s\n", k, res[k].R_start, xh[k], res[k].ok_hf1, res[k].ok_hf2, res[k].hf2_net, res[k].tail[4], res[k].note);
    return 0;
}
