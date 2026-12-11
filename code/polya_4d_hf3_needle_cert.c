/* polya_4d_hf3_needle_cert.c 
 *
 * Thin-needle tail HF3 for the 4D prolate Polya inequality, uniform in rho in (0, 1/50]
 * and all X = b R >= X0 = 54.7 (x = X^2 >= 2992.09; the P2 mesh covers x <= 3000).
 *
 * Every error term of the 4D template (polya_4d_needle_hf_cert.c: err_nonbot, kappa_lo,
 * iv_bot_abel_2d) is multiplied by s = b / R^3 = rho / X^3.  With b = rho^(1/4), a = b^-3:
 *   kappa_sc = kap b >= (8 delta - 2 (1/2 + ea) rho) / (9 pi)        (area >= (16 pi / 3) / b)
 *   half_sc  = 1 / (2 pi X)
 *   top_sc   = 2 top_hi rho b (1 + 1/(2X))^2 / X  <=  2 top_hi rho (1 + 1/(2X))^2 / X
 *   seam_sc  = (1/pi + X/8) / (6 X^2) + 4 delta (X + 1) / X^2
 *   sm_sc    = sum_{t odd < tn} t (2 der / X^2 + 2 dea rho / (pi X^2) + 2 dtop rho / X^3)
 *   tv_sc    = I1 / (4 X) + I0 / (4 X^2)   (pointwise T_rho <= V / rho, polya_4d_tv_cert.c header)
 *   bot_sc   = 2 [ delta (dt + 1/(2X))^2 + dt sum_j M_j + (M_1 + TV_+(M)) / X ],  M_j = 2 thi_j c_j
 * where c_j bounds the scaled slab product it_sc * T_sc over the rho boxes (dilation-invariant
 * 2D slice; [Per26] hf3_bottom, x = x0).  All terms are non-increasing in X, so X = X0 bounds
 * every X >= X0.  Pass iff kappa_sc - (sum of terms) > 0.
 *
 * Small-argument enclosures (z <= 1/2, Lagrange remainders, no libm):
 *   S(z) = sinh z / z in [1 + z^2/6, 1 + z^2/5],  cosh z in [1 + z^2/2, 1 + 0.6 z^2],
 *   alpha(r) = atanh r / r in [1 + r^2/3, 1 + r^2 / (3 (1 - r^2))]  (r < 1).
 * The omega grid points are exact doubles (fl(k/200)); omega is a free parameter in (0, alpha_lo).
 *
 * Build: gcc -std=c99 -O2 -frounding-math -fno-fast-math -ffp-contract=off -mno-fma
 */
#pragma STDC FENV_ACCESS ON
#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "polya_4d5d_hf_eps_c99.h"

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
static inline double dmax(double a, double b) { return a > b ? a : b; }
static I IPI(void) { return iv2(PI_LO, PI_UP); }

#define NPIECE 8
#define KRHO 6
#define NW 199

static const char *I0_HEX = "0x1.f4c1c4547033fp+0";
static const char *I1_HEX = "0x1.7c3b11256c77ap-1";

/* S(z) at a point z in [0, 1/2]: [1 + z^2/6, 1 + z^2/5] */
static I S_pt(double z) {
    if (z <= 0.0) return ip(1.0);
    if (z > 0.5) return INAN;
    double z2l = dn_mul(z, z), z2h = up_mul(z, z);
    return iv2(dn_add(1.0, dn_div(z2l, 6.0)), up_add(1.0, up_div(z2h, 5.0)));
}
/* cosh at a point z in [0, 1/2]: [1 + z^2/2, 1 + 0.6 z^2] (0.6 >= cosh(1/2)/2) */
static I cosh_pt(double z) {
    if (z <= 0.0) return ip(1.0);
    if (z > 0.5) return INAN;
    double z2l = dn_mul(z, z), z2h = up_mul(z, z);
    return iv2(dn_add(1.0, dn_div(z2l, 2.0)), up_add(1.0, up_mul(0.6, z2h)));
}
/* alpha(r) = atanh(r)/r at a point r in [0, 1/2] */
static I alpha_pt(double r) {
    if (r <= 0.0) return ip(1.0);
    if (r > 0.5) return INAN;
    double r2l = dn_mul(r, r), r2h = up_mul(r, r);
    return iv2(dn_add(1.0, dn_div(r2l, 3.0)), up_add(1.0, up_div(r2h, dn_mul(3.0, dn_sub(1.0, r2h)))));
}

/* AGM upper bound on K(m) */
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

static void bot_constants(I delta, I *cy, I *cd) {
    I PI3 = imul(ip(3.0), IPI());
    I d23 = ipow_pos(delta, 2.0 / 3.0);
    *cy = imul(imul(idiv(ip(3.0), ip(5.0)), imul(delta, d23)), ipow_pos(PI3, 2.0 / 3.0));
    *cd = ipow_pos(imul(PI3, delta), 2.0 / 3.0);
}

static double W[NW];
static int NWU = 0;

/* window: best fac_hi with cd x0^(-1/3) fac < A_lo; returns 0 if none */
static int hf3_window(double rl, double rh, I tl, I th, I cd, I xm, double *fac_out) {
    I al = alpha_pt(rl), ah = alpha_pt(rh);
    double all = al.lo < 1.0 ? 1.0 : al.lo, alh = ah.hi;
    I rlI = ip(rl), rhI = ip(rh);
    int found = 0; double best = 0.0;
    for (int k = 0; k < NWU; k++) {
        double w = W[k];
        if (!(w < all)) continue;
        I wI = ip(w);
        I aml = isub(ip(all), wI), amh = isub(ip(alh), wI);
        double zl = dn_mul(rl, w), zh = up_mul(rh, w);
        double zpl = dn_mul(rl, aml.lo), zph = up_mul(rh, amh.hi);
        I Sz = iv2(S_pt(zl).lo, S_pt(zh).hi);
        I Szp = iv2(S_pt(zpl).lo, S_pt(zph).hi);
        I Ch_zl = cosh_pt(zl), Ch_zph = cosh_pt(zph);
        if (ibad(Sz) || ibad(Szp) || ibad(Ch_zl) || ibad(Ch_zph)) return -1;
        I g = idiv(ip(Ch_zph.hi), imul(imul(aml, isq(aml)), imul(ip(Szp.lo), isq(ip(Szp.lo)))));
        I fac = ipow_pos(iadd(isq(rhI), imul(isq(th), g)), 2.0 / 3.0);
        I br = isub(imul(ip(2.0), ip(Ch_zl.lo)), imul(imul(iadd(ip(1.0), isq(rhI)), wI), ip(Sz.hi)));
        if (ibad(br) || !(br.lo > 0.0)) continue;
        I den = isq(imul(amh, ip(Szp.hi)));
        I A = imul(imul(imul(wI, ip(Sz.lo)), br), iadd(isq(rlI), idiv(isq(tl), den)));
        I lhs = imul(imul(cd, xm), fac);
        if (ibad(A) || ibad(lhs) || ibad(fac)) continue;
        if (lhs.hi < A.lo) {
            if (!found || fac.hi < best) best = fac.hi;
            found = 1;
        }
    }
    if (!found) return 0;
    *fac_out = best;
    return 1;
}

/* alternative: min over omega of dl_hi and it_hi */
static int hf3_alt(double rl, double rh, I tl, I th, I delta, I x0, double *dl_out, double *it_out) {
    (void)tl;
    I al = alpha_pt(rl), ah = alpha_pt(rh);
    double all = al.lo < 1.0 ? 1.0 : al.lo, alh = ah.hi;
    I rlI = ip(rl), rhI = ip(rh), PI2 = isq(IPI());
    int found = 0; double bd = 0.0, bi = 0.0;
    for (int k = 0; k < NWU; k++) {
        double w = W[k];
        if (!(w < all)) continue;
        I wI = ip(w);
        I aml = isub(ip(all), wI), amh = isub(ip(alh), wI);
        double zl = dn_mul(rl, w), zh = up_mul(rh, w);
        double zpl = dn_mul(rl, aml.lo), zph = up_mul(rh, amh.hi);
        I Sz = iv2(S_pt(zl).lo, S_pt(zh).hi);
        I Szp = iv2(S_pt(zpl).lo, S_pt(zph).hi);
        I Ch_zh = cosh_pt(zh);
        if (ibad(Sz) || ibad(Szp) || ibad(Ch_zh)) return -1;
        I br = isub(imul(ip(2.0), ip(Ch_zh.hi)), imul(imul(iadd(ip(1.0), isq(rlI)), wI), ip(Sz.lo)));
        if (ibad(br) || !(br.lo > 0.0)) continue;
        I den = isq(imul(aml, ip(Szp.lo)));
        I A = imul(imul(imul(wI, ip(Sz.hi)), br), iadd(isq(rhI), idiv(isq(th), den)));
        I w2x = imul(isq(wI), x0);
        I dl = iadd(A, idiv(imul(PI2, isq(delta)), w2x));
        I it = iadd(imul(delta, A), idiv(imul(PI2, imul(delta, isq(delta))), imul(ip(3.0), w2x)));
        if (ibad(dl) || ibad(it) || isinf(dl.hi) || isinf(it.hi)) continue;
        if (!found || dl.hi < bd) bd = dl.hi;
        if (!found || it.hi < bi) bi = it.hi;
        found = 1;
    }
    if (!found) return 0;
    *dl_out = bd; *it_out = bi;
    return 1;
}

/* T_sc upper bound over the box and d in [0, min(dl, 1 - tl^2)] */
static int hf3_Tsc(double rl, double rh, I tl, I th, double dl, double *T_out) {
    I rlI = ip(rl), rhI = ip(rh);
    I e2l = isub(ip(1.0), isq(rhI));
    I s_lo = iadd(isq(tl), imul(isq(rlI), isub(ip(1.0), isq(th))));
    I bl = isub(imul(isq(rlI), iadd(ip(1.0), isq(tl))), isq(th));
    I bh = isub(imul(isq(rhI), iadd(ip(1.0), isq(th))), isq(tl));
    I q4 = imul(imul(ip(4.0), isq(tl)), imul(isq(rlI), e2l));
    double dtop = dl;
    double omt = isub(ip(1.0), isq(tl)).hi;
    if (omt < dtop) dtop = omt;
    if (dtop < 0.0) dtop = 0.0;
    I tre = imul(imul(tl, rlI), isqrt_(e2l));
    I an = idiv(imul(ip(2.0), tre), iadd(ip(1.0), tre));
    double Tm = 0.0;
    for (int i = 0; i < NPIECE; i++) {
        double dlo = dn_div(dn_mul(dtop, (double)i), (double)NPIECE);
        double dhi = up_div(up_mul(dtop, (double)(i + 1)), (double)NPIECE);
        if (dlo < 0.0) dlo = 0.0;
        I dist;
        if (dhi < bl.lo) dist = isub(bl, ip(dhi));
        else if (dlo > bh.hi) dist = isub(ip(dlo), bh);
        else dist = ip(0.0);
        if (dist.lo < 0.0) dist = ip(0.0);
        double Dmin = iadd(isq(dist), q4).lo;
        I sD = ip(dn_sqrt(Dmin));
        double eta = isq(rhI).hi;
        double e2 = idiv(imul(imul(ip(2.0), isq(rhI)), ip(dhi)), iadd(iadd(s_lo, ip(dhi)), sD)).hi;
        if (e2 < eta) eta = e2;
        I etaI = ip(eta);
        I n1 = isub(iadd(s_lo, imul(e2l, ip(dlo))), imul(etaI, isub(ip(2.0), etaI)));
        I n2 = isub(sD, imul(isq(rhI), ip(dhi)));
        if (ibad(n1) || ibad(n2) || ibad(an)) return 0;
        double num = n1.lo;
        if (n2.lo > num) num = n2.lo;
        if (an.lo > num) num = an.lo;
        if (!(num > 0.0)) return 0;
        double k2 = up_sub(1.0, num);
        if (!(k2 < 1.0)) return 0;
        if (k2 < 0.0) k2 = 0.0;
        I T = idiv(ip(K_hi(k2)), imul(IPI(), isqrt_(isub(ip(1.0), etaI))));
        if (ibad(T) || isinf(T.hi)) return 0;
        if (T.hi > Tm) Tm = T.hi;
    }
    *T_out = Tm;
    return 1;
}

int main(int argc, char **argv) {
    fesetround(FE_UPWARD);
    double X0 = 54.7;              /* exact double, X0^2 <= 3000 checked below */
    int N = 80, tn = 21;
    if (argc > 1) X0 = strtod(argv[1], NULL);
    if (argc > 2) N = atoi(argv[2]);
    if (argc > 3) tn = atoi(argv[3]);
    if (tn % 2 != 1 || tn < 21 || tn > NEPS || N < 2) { fprintf(stderr, "bad args\n"); return 2; }
    double x0hi = up_mul(X0, X0), x0lo = dn_mul(X0, X0);
    if (!(x0hi <= 3000.0)) { fprintf(stderr, "X0^2 > 3000: no P2 mesh\n"); return 2; }
    if (!(dn_mul(2.0, X0) >= (double)tn)) { fprintf(stderr, "X0 < tn/2\n"); return 2; }
    double I0 = strtod(I0_HEX, NULL), I1 = strtod(I1_HEX, NULL);
    double rm_hi = up_div(1.0, 50.0);
    /* rho_max for the boxes: the exact double >= 1/50 used by polya_4d_tv_cert (0x1.47ae147ae147bp-6) */
    double rm = rm_hi;
    for (int k = 2; k < NW; k++) { double w = k / 200.0; W[NWU++] = w; }

    double er = EPS_R[tn], ea = EPS_A[tn];
    I delta = isub(ip(0.25), ip(er));
    I PI = IPI();
    I X = ip(X0), rho = iv2(0.0, rm_hi);
    I x0 = ip(x0lo);
    I xm = ipow_pos(ip(x0lo), 1.0 / 3.0); xm = idiv(ip(1.0), xm);
    I cy, cd; bot_constants(delta, &cy, &cd);

    /* kappa_sc lower bound */
    I kap = idiv(isub(imul(ip(8.0), delta), imul(imul(ip(2.0), iadd(ip(0.5), ip(ea))), ip(rm_hi))), imul(ip(9.0), PI));
    I half = idiv(ip(1.0), imul(imul(ip(2.0), PI), X));
    double top_hi = up_mul(up_add(0.5, ea), up_add(0.25, er));
    double top_lo = dn_mul(dn_add(0.5, ea), dn_add(0.25, er));
    I q = iadd(ip(1.0), idiv(ip(1.0), imul(ip(2.0), X)));
    I top = idiv(imul(imul(imul(ip(2.0), ip(top_hi)), ip(rm_hi)), isq(q)), X);
    I seam = iadd(idiv(iadd(idiv(ip(1.0), PI), idiv(X, ip(8.0))), imul(ip(6.0), isq(X))),
                  idiv(imul(imul(ip(4.0), delta), iadd(X, ip(1.0))), isq(X)));
    I sm = ip(0.0);
    for (int t = 1; t < tn; t += 2) {
        double der = dmax(0.0, up_sub(EPS_R[t], er));
        double dea = dmax(0.0, up_sub(EPS_A[t], ea));
        double dtp = dmax(0.0, up_sub(up_mul(up_add(0.5, EPS_A[t]), up_add(0.25, EPS_R[t])), top_lo));
        I term = iadd(iadd(idiv(imul(ip(2.0), ip(der)), isq(X)),
                           idiv(imul(imul(ip(2.0), ip(dea)), ip(rm_hi)), imul(PI, isq(X)))),
                      idiv(imul(imul(ip(2.0), ip(dtp)), ip(rm_hi)), imul(X, isq(X))));
        sm = iadd(sm, imul(ip((double)t), term));
    }
    I tv = iadd(idiv(ip(I1), imul(ip(4.0), X)), idiv(ip(I0), imul(ip(4.0), isq(X))));
    (void)rho;

    /* bottom strip */
    double rl[KRHO + 2], rh[KRHO + 2];
    for (int k = 0; k <= KRHO; k++) { rl[k] = dn_div(rm, ldexp(1.0, k + 1)); rh[k] = up_div(rm, ldexp(1.0, k)); }
    rl[KRHO + 1] = 0.0; rh[KRHO + 1] = up_div(rm, ldexp(1.0, KRHO + 1));
    double *M = (double *)calloc((size_t)N, sizeof(double));
    double *C = (double *)calloc((size_t)N, sizeof(double));
    int fail = 0;
    for (int j = 1; j < N; j++) {
        I tl = ip(dn_div((double)j, (double)N)), th = ip(up_div((double)(j + 1), (double)N));
        double cj = 0.0;
        for (int b = 0; b < KRHO + 2; b++) {
            double fac = 0.0, dl = 0.0, it = 0.0;
            int okw = hf3_window(rl[b], rh[b], tl, th, cd, xm, &fac);
            int oka = hf3_alt(rl[b], rh[b], tl, th, delta, x0, &dl, &it);
            if (okw < 0 || oka < 0) { fail = 1; break; }
            if (!okw && !oka) { fprintf(stderr, "no bound slab %d box %d\n", j, b); fail = 1; break; }
            if (okw) {
                double dw = imul(imul(cd, xm), ip(fac)).hi, iw = imul(imul(cy, xm), ip(fac)).hi;
                if (!oka || dw < dl) dl = dw;
                if (!oka || iw < it) it = iw;
            }
            double T;
            if (!hf3_Tsc(rl[b], rh[b], tl, th, dl, &T)) { fprintf(stderr, "T fail slab %d box %d\n", j, b); fail = 1; break; }
            double c = up_mul(it, T);
            if (c > cj) cj = c;
        }
        if (fail) break;
        C[j] = cj;
        M[j] = up_mul(up_mul(2.0, th.hi), cj);
    }
    if (fail) { printf("{\"pass\": false, \"reason\": \"bottom\"}\n"); return 1; }
    double dt = up_div(1.0, (double)N);
    double sumM = 0.0, tvp = 0.0;
    for (int j = 1; j < N; j++) sumM = up_add(sumM, M[j]);
    for (int j = 2; j < N; j++) { double d = up_sub(M[j], M[j - 1]); if (d > 0.0) tvp = up_add(tvp, d); }
    I s0 = imul(delta, isq(iadd(ip(dt), idiv(ip(1.0), imul(ip(2.0), X)))));
    I in = imul(ip(dt), ip(sumM));
    I ab = idiv(iadd(ip(M[1]), ip(tvp)), X);
    I bot = imul(ip(2.0), iadd(iadd(s0, in), ab));
    I err = iadd(iadd(iadd(iadd(iadd(half, top), seam), sm), tv), bot);
    I net = isub(kap, err);
    int pass = !ibad(net) && net.lo > 0.0;

    printf("{\n  \"cert\": \"polya_4d_hf3_needle_cert\",\n  \"rho_range\": \"(0, 1/50]\",\n");
    printf("  \"X0\": \"%a\", \"x0_lo\": \"%a\", \"x0_hi\": \"%a\", \"N_bot\": %d, \"tn\": %d, \"K_rho\": %d, \"npieces\": %d,\n", X0, x0lo, x0hi, N, tn, KRHO, NPIECE);
    printf("  \"I0\": \"%s\", \"I1\": \"%s\",\n", I0_HEX, I1_HEX);
    printf("  \"kappa_sc_lo\": \"%a\",\n", kap.lo);
    printf("  \"half_hi\": \"%a\", \"top_hi\": \"%a\", \"seam_hi\": \"%a\", \"sm_hi\": \"%a\", \"tv_hi\": \"%a\",\n", half.hi, top.hi, seam.hi, sm.hi, tv.hi);
    printf("  \"bot_hi\": \"%a\", \"bot_slab0_hi\": \"%a\", \"bot_int_hi\": \"%a\", \"bot_abel_hi\": \"%a\",\n", bot.hi, up_mul(2.0, s0.hi), up_mul(2.0, in.hi), up_mul(2.0, ab.hi));
    printf("  \"c_j_hi\": [");
    for (int j = 1; j < N; j++) printf("%s\"%a\"", j > 1 ? ", " : "", C[j]);
    printf("],\n");
    printf("  \"net_lo\": \"%a\", \"net_lo_dec\": %.9e,\n  \"pass\": %s\n}\n", net.lo, net.lo, pass ? "true" : "false");
    free(M); free(C);
    return pass ? 0 : 1;
}
