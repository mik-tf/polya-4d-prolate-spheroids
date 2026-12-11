/*
 * polya_4d_lemma36_riccati_cert.c
 *
 * Standalone outward-rounded C99 certificate for Lemma 3.6 of [Per26]
 * (discrete Riccati lower bound for the Airy matching rate), valid for every
 * real order m >= 1 (so every half-integer nu >= 3/2 in 4D and every real
 * nu >= 1 in 3D).  It replaces the mpmath reference
 * polya_3d_prolate_lemmas12_cert.py by a libm-free C99 program.
 *
 * Theorem (comparison, proof in the written proofs, section L36):
 *   rho' = P(S_max - u; eps) - rho^2 on [0, S_max], rho(0) >= 0.
 *   Let r be piecewise linear, r(0) = 0, with on each slab [u_i, u_{i+1}]
 *     (r_{i+1} - r_i)/h <= min_slab P(.; eps_hi) - max(r_i, r_{i+1})^2.
 *   Then r' <= P - r^2 a.e.; w = rho - r obeys w' >= -(rho + r) w, w(0) >= 0,
 *   so w >= 0 (Gronwall), i.e. rho(S_max) >= r(S_max).  P is decreasing in
 *   eps, so the bound holds for every eps <= eps_hi in the bin.
 *   alpha >= rho_lb(eps_hi) + eps_lo/10 (Robin curvature term >= eps/10).
 *   lead(alpha) = atan(b/a)/pi, a = pi(Bi'(0) + Bi(0) alpha) > 0,
 *   b = pi(-Ai'(0) - Ai(0) alpha); d(b/a)/d alpha = -W/a^2 < 0 with
 *   W = Ai Bi' - Ai' Bi = 1/pi, so lead is decreasing in alpha and the lower
 *   bound of alpha gives an upper bound of lead.
 *
 * Profiles (slab minimum at an endpoint, both are unimodal in x = eps sig):
 *   Bessel:  P = (e^{-x} - e^{-2x})/eps.
 *   Prolate: P = min(g(e^{-x}), g((1 + x/2)^{-2}))/eps, g(r) = r - r^2.
 *   B2 (angular, s0 <= s_hi, a in [a_lo, a_hi]):
 *     P >= f1 f2 f3, f1 = a_lo tanh(s sig_lo/a_lo)/s, f2 = 1 + tanh(s sig_lo/a_hi)/(2s)
 *     (f2 = 1 on the tail a >= 15), f3 = (1 - th^2)/(1 + s th)^4,
 *     th = tanh(s sig_hi/a_lo), s = s_hi.
 *
 * Elementary functions, all from + - * / sqrt with directed rounding:
 *   exp(x), x >= 0: exp(x) = exp(x/2^k)^(2^k), x/2^k <= 1/2 (exact scaling),
 *     Taylor with 30 terms, tail <= 2 y^30/30!; exp(-x) = 1/exp(x).
 *   tanh(x) = 1 - 2/(e^{2x} + 1) (increasing, by endpoints).
 *   atan(x), |x| <= 0.9: alternating series, 220 terms, tail <= |x|^441/441.
 *   n-th roots: libm pow only proposes a candidate, which nextafter steps
 *     until up_pow/dn_pow verifies it.
 *   Gamma(1/3) without log: Gamma(z) = sqrt(2 pi) z^{z-1/2} e^{-z}
 *     exp(sum_{k=1}^{10} B_{2k}/(2k(2k-1) z^{2k-1}) + R), |R| <= |B22|/(22 21 z^21),
 *     z = 91/3, z^{179/6} = z^29 (z^5)^{1/6}, Gamma(1/3) = Gamma(z)/prod_{k<30}(k+1/3);
 *     Gamma(2/3) = 2 pi/(sqrt 3 Gamma(1/3)).
 *
 * Build:
 *   gcc -std=c99 -O0|-O2 -frounding-math -fno-fast-math -ffp-contract=off \
 *       -mno-fma polya_4d_lemma36_riccati_cert.c -lm
 * The -O0 and -O2 outputs must be bit-identical and objdump must show 0 FMA.
 *
 * Signed-by: mik-tf <mik-tf@noreply.invalid>
 */
#include <stdio.h>
#include <math.h>
#include <fenv.h>
#include <stdlib.h>
#pragma STDC FENV_ACCESS ON

static inline double dn_add(double a, double b) { return -((-a) + (-b)); }
static inline double dn_sub(double a, double b) { return -(b - a); }
static inline double dn_mul(double a, double b) { return -((-a) * b); }
static inline double dn_div(double a, double b) { return -((-a) / b); }
static inline double up_add(double a, double b) { return a + b; }
static inline double up_sub(double a, double b) { return a - b; }
static inline double up_mul(double a, double b) { return a * b; }
static inline double up_div(double a, double b) { return a / b; }
static double dn_sqrt(double a) {
    if (!(a > 0.0)) return 0.0;
    double s = sqrt(a);
    while (s > 0.0 && up_mul(s, s) > a) s = nextafter(s, 0.0);
    return s;
}
static double up_sqrt(double a) {
    if (!(a > 0.0)) return 0.0;
    double s = sqrt(a);
    while (dn_mul(s, s) < a) s = nextafter(s, INFINITY);
    return s;
}
static double mn(double a, double b) { return a < b ? a : b; }
static double mx(double a, double b) { return a > b ? a : b; }

typedef struct { double lo, hi; } I;
static I ipt(double x) { I r = {x, x}; return r; }
static I imk(double lo, double hi) { I r = {lo, hi}; return r; }
static I iadd(I a, I b) { I r = {dn_add(a.lo, b.lo), up_add(a.hi, b.hi)}; return r; }
static I isub(I a, I b) { I r = {dn_sub(a.lo, b.hi), up_sub(a.hi, b.lo)}; return r; }
static I ineg(I a) { I r = {-a.hi, -a.lo}; return r; }
static I imul(I a, I b) {
    I r;
    r.lo = mn(mn(dn_mul(a.lo, b.lo), dn_mul(a.lo, b.hi)), mn(dn_mul(a.hi, b.lo), dn_mul(a.hi, b.hi)));
    r.hi = mx(mx(up_mul(a.lo, b.lo), up_mul(a.lo, b.hi)), mx(up_mul(a.hi, b.lo), up_mul(a.hi, b.hi)));
    return r;
}

static int g_fail = 0;
static void req(int ok, const char *what) {
    if (!ok) { fprintf(stderr, "FAIL: %s\n", what); g_fail = 1; }
}
/* a / b with b > 0 */
static I idiv(I a, I b) {
    req(b.lo > 0.0, "idiv: denominator positive");
    I r;
    r.lo = mn(dn_div(a.lo, b.lo), dn_div(a.lo, b.hi));
    r.hi = mx(up_div(a.hi, b.lo), up_div(a.hi, b.hi));
    return r;
}
/* exact integer quotient p/q as an enclosure */
static I ifrac(double p, double q) { return imk(dn_div(p, q), up_div(p, q)); }

static volatile double V_PI_LO = 3.141592653589793115997963468544185161590576171875;
static volatile double V_PI_UP = 3.141592653589793560087173318606801331043243408203;
static I IPI(void) { return imk(V_PI_LO, V_PI_UP); }

/* ---------- exp ---------- */
static double exp_pos_dir(double x, int up) { /* x >= 0 */
    int k = 0;
    double y = x;
    while (y > 0.5) { y = y / 2.0; k++; } /* exact: power-of-two scaling */
    const int NT = 30;
    double s = 0.0, t = 1.0;
    for (int n = 0; n < NT; n++) {
        s = up ? up_add(s, t) : dn_add(s, t);
        t = up ? up_div(up_mul(t, y), (double)(n + 1)) : dn_div(dn_mul(t, y), (double)(n + 1));
    }
    if (up) s = up_add(s, up_mul(2.0, t)); /* t >= y^NT/NT!, tail <= 2 t */
    for (int j = 0; j < k; j++) s = up ? up_mul(s, s) : dn_mul(s, s);
    return s;
}
static double exp_up(double x) { return x >= 0.0 ? exp_pos_dir(x, 1) : up_div(1.0, exp_pos_dir(-x, 0)); }
static double exp_dn(double x) { return x >= 0.0 ? exp_pos_dir(x, 0) : dn_div(1.0, exp_pos_dir(-x, 1)); }
static I iexp(I x) { return imk(exp_dn(x.lo), exp_up(x.hi)); }

/* tanh on x >= 0, increasing: tanh = 1 - 2/(e^{2x}+1) */
static I itanh(I x) {
    req(x.lo >= 0.0, "tanh argument nonnegative");
    double elo = exp_dn(dn_mul(2.0, x.lo)), ehi = exp_up(up_mul(2.0, x.hi));
    double tlo = dn_sub(1.0, up_div(2.0, dn_add(elo, 1.0)));
    double thi = up_sub(1.0, dn_div(2.0, up_add(ehi, 1.0)));
    if (tlo < 0.0) tlo = 0.0;
    return imk(tlo, thi);
}

/* atan at a point x, |x| <= 0.9, as an interval */
static I atan_pt(double x) {
    req(fabs(x) <= 0.9, "atan argument |x| <= 0.9");
    const int NT = 220;
    I xx = ipt(x), x2 = imul(xx, xx), p = xx, s = ipt(0.0);
    for (int n = 0; n < NT; n++) {
        I term = imk(dn_div(p.lo, (double)(2 * n + 1)), up_div(p.hi, (double)(2 * n + 1)));
        s = (n % 2 == 0) ? iadd(s, term) : isub(s, term);
        p = imul(p, x2);
    }
    double ax = mx(fabs(p.lo), fabs(p.hi));
    double tail = up_div(ax, (double)(2 * NT + 1));
    return imk(dn_sub(s.lo, tail), up_add(s.hi, tail));
}
static I iatan(I x) { return imk(atan_pt(x.lo).lo, atan_pt(x.hi).hi); }

/* positive integer powers and roots */
static double pow_up(double x, int n) { double r = 1.0; for (int i = 0; i < n; i++) r = up_mul(r, x); return r; }
static double pow_dn(double x, int n) { double r = 1.0; for (int i = 0; i < n; i++) r = dn_mul(r, x); return r; }
static I ipow(I x, int n) { return imk(pow_dn(x.lo, n), pow_up(x.hi, n)); } /* x >= 0 */
static double root_dn(double a, int n) {
    double c = pow(a, 1.0 / (double)n); /* candidate only */
    while (pow_up(c, n) > a) c = nextafter(c, 0.0);
    return c;
}
static double root_up(double a, int n) {
    double c = pow(a, 1.0 / (double)n); /* candidate only */
    while (pow_dn(c, n) < a) c = nextafter(c, INFINITY);
    return c;
}
static I iroot(I a, int n) { return imk(root_dn(a.lo, n), root_up(a.hi, n)); }

/* ---------- Gamma(1/3), Airy origin ---------- */
static I G13, G23, AI0, AIP0, BI0, BIP0, ALPHA_AIRY;
static void airy_origin(void) {
    static const double Bn[11] = {1, -1, 1, -1, 5, -691, 7, -3617, 43867, -174611, 854513};
    static const double Bd[11] = {6, 30, 42, 30, 66, 2730, 6, 510, 798, 330, 138};
    I z = ifrac(91.0, 3.0);
    I ser = ipt(0.0);
    for (int k = 1; k <= 10; k++) {
        double D = Bd[k - 1] * (double)(2 * k) * (double)(2 * k - 1); /* exact integer */
        I c = ifrac(Bn[k - 1], D);
        ser = iadd(ser, idiv(c, ipow(z, 2 * k - 1)));
    }
    I rem = idiv(ifrac(Bn[10], 138.0 * 22.0 * 21.0), ipow(z, 21));
    ser = iadd(ser, imk(-rem.hi, rem.hi));
    I twopi = imul(ipt(2.0), IPI());
    I sq2pi = imk(dn_sqrt(twopi.lo), up_sqrt(twopi.hi));
    I zp = imul(ipow(z, 29), iroot(ipow(z, 5), 6));
    I gz = imul(imul(sq2pi, zp), imul(iexp(ineg(z)), iexp(ser)));
    I prod = ipt(1.0);
    for (int k = 0; k < 30; k++) prod = imul(prod, ifrac((double)(3 * k + 1), 3.0));
    G13 = idiv(gz, prod);
    I sq3 = imk(dn_sqrt(3.0), up_sqrt(3.0));
    G23 = idiv(twopi, imul(sq3, G13));
    I r3_16 = iroot(ipt(3.0), 6), r3_13 = iroot(ipt(3.0), 3), r3_23 = iroot(ipt(9.0), 3);
    AI0 = idiv(ipt(1.0), imul(r3_23, G23));
    AIP0 = ineg(idiv(ipt(1.0), imul(r3_13, G13)));
    BI0 = idiv(ipt(1.0), imul(r3_16, G23));
    BIP0 = idiv(r3_16, G13);
    ALPHA_AIRY = idiv(ineg(AIP0), AI0);
}
static I lead_of(I al) {
    I pi = IPI();
    I a = imul(pi, iadd(BIP0, imul(BI0, al)));
    I b = imul(pi, isub(ineg(AIP0), imul(AI0, al)));
    req(a.lo > 0.0, "lead: a > 0");
    I q = idiv(b, a);
    I at = iatan(q);
    /* divide by pi (> 0) */
    return idiv(at, pi);
}

/* ---------- Riccati subsolution ---------- */
enum { PROF_BESSEL = 0, PROF_PROLATE = 1, PROF_B2 = 2 };
typedef struct { int prof; I eps; I alo, ahi; int has_ahi; I s; } Prof;

static double g_backoffs = 0;
static double fmin_bessel_at(I x) { /* lower bound of e^{-x} - e^{-2x} */
    I E = iexp(ineg(x));
    return isub(E, imul(E, E)).lo;
}
static double fmin_pro2_at(I x) { /* lower bound of rr - rr^2, rr = (1 + x/2)^{-2} */
    I y = iadd(ipt(1.0), imk(dn_div(x.lo, 2.0), up_div(x.hi, 2.0)));
    I rr = idiv(ipt(1.0), imul(y, y));
    return isub(rr, imul(rr, rr)).lo;
}
static double pmin_slab(const Prof *P, I sig_lo, I sig_hi) {
    if (P->prof != PROF_B2) {
        I xl = imul(P->eps, sig_lo), xh = imul(P->eps, sig_hi);
        double f = mn(fmin_bessel_at(xl), fmin_bessel_at(xh));
        if (P->prof == PROF_PROLATE) f = mn(f, mn(fmin_pro2_at(xl), fmin_pro2_at(xh)));
        if (f < 0.0) return dn_div(f, P->eps.lo); /* negative: smallest at smallest eps */
        return dn_div(f, P->eps.hi);
    }
    I s = P->s;
    I th1 = itanh(idiv(imul(s, sig_lo), P->alo));
    I f1 = idiv(imul(P->alo, th1), s);
    I f2 = ipt(1.0);
    if (P->has_ahi) {
        I th2 = itanh(idiv(imul(s, sig_lo), P->ahi));
        f2 = iadd(ipt(1.0), idiv(th2, imul(ipt(2.0), s)));
    }
    I th = itanh(idiv(imul(s, sig_hi), P->alo));
    I num = isub(ipt(1.0), imul(th, th));
    I den = ipow(iadd(ipt(1.0), imul(s, th)), 4);
    I f3 = idiv(num, den);
    return imul(imul(f1, f2), f3).lo;
}
static int slab_ok(double r_cur, double r_next, I h, double pmin) {
    double rm = mx(r_cur, r_next);
    I d = imk(dn_sub(r_next, r_cur), up_sub(r_next, r_cur));
    double lhs_hi = d.hi >= 0.0 ? up_div(d.hi, h.lo) : up_div(d.hi, h.hi);
    double rhs_lo = dn_sub(pmin, up_mul(rm, rm));
    return lhs_hi <= rhs_lo;
}
static double riccati(const Prof *P, double S_max, int N) {
    I h = ifrac(S_max, (double)N);
    double r_cur = 0.0;
    for (int i = 0; i < N; i++) {
        I sig_hi = isub(ipt(S_max), imul(ipt((double)i), h));
        I sig_lo = isub(sig_hi, h);
        if (i == N - 1) sig_lo = ipt(0.0);
        if (sig_lo.lo < 0.0) sig_lo.lo = 0.0;
        if (sig_lo.hi < 0.0) sig_lo.hi = 0.0;
        double pmin = pmin_slab(P, sig_lo, sig_hi);
        /* plain double predictor (candidate only) */
        double rf = r_cur, pf = pmin, hf = h.lo, r_next;
        if (pf >= rf * rf) {
            double disc = 1.0 + 4.0 * hf * (rf + hf * pf);
            r_next = (-1.0 + sqrt(disc)) / (2.0 * hf) - 1e-12;
            if (r_next < r_cur) r_next = r_cur;
        } else {
            r_next = rf + hf * (pf - rf * rf) - 1e-12;
            if (r_next < 0.0) r_next = 0.0;
        }
        if (!slab_ok(r_cur, r_next, h, pmin)) {
            g_backoffs += 1;
            double rm = mx(r_cur, r_next);
            double rhs = dn_sub(pmin, up_mul(rm, rm));
            double step = rhs >= 0.0 ? dn_mul(h.lo, rhs) : dn_mul(h.hi, rhs);
            r_next = dn_sub(dn_add(r_cur, step), 1e-10);
            if (r_next < 0.0) r_next = 0.0;
            req(slab_ok(r_cur, r_next, h, pmin), "Riccati subsolution slab inequality");
        }
        r_cur = r_next;
    }
    return r_cur;
}

/* ---------- output helpers ---------- */
static void pr_lo(const char *key, double x, int comma) {
    fesetround(FE_DOWNWARD);
    printf("  \"%s\": \"%.15f\", \"%s_hex\": \"%a\"%s\n", key, x, key, x, comma ? "," : "");
    fesetround(FE_UPWARD);
}
static void pr_hi(const char *key, double x, int comma) {
    fesetround(FE_UPWARD);
    printf("  \"%s\": \"%.15f\", \"%s_hex\": \"%a\"%s\n", key, x, key, x, comma ? "," : "");
}
static void rec_print(const char *k1, double v1lo, double v1hi, double rho, double alpha, double lead, int first) {
    /* v1lo, v1hi are decimal bin cuts printed with 3 decimals (exact k/1000 or k/100 labels) */
    printf("%s    {\"%s_lo\": \"%.3f\", \"%s_hi\": \"%.3f\", ", first ? "" : ",\n", k1, v1lo, k1, v1hi);
    fesetround(FE_DOWNWARD);
    printf("\"rho_lb\": \"%.15f\", \"alpha_lb\": \"%.15f\", ", rho, alpha);
    fesetround(FE_UPWARD);
    printf("\"lead_ub\": \"%.15f\", \"lead_ub_hex\": \"%a\"}", lead, lead);
}

int main(void) {
    if (fesetround(FE_UPWARD) != 0) { fprintf(stderr, "cannot set FE_UPWARD\n"); return 2; }
    airy_origin();
    req(ALPHA_AIRY.lo > up_div(729011.0, 1e6) && ALPHA_AIRY.hi < dn_div(729012.0, 1e6),
        "alpha_airy in (0.729011, 0.729012)");

    printf("{\n");
    printf("  \"certificate\": \"Lemma 3.6 discrete Riccati lower bound, all real m >= 1\",\n");
    printf("  \"arithmetic\": \"FE_UPWARD, lower bounds by negation, + - * / sqrt only; libm pow only proposes root candidates that are verified\",\n");
    pr_lo("Gamma_1_3_lb", G13.lo, 1); pr_hi("Gamma_1_3_ub", G13.hi, 1);
    pr_lo("Ai0_lb", AI0.lo, 1); pr_hi("Ai0_ub", AI0.hi, 1);
    pr_lo("Aip0_lb", AIP0.lo, 1); pr_hi("Aip0_ub", AIP0.hi, 1);
    pr_lo("Bi0_lb", BI0.lo, 1); pr_hi("Bi0_ub", BI0.hi, 1);
    pr_lo("Bip0_lb", BIP0.lo, 1); pr_hi("Bip0_ub", BIP0.hi, 1);
    pr_lo("alpha_airy_lb", ALPHA_AIRY.lo, 1); pr_hi("alpha_airy_ub", ALPHA_AIRY.hi, 1);

    /* ---- Bessel A (radial, universal profile), cuts in hundredths ---- */
    static const int CB[] = {0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 90, 100,
                             120, 140, 160, 180, 200, 225, 250, 275, 300, 350, 400, 450,
                             500, 600, 700, 800};
    const int NB = (int)(sizeof CB / sizeof CB[0]) - 1;
    static double rhoB[64];
    double bmin_alpha = 1e300, bmax_lead = -1e300;
    printf("  \"bessel_A\": [\n");
    for (int i = 0; i < NB; i++) {
        I ea = ifrac((double)CB[i], 100.0), eb = ifrac((double)CB[i + 1], 100.0);
        Prof P = {PROF_BESSEL, eb, ipt(0), ipt(0), 0, ipt(0)};
        int small = CB[i + 1] <= 100;
        double rho = riccati(&P, small ? 8.0 : 6.0, small ? 800 : 500);
        rhoB[i] = rho;
        double al = dn_add(rho, dn_div(ea.lo, 10.0));
        double ld = lead_of(ipt(al)).hi;
        req(ld <= dn_div(8.0, 100.0), "Bessel A lead <= 0.080");
        if (small) req(ld <= dn_add(dn_div(3.0, 1000.0), dn_mul(dn_div(5.0, 100.0), ea.lo)),
                       "Bessel A lead <= 0.0030 + 0.050 eps_lo");
        if (al < bmin_alpha) bmin_alpha = al;
        if (ld > bmax_lead) bmax_lead = ld;
        rec_print("eps", CB[i] / 100.0, CB[i + 1] / 100.0, rho, al, ld, i == 0);
    }
    printf("\n  ],\n");
    double tailB = lead_of(ifrac(8.0, 10.0)).hi;
    req(tailB < 0.0, "Bessel tail lead(0.8) < 0");
    printf("  \"bessel_A_bins\": %d,\n", NB);
    pr_lo("bessel_A_min_alpha_lb", bmin_alpha, 1);
    pr_hi("bessel_A_max_lead_ub", bmax_lead, 1);
    pr_hi("bessel_A_tail_lead_ub", tailB, 1);

    /* ---- Prolate A (radial, prolate profile), cuts in thousandths ---- */
    static int CP[256];
    int np = 0;
    for (int k = 0; k < 200; k += 5) CP[np++] = k;
    for (int k = 200; k < 1000; k += 10) CP[np++] = k;
    for (int k = 1000; k < 3000; k += 50) CP[np++] = k;
    for (int k = 3000; k < 8000; k += 100) CP[np++] = k;
    CP[np++] = 8000;
    const int NPB = np - 1;
    req(NPB == 210, "prolate A has 210 bins");
    req(CP[0] == 0 && CP[NPB] == 8000, "prolate A covers [0, 8]");
    for (int i = 0; i < NPB; i++) req(CP[i] < CP[i + 1], "prolate A contiguous increasing cuts");
    double pmin_alpha = 1e300, pmax_lead = -1e300;
    printf("  \"prolate_A\": [\n");
    for (int i = 0; i < NPB; i++) {
        I ea = ifrac((double)CP[i], 1000.0), eb = ifrac((double)CP[i + 1], 1000.0);
        Prof P = {PROF_PROLATE, eb, ipt(0), ipt(0), 0, ipt(0)};
        int small = CP[i + 1] <= 1000;
        double rho = riccati(&P, small ? 8.0 : 6.0, small ? 3200 : 1600);
        double al = dn_add(rho, dn_div(ea.lo, 10.0));
        double ld = lead_of(ipt(al)).hi;
        req(ld < dn_div(8.0, 100.0), "prolate A lead < 0.08");
        if (al < pmin_alpha) pmin_alpha = al;
        if (ld > pmax_lead) pmax_lead = ld;
        rec_print("eps", CP[i] / 1000.0, CP[i + 1] / 1000.0, rho, al, ld, i == 0);
    }
    printf("\n  ],\n");
    double tailP = lead_of(ifrac(8.0, 10.0)).hi;
    req(tailP < 0.0, "prolate tail lead(8/10) < 0");
    printf("  \"prolate_A_bins\": %d,\n", NPB);
    pr_lo("prolate_A_min_alpha_lb", pmin_alpha, 1);
    pr_hi("prolate_A_max_lead_ub", pmax_lead, 1);
    pr_hi("prolate_A_tail_lead_ub", tailP, 1);

    /* ---- B1 on t* >= 1/3: lead(rho_lb) over Bessel records with eps_hi <= 2 ---- */
    double b13max = -1e300;
    for (int i = 0; i < NB; i++) if (CB[i + 1] <= 200) {
        double ld = lead_of(ipt(rhoB[i])).hi;
        if (ld > b13max) b13max = ld;
    }
    pr_hi("B1_t_ge_1_3_max_half_lead_ub", b13max, 1);
    /* ---- B1 on t* >= 1/8: alpha = rho - (sqrt2/16) eps_hi, eps_hi <= 1.4 ---- */
    double b18max = -1e300, b18minal = 1e300;
    double sq2_16 = up_div(up_sqrt(2.0), 16.0);
    for (int i = 0; i < NB; i++) if (CB[i + 1] <= 140) {
        double eb_hi = up_div((double)CB[i + 1], 100.0);
        double al = dn_sub(rhoB[i], up_mul(sq2_16, eb_hi));
        req(al > 0.0, "B1_1_8 alpha > 0");
        double ld = lead_of(ipt(al)).hi;
        if (ld > b18max) b18max = ld;
        if (al < b18minal) b18minal = al;
    }
    pr_lo("B1_t_ge_1_8_min_alpha_lb", b18minal, 1);
    pr_hi("B1_t_ge_1_8_max_half_lead_ub", b18max, 1);

    /* ---- B2 families ---- */
    for (int fam = 0; fam < 2; fam++) {
        static const int A3[] = {135, 150, 180, 220, 270, 330, 400, 500, 650, 850, 1100, 1500};
        static const int A8[] = {180, 220, 270, 330, 400, 500, 650, 850, 1100, 1500};
        const int *AC = fam == 0 ? A3 : A8;
        int na = fam == 0 ? 12 : 10;
        double sq = fam == 0 ? 3.0 : 8.0;
        I s = imk(dn_div(1.0, up_sqrt(sq)), up_div(1.0, dn_sqrt(sq)));
        const char *nm = fam == 0 ? "B2_t_lt_1_3" : "B2_t_le_1_8";
        double maxl = -1e300;
        printf("  \"%s\": [\n", nm);
        for (int j = 0; j < na - 1; j++) {
            I alo = ifrac((double)AC[j], 100.0), ahi = ifrac((double)AC[j + 1], 100.0);
            Prof P = {PROF_B2, ipt(0), alo, ahi, 1, s};
            double rho = riccati(&P, 7.0, 700);
            double al = dn_sub(rho, up_div(1.0, dn_mul(10.0, alo.lo)));
            double ld = lead_of(ipt(al)).hi;
            if (ld > maxl) maxl = ld;
            rec_print("a", AC[j] / 100.0, AC[j + 1] / 100.0, rho, al, ld, j == 0);
        }
        printf("\n  ],\n");
        Prof PT = {PROF_B2, ipt(0), ipt(15.0), ipt(0), 0, s};
        double rt = riccati(&PT, 8.0, 800);
        double alt = dn_sub(rt, up_div(1.0, 150.0));
        double ldt = lead_of(ipt(alt)).hi;
        char key[96];
        snprintf(key, sizeof key, "%s_max_half_lead_ub", nm); pr_hi(key, maxl, 1);
        snprintf(key, sizeof key, "%s_tail_a_ge_15_rho_lb", nm); pr_lo(key, rt, 1);
        snprintf(key, sizeof key, "%s_tail_a_ge_15_half_lead_ub", nm); pr_hi(key, ldt, 1);
    }
    printf("  \"predictor_backoffs\": %.0f,\n", g_backoffs);
    printf("  \"uncovered_regions\": 0,\n");
    printf("  \"PASS\": %s\n", g_fail ? "false" : "true");
    printf("}\n");
    return g_fail ? 1 : 0;
}
