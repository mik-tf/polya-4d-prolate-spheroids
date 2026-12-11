/*
 * polya_4d_lemma35_windows_cert.c
 *
 * Standalone outward-rounded C99 scalar checks for Lemma 3.5 of [Per26]
 * (adaptive comparison windows: Bessel 3.5a, prolate radial 3.5b, angular
 * 3.5c), valid for every real order m >= 1 (every half-integer nu >= 3/2 in
 * 4D and every real nu >= 1 in 3D).  The proofs are analytic and written
 * line by line in the written proofs, section L35; this program
 * certifies the finitely many numerical inequalities those proofs consume
 * and spot-checks the algebraic identities with interval arithmetic.
 *
 * Normalisation (radial): Q = c^2 (s - S)(s + p), p - S = 1 - u, S p = n2,
 *   n2 = m^2/c^2, u = Lambda/c^2 >= m(m+1)/c^2 >= n2 (min-max).
 *   Rate: eps^3 m^2/4 = n2 (1 + S)/(S (S + p)) = n2 (1 + S)/(S^2 + n2) <= 1
 *   iff S >= n2 iff p <= 1, and q(n2) = n2 (n2 - u) <= 0 gives S >= n2.
 *
 * Sections:
 *   A  rate ratio n2(1+S)/(S(S+p)) < 1 on a grid of (n2, u/n2), S closed form,
 *      via 1 - ratio = S (S - n2)/(S^2 + n2) > 0 (no cancellation).
 *   B  radial window: factor slack identity, 1 + k tau <= D <= e^{k tau},
 *      F1 numerator sign, F2 = (y+1)/(2y^4) decreasing, Robin numerator.
 *   C  angular window: U_2 identity, curvature constants, zdot^3 constants.
 *   D  bootstrap R0(t) = [(pi/sqrt2)(1-t)/E(t)]^{2/3}, E(t) by an upper
 *      left Riemann sum (integrand decreasing in u), N = 4096; R0 is
 *      decreasing in t so R0(t) >= R0(1/8) on t <= 1/8, R0(1/3) on t <= 1/3.
 *   E  consumers: a >= R0 I^{2/3} >= 1.80 (t <= 1/8) and >= 1.35 (t <= 1/3),
 *      with the I_theta floors of the Lemma 3.7 certificate.
 *
 * Build:
 *   gcc -std=c99 -O0|-O2 -frounding-math -fno-fast-math -ffp-contract=off \
 *       -mno-fma polya_4d_lemma35_windows_cert.c -lm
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

static I isqrt(I a) { return imk(dn_sqrt(a.lo), up_sqrt(a.hi)); }
static int contains0(I a) { return a.lo <= 0.0 && a.hi >= 0.0; }

/* ---------- A: rate ---------- */
static I S_of(I n2, I u) {
    I one = ipt(1.0), two = ipt(2.0), four = ipt(4.0);
    if (u.lo >= 1.0) {
        I um = isub(u, one);
        return idiv(iadd(um, isqrt(iadd(imul(um, um), imul(four, n2)))), two);
    }
    if (u.hi <= 1.0) { /* stable form, no cancellation */
        I om = isub(one, u);
        return idiv(imul(two, n2), iadd(om, isqrt(iadd(imul(om, om), imul(four, n2)))));
    }
    I um = isub(u, one);
    return idiv(iadd(um, isqrt(iadd(imul(um, um), imul(four, n2)))), two);
}

/* E(t) upper bound, left Riemann sum of sqrt((1-v^2)/(1-t v^2)) on [0,1]. */
static double E_up(double t_hi, int N) {
    double sum = 0.0;
    for (int i = 0; i < N; i++) {
        double v = (double)i / (double)N;            /* exact */
        double v2lo = dn_mul(v, v), v2hi = up_mul(v, v);
        double num = up_sub(1.0, v2lo);
        double den = dn_sub(1.0, up_mul(t_hi, v2hi));
        sum = up_add(sum, up_sqrt(up_div(num, den)));
    }
    return up_div(sum, (double)N);
}

static double R0_lo(double t_hi, int N) {
    double e = E_up(t_hi, N);
    double base = dn_div(dn_mul(V_PI_LO, dn_sub(1.0, t_hi)), up_mul(up_sqrt(2.0), e));
    return root_dn(dn_mul(base, base), 3);
}

static double I23_lo(double Ifloor) {
    double I0 = nextafter(Ifloor, 0.0);              /* below the decimal floor */
    return root_dn(dn_mul(I0, I0), 3);
}

int main(void) {
    if (fesetround(FE_UPWARD) != 0) { fprintf(stderr, "fesetround failed\n"); return 2; }
    printf("{\n");
    printf("  \"certificate\": \"polya_4d_lemma35_windows_cert\",\n");
    printf("  \"arithmetic\": \"C99 double, directed rounding, outward intervals, libm only for candidate roots\",\n");

    /* ---- A: rate ---- */
    static const double N2[] = {1e-6, 0.01, 1.0, 2.25, 100.0, 1e6};
    static const double FU[] = {1.0, 1.0001, 2.0, 10.0, 1e6};
    double rmax = -1.0, gmin = 1e300; int eq_ok = 1, npts = 0;
    for (int i = 0; i < 6; i++) for (int j = 0; j < 5; j++) {
        I n2 = ipt(N2[i]);
        I u = imul(n2, ipt(FU[j]));
        I S = S_of(n2, u);
        I p = idiv(n2, S);
        I ratio = idiv(imul(n2, iadd(ipt(1.0), S)), imul(S, iadd(S, p)));
        req(contains0(isub(isub(p, S), isub(ipt(1.0), u))), "A p - S = 1 - u");
        I qn2 = imul(n2, isub(n2, u));
        req(qn2.lo <= 0.0 || FU[j] == 1.0, "A q(n2) <= 0");
        if (FU[j] == 1.0) {
            if (!(ratio.lo <= 1.0 && ratio.hi >= 1.0)) eq_ok = 0;
        } else {
            req(S.lo >= N2[i], "A S >= n2");
            req(p.hi <= 1.0, "A p <= 1");
            /* 1 - ratio = S (S - n2)/(S^2 + n2), evaluated without cancellation */
            I gap = idiv(imul(S, isub(S, n2)), iadd(imul(S, S), n2));
            req(gap.lo > 0.0, "A 1 - ratio > 0");
            if (ratio.lo > rmax) rmax = ratio.lo;
            if (gap.lo < gmin) gmin = gap.lo;
        }
        npts++;
    }
    req(eq_ok, "A equality case encloses 1");
    printf("  \"A_grid_points\": %d,\n", npts);
    pr_lo("A_max_rate_ratio_lo_u_gt_n2", rmax, 1);
    pr_lo("A_min_one_minus_ratio_lb_u_gt_n2", gmin, 1);
    printf("  \"A_equality_u_eq_n2_encloses_1\": %s,\n", eq_ok ? "true" : "false");

    /* ---- B: radial window ---- */
    {
        int nb = 0;
        static const double SV[] = {1e-3, 0.5, 1.0, 7.0, 1e4};
        static const double BV[] = {0.0, 0.3, 1.0};
        static const double XV[] = {0.0, 0.25, 0.5, 0.9, 1.0};
        for (int a = 0; a < 5; a++) for (int b = 0; b < 3; b++) for (int c = 0; c < 5; c++) {
            I S = ipt(SV[a]), B = ipt(BV[b]), X = ipt(XV[c]), one = ipt(1.0);
            I lhs = isub(imul(iadd(imul(S, X), B), iadd(S, one)), imul(imul(X, iadd(S, B)), iadd(imul(S, X), one)));
            I omx = isub(one, X);
            I rhs = iadd(iadd(imul(imul(imul(S, S), X), omx), imul(imul(B, S), isub(one, imul(X, X)))), imul(B, omx));
            req(contains0(isub(lhs, rhs)), "B slack identity");
            req(rhs.lo >= 0.0, "B slack >= 0");
            nb++;
        }
        printf("  \"B_slack_identity_points\": %d,\n", nb);
        static const double KV[] = {1.0001, 1.5, 10.0, 1e3};
        static const double TV[] = {1e-3, 0.1, 1.0, 5.0};
        double dmin = 1e300;
        for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) {
            I k = ipt(KV[a]), t = ipt(TV[b]);
            I ep = iexp(t), em = idiv(ipt(1.0), ep);
            I ch = idiv(iadd(ep, em), ipt(2.0)), sh = idiv(isub(ep, em), ipt(2.0));
            I D = iadd(ch, imul(k, sh));
            I lo = iadd(ipt(1.0), imul(k, t));
            I hi = iexp(imul(k, t));
            req(lo.hi < D.lo, "B 1 + k tau < D");
            req(D.hi < hi.lo, "B D < e^{k tau}");
            double g = dn_sub(D.lo, lo.hi); if (g < dmin) dmin = g;
            g = dn_sub(hi.lo, D.hi); if (g < dmin) dmin = g;
        }
        pr_lo("B_D_bounds_min_gap_lb", dmin, 1);
        static const double XF[] = {1e-3, 0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 20.0, 50.0};
        double fmax = -1e300;
        for (int a = 0; a < 9; a++) {
            I x = ipt(XF[a]);
            I v = isub(iadd(imul(ipt(2.0), x), ipt(1.0)), imul(iadd(x, ipt(1.0)), iexp(x)));
            req(v.hi < 0.0, "B F1 numerator < 0");
            if (v.hi > fmax) fmax = v.hi;
        }
        pr_hi("B_F1_numerator_max_ub", fmax, 1);
        double prev_lo = 1e300; int f2ok = 1;
        for (int a = 0; a <= 400; a++) {
            I x = ifrac((double)a, 20.0);
            I y = iadd(ipt(1.0), idiv(x, ipt(2.0)));
            I f2 = idiv(iadd(y, ipt(1.0)), imul(ipt(2.0), ipow(y, 4)));
            if (a > 0 && !(f2.hi < prev_lo)) f2ok = 0;
            prev_lo = f2.lo;
        }
        req(f2ok, "B F2 decreasing on grid");
        printf("  \"B_F2_decreasing_grid_0_to_20\": %s,\n", f2ok ? "true" : "false");
        double rmin = 1e300; int rok = 1;
        for (int a = 0; a < 5; a++) for (int b = 0; b < 3; b++) {
            I s = ipt(SV[a]), p = ipt(BV[b] + 0.5);
            I num = iadd(imul(s, iadd(s, p)), imul(imul(ipt(2.0), iadd(p, imul(ipt(3.0), s))), iadd(s, ipt(1.0))));
            I dif = isub(num, imul(imul(ipt(2.0), iadd(ipt(1.0), s)), iadd(s, p)));
            I closed = imul(s, iadd(iadd(imul(ipt(5.0), s), p), ipt(4.0)));
            if (!contains0(isub(dif, closed))) rok = 0;
            if (!(closed.lo > 0.0)) rok = 0;
            if (closed.lo < rmin) rmin = closed.lo;
        }
        req(rok, "B Robin numerator = S(5S+p+4) > 0");
        printf("  \"B_robin_numerator_identity\": %s,\n", rok ? "true" : "false");
    }

    /* ---- C: angular window ---- */
    {
        int uok = 1;
        for (int a = 1; a <= 60; a++) {
            I x = ifrac((double)a, 10.0);
            I th = itanh(x);
            I lhs = idiv(imul(th, isub(ipt(1.0), th)), imul(iadd(ipt(1.0), th), iadd(ipt(1.0), th)));
            I q = idiv(ipt(1.0), iexp(imul(ipt(2.0), x)));
            I rhs = idiv(isub(q, imul(q, q)), ipt(2.0));
            if (!contains0(isub(lhs, rhs))) uok = 0;
        }
        req(uok, "C U_2 identity");
        printf("  \"C_U2_identity_grid\": %s,\n", uok ? "true" : "false");
        I s8 = isqrt(ipt(8.0)), s2 = isqrt(ipt(2.0)), s3 = isqrt(ipt(3.0));
        I kap = imul(ifrac(-5.0, 8.0), s8);
        I z = iadd(idiv(kap, ipt(20.0)), idiv(s2, ipt(16.0)));
        req(contains0(z), "C kappa(1/8)/20 = -sqrt2/16");
        I tw7 = isub(idiv(ipt(2.0), s8), ifrac(2.0, 7.0));
        req(tw7.lo > 0.0, "C 2/sqrt8 >= 2/7");
        req(dn_div(2.0, s3.hi) > 1.15, "C 2/sqrt3 > 1.15");
        I t13 = ifrac(1.0, 3.0);
        I k13 = isub(imul(ipt(3.0), t13), ipt(1.0));
        req(k13.lo >= -1e-15 && k13.hi <= 1e-15, "C kappa(1/3) = 0");
        req(up_div(1.0, dn_mul(10.0, 15.0)) <= up_div(1.0, 150.0), "C 1/(10 15) = 1/150");
        printf("  \"C_curvature_constants\": %s,\n", g_fail ? "false" : "true");
    }

    /* ---- D: bootstrap R0 ---- */
    double t8 = up_div(1.0, 8.0), t3 = up_div(1.0, 3.0);
    double E8 = E_up(t8, 4096), E3 = E_up(t3, 4096);
    double R8 = R0_lo(t8, 4096), R3 = R0_lo(t3, 4096);
    req(R8 > 1.80, "D R0(1/8) > 1.80");
    req(R3 > 1.47, "D R0(1/3) > 1.47");
    req(R8 >= dn_mul(2.0, dn_sub(1.0, t8)) && R3 >= dn_mul(2.0, dn_sub(1.0, t3)), "D R0 >= 2(1-t)");
    pr_hi("D_E_1_8_ub", E8, 1);
    pr_hi("D_E_1_3_ub", E3, 1);
    pr_lo("D_R0_1_8_lb", R8, 1);
    pr_lo("D_R0_1_3_lb", R3, 1);

    /* ---- E: consumers ---- */
    {
        double i18p = I23_lo(1.09519428498934418), i13p = I23_lo(1.03203122518685781);
        double i18c = I23_lo(1.099921171274), i13c = I23_lo(1.039208065619);
        req(dn_mul(1.75, i18p) >= 1.8, "E (7/4) I18^{2/3} >= 1.8 (paper)");
        req(dn_mul(1.73, i18p) >= 1.8, "E 1.73 I18^{2/3} >= 1.8 (paper)");
        req(dn_mul(dn_div(4.0, 3.0), i13p) >= 1.35, "E (4/3) I13^{2/3} >= 1.35 (paper)");
        req(dn_mul(1.73, i18c) >= 1.8, "E 1.73 I18^{2/3} >= 1.8 (L37)");
        req(dn_mul(dn_div(4.0, 3.0), i13c) >= 1.35, "E (4/3) I13^{2/3} >= 1.35 (L37)");
        double a8 = dn_mul(R8, i18c), a3 = dn_mul(R3, i13c);
        req(a8 >= 1.80, "E a >= R0(1/8) I^{2/3} >= 1.80");
        req(a3 >= 1.35, "E a >= R0(1/3) I^{2/3} >= 1.35");
        pr_lo("E_a_min_t_le_1_8_lb", a8, 1);
        pr_lo("E_a_min_t_le_1_3_lb", a3, 1);
    }
    printf("  \"PASS\": %s\n", g_fail ? "false" : "true");
    printf("}\n");
    return g_fail ? 1 : 0;
}
