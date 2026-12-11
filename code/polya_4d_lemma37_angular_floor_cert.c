/*
 * polya_4d_lemma37_angular_floor_cert.c
 *
 * Standalone outward-rounded C99 certificate for Lemma 3.7 of [Per26]
 * (angular action floor), valid for every real m > 0, every c >= 0 and
 * every angular index k >= 1.  In particular it covers all half-integer
 * orders nu >= 3/2 (4D) and all real nu >= 1 (3D).
 *
 * The proof (written out in the written proofs, section L37):
 *   x = artanh(eta) turns the angular equation into S'' + F S = 0 with
 *   F = (Lambda - c^2 eta^2)(1 - eta^2) - m^2 = F(0)(1 - s^2)(1 - sigma t* s^2),
 *   s = eta/eta*, sigma in [0,1).  Put a := x* sqrt(F(0)), x* = artanh(eta*).
 *   (i)   For k >= 1 the eigenfunction yields a nonzero H^1 trial phi on
 *         [0,1] with phi(0) = 0 and int_0^1 phi'^2 - a^2 (1-u^2) phi^2 <= 0.
 *   (ii)  Picone with v'' + A^2 (1-u^2) v = 0, v(0)=0, v'(0)=1, and
 *         v > 0 on (0,1] (Sturm vs sin(Au), needs pi/A > 1) and v'(1;A) > 0
 *         make that form positive whenever a <= A.  So a > A.
 *   (iii) I_theta = (2/pi) a J(t*,sigma), J(t,sigma) >= J(t,1) =
 *         [sqrt t / artanh sqrt t] * int_0^1 sqrt((1-s^2)/(1-t s^2)) ds.
 *   CHECK A: A >= 2.262, pi/A > 1, v'(1;A) > 0 (power series, N=40, + tail).
 *   CHECK B: for T in {1/3, 1/8}: min over t in [0,T] of J(t,1) (full cover
 *            by t-slabs, monotone bounds K2(t_lo)/Aser(t_hi)), then
 *            I_lb = (2/pi) A J_lb >= 1.032031 (T = 1/3), >= 1.095194 (T = 1/8).
 *
 * Arithmetic: rounding mode FE_UPWARD throughout; lower bounds by negation.
 * Only + - * / and sqrt (correctly rounded in IEEE 754); no libm elementary
 * function.  Build:
 *   gcc -std=c99 -O0|-O2 -frounding-math -fno-fast-math -ffp-contract=off \
 *       -mno-fma polya_4d_lemma37_angular_floor_cert.c -lm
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
static inline double dn_sqrt(double a) {
    if (!(a > 0.0)) return 0.0;
    double s = sqrt(a);
    while (s > 0.0 && up_mul(s, s) > a) s = nextafter(s, 0.0);
    return s;
}

typedef struct { double lo, hi; } I;
static I ipt(double x) { I r = {x, x}; return r; }
static I iadd(I a, I b) { I r = {dn_add(a.lo, b.lo), up_add(a.hi, b.hi)}; return r; }
static I isub(I a, I b) { I r = {dn_sub(a.lo, b.hi), up_sub(a.hi, b.lo)}; return r; }
static I ineg(I a) { I r = {-a.hi, -a.lo}; return r; }
static double mn4(double a, double b, double c, double d) {
    double m = a; if (b < m) m = b; if (c < m) m = c; if (d < m) m = d; return m;
}
static double mx4(double a, double b, double c, double d) {
    double m = a; if (b > m) m = b; if (c > m) m = c; if (d > m) m = d; return m;
}
static I imul(I a, I b) {
    I r;
    r.lo = mn4(dn_mul(a.lo, b.lo), dn_mul(a.lo, b.hi), dn_mul(a.hi, b.lo), dn_mul(a.hi, b.hi));
    r.hi = mx4(up_mul(a.lo, b.lo), up_mul(a.lo, b.hi), up_mul(a.hi, b.lo), up_mul(a.hi, b.hi));
    return r;
}
static I idiv_pos(I a, double d) { /* d > 0 exact double */
    I r = {dn_div(a.lo, d), up_div(a.hi, d)};
    return r;
}
static double iabs_hi(I a) { double x = fabs(a.lo), y = fabs(a.hi); return x > y ? x : y; }

/* Constants kept volatile so the compiler cannot fold inexact quotients. */
static volatile double V_PI_LO = 3.141592653589793115997963468544185161590576171875;
static volatile double V_PI_UP = 3.141592653589793560087173318606801331043243408203;
static volatile double V_2262 = 2262.0, V_1000 = 1000.0;
static volatile double V_22632 = 22632.0, V_10000 = 10000.0;
static volatile double V_ONE = 1.0, V_THREE = 3.0, V_EIGHT = 8.0;
static volatile double V_TH13 = 1032031.0, V_TH18 = 1095194.0, V_1E6 = 1000000.0;

static int g_fail = 0;
static void req(int ok, const char *what) {
    if (!ok) { fprintf(stderr, "FAIL: %s\n", what); g_fail = 1; }
}

/* Print a lower bound (rounded toward -inf) and an upper bound (toward +inf). */
static void pr_lo(const char *key, double x, int comma) {
    fesetround(FE_DOWNWARD);
    printf("  \"%s\": \"%.12f\", \"%s_hex\": \"%a\"%s\n", key, x, key, x, comma ? "," : "");
    fesetround(FE_UPWARD);
}
static void pr_hi(const char *key, double x, int comma) {
    fesetround(FE_UPWARD);
    printf("  \"%s\": \"%.12f\", \"%s_hex\": \"%a\"%s\n", key, x, key, x, comma ? "," : "");
}

/* v'(1;A) for v'' + A^2 (1-u^2) v = 0, v(0)=0, v'(0)=1, as an interval.
 * v = sum c_n u^{2n+1}, c_0 = 1, c_{-1} = 0,
 * c_n = -A^2 (c_{n-1} - c_{n-2}) / ((2n+1)(2n)).
 * Tail (n > N): |c_{N+j}| <= M rho^ceil(j/2), rho = 2A^2/((2N+2)(2N+3)),
 * so sum_{j>=1} (2N+2j+1)|c_{N+j}| <= M [4N rho/(1-rho) + 8 rho/(1-rho)^2]. */
static I vprime1(double A, int N, double *tail_out) {
    I A2 = imul(ipt(A), ipt(A));
    I cm2 = ipt(0.0), cm1 = ipt(1.0), sum = ipt(1.0);
    for (int n = 1; n <= N; n++) {
        double den = (double)((2 * n + 1) * (2 * n)); /* exact */
        I cn = idiv_pos(ineg(imul(A2, isub(cm1, cm2))), den);
        sum = iadd(sum, imul(ipt((double)(2 * n + 1)), cn));
        cm2 = cm1; cm1 = cn;
    }
    double M = iabs_hi(cm1), M2 = iabs_hi(cm2);
    if (M2 > M) M = M2;
    double rho = up_div(up_mul(2.0, A2.hi), (double)((2 * N + 2) * (2 * N + 3)));
    req(rho < 0.5, "series tail ratio rho < 1/2");
    double omr = dn_sub(1.0, rho);
    double t1 = up_div(up_mul((double)(4 * N), rho), omr);
    double t2 = up_div(up_mul(8.0, rho), dn_mul(omr, omr));
    double tail = up_mul(M, up_add(t1, t2));
    *tail_out = tail;
    I r = {dn_sub(sum.lo, tail), up_add(sum.hi, tail)};
    return r;
}

/* Upper bound of Aser(t) = artanh(sqrt t)/sqrt t = sum_{n>=0} t^n/(2n+1), 0 <= t < 1. */
static double aser_up(double t) {
    const int N = 80;
    double s = 0.0, p = 1.0;
    for (int n = 0; n < N; n++) { s = up_add(s, up_div(p, (double)(2 * n + 1))); p = up_mul(p, t); }
    /* tail sum_{n>=N} t^n/(2n+1) <= t^N/((2N+1)(1-t)) */
    s = up_add(s, up_div(p, up_mul((double)(2 * N + 1), dn_sub(1.0, t))));
    return s;
}
/* Lower bound of K2(t) = int_0^1 sqrt((1-s^2)/(1-t s^2)) ds: integrand is
 * decreasing in s, so a right-endpoint Riemann sum is a lower bound.
 * Ns is a power of two, so s_i and s_i^2 are exact. */
static double k2_dn(double t, int Ns) {
    double h = 1.0 / (double)Ns; /* exact */
    double acc = 0.0;
    for (int i = 1; i <= Ns; i++) {
        double s = (double)i * h;
        double s2 = s * s;                       /* exact */
        double num = dn_sub(1.0, s2);            /* exact */
        double den = up_sub(1.0, dn_mul(t, s2)); /* upper */
        acc = dn_add(acc, dn_sqrt(dn_div(num, den)));
    }
    return dn_mul(acc, h);
}
/* min over t in [0, T_hi] of J(t,1), with T_hi >= T, by Nt slabs. */
static double jmin_dn(double T_hi, int Nt, int Ns, double *t_at) {
    double best = 1e300;
    for (int j = 0; j < Nt; j++) {
        double tlo = dn_div(dn_mul(T_hi, (double)j), (double)Nt);
        double thi = up_div(up_mul(T_hi, (double)(j + 1)), (double)Nt);
        if (j == 0) tlo = 0.0;
        double jl = dn_div(k2_dn(tlo, Ns), aser_up(thi));
        if (jl < best) { best = jl; *t_at = thi; }
    }
    return best;
}

int main(void) {
    if (fesetround(FE_UPWARD) != 0) { fprintf(stderr, "cannot set FE_UPWARD\n"); return 2; }

    /* CHECK A */
    double A = up_div(V_2262, V_1000);                 /* A >= 2.262 */
    int okA_ge = dn_mul(A, V_1000) >= V_2262;           /* A*1000 >= 2262 exactly */
    double pi_over_A_lo = dn_div(V_PI_LO, A);
    int okA_pi = pi_over_A_lo > 1.0;
    double tail;
    const int NSER = 40;
    I vp = vprime1(A, NSER, &tail);
    int okA_vp = vp.lo > 0.0;
    double tail2;
    double As = dn_div(V_22632, V_10000);               /* sharpness probe A' <= 2.2632 */
    I vps = vprime1(As, NSER, &tail2);
    int sharp = vps.hi < 0.0;
    req(okA_ge, "A >= 2.262");
    req(okA_pi, "pi/A > 1 (v has no zero on (0,1])");
    req(okA_vp, "v'(1;A) > 0");

    /* CHECK B */
    const int NT = 1024, NS = 65536;
    double T13 = up_div(V_ONE, V_THREE), T18 = up_div(V_ONE, V_EIGHT);
    double targ13, targ18;
    double J13 = jmin_dn(T13, NT, NS, &targ13);
    double J18 = jmin_dn(T18, NT, NS, &targ18);
    double twoA_over_pi = dn_div(dn_mul(2.0, A), V_PI_UP);
    double I13 = dn_mul(twoA_over_pi, J13);
    double I18 = dn_mul(twoA_over_pi, J18);
    double th13 = up_div(V_TH13, V_1E6), th18 = up_div(V_TH18, V_1E6);
    int ok13 = I13 >= th13, ok18 = I18 >= th18;
    req(ok13, "I_theta >= 1.032031 for t* <= 1/3");
    req(ok18, "I_theta >= 1.095194 for t* <= 1/8");

    printf("{\n");
    printf("  \"certificate\": \"Lemma 3.7 angular action floor, all real m > 0, c >= 0, k >= 1\",\n");
    printf("  \"arithmetic\": \"FE_UPWARD, lower bounds by negation, + - * / sqrt only\",\n");
    pr_lo("A_lb", A, 1);
    pr_lo("pi_over_A_lb", pi_over_A_lo, 1);
    printf("  \"series_terms_N\": %d,\n", NSER);
    pr_hi("series_tail_ub", tail, 1);
    pr_lo("vprime1_at_A_lb", vp.lo, 1);
    pr_hi("vprime1_at_A_ub", vp.hi, 1);
    pr_lo("A_sharp_probe", As, 1);
    pr_hi("vprime1_at_A_sharp_ub", vps.hi, 1);
    printf("  \"t_slabs\": %d, \"s_slabs\": %d,\n", NT, NS);
    pr_lo("J_min_t_le_1_3_lb", J13, 1);
    pr_lo("J_min_t_le_1_8_lb", J18, 1);
    pr_lo("I_theta_k_ge_1_t_le_1_3_lb", I13, 1);
    pr_lo("I_theta_k_ge_1_t_le_1_8_lb", I18, 1);
    printf("  \"PASS_A_ge_2262\": %s,\n", okA_ge ? "true" : "false");
    printf("  \"PASS_pi_over_A_gt_1\": %s,\n", okA_pi ? "true" : "false");
    printf("  \"PASS_vprime1_pos\": %s,\n", okA_vp ? "true" : "false");
    printf("  \"SHARP_vprime1_neg_at_2_2632\": %s,\n", sharp ? "true" : "false");
    printf("  \"PASS_I_theta_1_3\": %s,\n", ok13 ? "true" : "false");
    printf("  \"PASS_I_theta_1_8\": %s,\n", ok18 ? "true" : "false");
    printf("  \"uncovered_regions\": 0,\n");
    printf("  \"PASS\": %s\n", g_fail ? "false" : "true");
    printf("}\n");
    return g_fail ? 1 : 0;
}
