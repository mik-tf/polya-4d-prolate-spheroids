/* polya_4d_defect_cert.c
 *
 * Piece 1: half-integer port of the Langer-shift defect bound
 * ([Per26], Remark 5.2) to the 4D meridian operator,
 * real order nu = l + 1/2, l = 0, 1, 2, ...
 *
 * Statement certified.  For nu >= 3/2 (x = 1/nu in (0, 2/3]):
 *     B(nu) := (nu - sqrt(nu^2 - 1/4)) + 1/(8 sqrt(nu^2 + nu/2)) < 1/(4 nu),
 * equivalently  nu B(nu) = 1/(4(1 + sqrt(1 - x^2/4))) + 1/(8 sqrt(1 + x/2)) < 1/4.
 * Together with the analytic steps (0)-(4) of Remark 4.2 (which hold verbatim
 * for real nu >= 1/2: min-max floor Lam >= nu(nu+1) from the c = 0 Legendre
 * spectrum (nu+k)(nu+k+1), tangent-line bounds Q <= 1/(2M), P <= 1/(2 sqrt h),
 * h >= nu^2 + nu/2) this gives D_{nu,k}(c) <= B(nu) < 1/(4 nu) for nu >= 3/2.
 *
 * nu = 1/2 (the l = 0 row) is EXCLUDED and reported: nu B(1/2) = 1/4 + 1/(8 sqrt 2)
 * > 1/4. The l = 0 row is not charged through the shifted action in the 4D master
 * inequality (it is charged by the rectangle row term / the cylinder bound), and the
 * shift itself is a conservative margin (Theorem B uses the classical action).
 *
 * Three independent checks, all in IEEE double with FE_UPWARD and the negation
 * trick for downward rounding (no libm beyond sqrt, which IEEE 754 requires to be
 * correctly rounded in the current mode):
 *  (A1) analytic tail: 32 (1/(8 (8 - x0^2)) + 3/256) x0 < 1 at x0 = 2/3, which with
 *       nu B <= 1/(8 - x^2) + 1/8 - x/32 + 3 x^2/256 (from 1 + sqrt(1-y) >= 2 - y and
 *       (1+t)^(-1/2) <= 1 - t/2 + 3t^2/8, t >= 0) gives nu B < 1/4 on all x in (0, 2/3].
 *  (A2) cell sweep on x in [2^-40, 2/3]: geometric cells, endpoint monotonicity
 *       (first term increasing in x, second decreasing), upper bound < 1/4.
 *  (B)  step (4) floor: nu^2 + nu/2 <= (nu(nu+1) + nu^2)/2 and 2 nu^2 >= nu^2 + nu/2
 *       for nu >= 1/2 (exact in rationals; checked on the half-integer lattice to
 *       nu = 10^6 + 1/2 in exact double arithmetic, all values dyadic).
 *  (C)  the nu = 1/2 exclusion: lower bound of nu B(1/2) > 1/4.
 *
 * Output: JSON on stdout. Build:
 *   cc -std=c99 -O2 -frounding-math -fno-fast-math -ffp-contract=off -mno-fma \
 *      polya_4d_defect_cert.c -lm
 * Signed-by: mik-tf <mik-tf@noreply.invalid>
 */
#include <fenv.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#pragma STDC FENV_ACCESS ON

static volatile double vz = 0.0;
/* all arithmetic below runs in FE_UPWARD */
static double up_add(double a, double b) { return a + b + vz; }
static double dn_add(double a, double b) { return -((-a) + (-b) + vz); }
static double up_sub(double a, double b) { return a - b + vz; }
static double dn_sub(double a, double b) { return -((b - a) + vz); }
static double up_mul(double a, double b) { return a * b + vz; }
static double dn_mul(double a, double b) { return -(((-a) * b) + vz); }
static double up_div(double a, double b) { return a / b + vz; } /* b > 0 */
static double dn_div(double a, double b) { return -(((-a) / b) + vz); }
static double up_sqrt(double a) { return sqrt(a + vz); }
static double dn_sqrt(double a)
{ /* a >= 0: s >= sqrt(a) so a/s <= sqrt(a) */
    if (a <= 0.0) return 0.0;
    double s = up_sqrt(a);
    return dn_div(a, s);
}

/* upper bound of nu B at x in [xl, xh], 0 < xl <= xh <= 2 */
static double nuB_up(double xl, double xh)
{
    /* term1 = 1/(4 (1 + sqrt(1 - x^2/4))) increasing in x: evaluate at xh, lower the denominator */
    double y = up_div(up_mul(xh, xh), 4.0);
    double r = dn_sqrt(dn_sub(1.0, y));
    double t1 = up_div(1.0, dn_mul(4.0, dn_add(1.0, r)));
    /* term2 = 1/(8 sqrt(1 + x/2)) decreasing in x: evaluate at xl */
    double s = dn_sqrt(dn_add(1.0, dn_div(xl, 2.0)));
    double t2 = up_div(1.0, dn_mul(8.0, s));
    return up_add(t1, t2);
}

/* lower bound of nu B at a single x */
static double nuB_dn(double x)
{
    double y = dn_div(dn_mul(x, x), 4.0);
    double r = up_sqrt(up_sub(1.0, y));
    double t1 = dn_div(1.0, up_mul(4.0, up_add(1.0, r)));
    double s = up_sqrt(up_add(1.0, up_div(x, 2.0)));
    double t2 = dn_div(1.0, up_mul(8.0, s));
    return dn_add(t1, t2);
}

int main(int argc, char **argv)
{
    (void)argc; (void)argv;
    if (fesetround(FE_UPWARD) != 0) { fprintf(stderr, "fesetround failed\n"); return 2; }
    int ok = 1;

    /* sanity of directed rounding */
    double third_up = up_div(1.0, 3.0), third_dn = dn_div(1.0, 3.0);
    int rnd_ok = (third_up > third_dn);
    ok &= rnd_ok;

    /* (A1) analytic tail at x0 = 2/3 (x0 rounded up; the expression is increasing in x0) */
    double x0 = up_div(2.0, 3.0);
    double den = dn_mul(8.0, dn_sub(8.0, up_mul(x0, x0)));
    double coef = up_add(up_div(1.0, den), up_div(3.0, 256.0));
    double a1 = up_mul(up_mul(32.0, coef), x0);
    int a1_ok = (a1 < 1.0);
    ok &= a1_ok;
    /* same inequality at x0 = 1 ([Per26]'s form, 32 (1/56 + 3/256) < 1) */
    double a1p = up_mul(32.0, up_add(up_div(1.0, 56.0), up_div(3.0, 256.0)));
    int a1p_ok = (a1p < 1.0);

    /* (A2) cell sweep */
    double xlo = 1.0;
    for (int i = 0; i < 40; i++) xlo *= 0.5;           /* 2^-40 exact */
    double xhi = x0;
    double ratio = 1.001;
    long ncell = 0;
    double worst = 0.0, worst_x = 0.0;
    double a = xlo;
    while (a < xhi) {
        double b = up_mul(a, ratio);
        if (b > xhi) b = xhi;
        double u = nuB_up(a, b);
        double gap = 0.25 - u;                          /* only its sign is used */
        if (!(u < 0.25)) ok = 0;
        if (ncell == 0 || gap < worst) { worst = gap; worst_x = a; }
        a = b;
        ncell++;
    }
    int a2_ok = ok && a1_ok && rnd_ok;
    double worst_rel = 0.0; /* worst margin relative to the analytic x/32 slope at the worst cell */
    if (worst_x > 0.0) worst_rel = up_div(worst, worst_x);

    /* (B) step (4) floor on half-integer lattice nu = k + 1/2, k = 0 .. 10^6 (all exact dyadics) */
    int b_ok = 1;
    for (long k = 0; k <= 1000000; k++) {
        double nu = (double)k + 0.5;
        double lhs = nu * nu + nu / 2.0;                /* exact: nu has <= 21 significant bits */
        double rhs1 = (nu * (nu + 1.0) + nu * nu) / 2.0;
        double rhs2 = 2.0 * nu * nu;
        if (!(lhs <= rhs1) || !(lhs <= rhs2)) { b_ok = 0; break; }
    }
    ok &= b_ok;

    /* (C) nu = 1/2 exclusion */
    double nuB_half_lo = nuB_dn(2.0);
    double nuB_half_hi = nuB_up(2.0, 2.0);
    int c_excluded = (nuB_half_lo > 0.25);
    /* first admissible lattice point nu = 3/2 */
    double nuB_32_hi = nuB_up(x0, x0);

    printf("{\n");
    printf("  \"certificate\": \"polya_4d_defect_cert\",\n");
    printf("  \"statement\": \"nu*B(nu) < 1/4 for all real nu >= 3/2 (x=1/nu in (0,2/3]); nu=1/2 excluded\",\n");
    printf("  \"rounding_selftest\": %s,\n", rnd_ok ? "true" : "false");
    printf("  \"A1_tail_value_at_x0_2_3\": %.17g,\n", a1);
    printf("  \"A1_ok\": %s,\n", a1_ok ? "true" : "false");
    printf("  \"A1_Per26_x0_1_value\": %.17g,\n", a1p);
    printf("  \"A1_Per26_ok\": %s,\n", a1p_ok ? "true" : "false");
    printf("  \"A2_x_lo\": %.17g,\n", xlo);
    printf("  \"A2_x_hi\": %.17g,\n", xhi);
    printf("  \"A2_ratio\": %.17g,\n", ratio);
    printf("  \"A2_cells\": %ld,\n", ncell);
    printf("  \"A2_worst_margin\": %.17g,\n", worst);
    printf("  \"A2_worst_margin_over_x\": %.17g,\n", worst_rel);
    printf("  \"A2_worst_x\": %.17g,\n", worst_x);
    printf("  \"A2_ok\": %s,\n", a2_ok ? "true" : "false");
    printf("  \"B_floor_lattice_max_nu\": 1000000.5,\n");
    printf("  \"B_ok\": %s,\n", b_ok ? "true" : "false");
    printf("  \"nuB_at_nu_3_2_upper\": %.17g,\n", nuB_32_hi);
    printf("  \"nuB_at_nu_1_2_lower\": %.17g,\n", nuB_half_lo);
    printf("  \"nuB_at_nu_1_2_upper\": %.17g,\n", nuB_half_hi);
    printf("  \"nu_1_2_excluded\": %s,\n", c_excluded ? "true" : "false");
    printf("  \"all_ok\": %s\n", (ok && c_excluded) ? "true" : "false");
    printf("}\n");
    return (ok && c_excluded) ? 0 : 1;
}
