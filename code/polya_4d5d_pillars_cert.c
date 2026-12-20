/*
 * polya_4d5d_pillars_cert.c
 *
 * Outward-rounded certificates for the Dirichlet Polya inequality
 *   N_D(lam; E) < W_d(lam) = omega_d^2 lam^{d/2} / (2 pi)^d
 * on prolate spheroids E in R^d (d = 4, 5) of volume omega_d (the unit ball volume):
 *   semi-axes a = rho^{-(d-1)/d} (long), b = rho^{1/d} (d-1 short ones), rho = b/a in (0,1].
 *   d = 4: W = lam^2 / 64.          d = 5: W = 2 lam^{5/2} / (225 pi).
 *
 * Pillars certified here:
 *   P0  floor:          all rho, 0 < lam < 2^{2/d} jlo^2 (Faber-Krahn + Krahn-Szego, jlo from FLPS (3.2)).
 *   P1  ball transfer:  rho >= rho_t, lam <= X_t^2 rho_t^{2(d-1)/d}, tiered.
 *   P1r d=4 m=0 row:    grid check of U_0(X) <= X^2/8 + X/4 (the analytic row bound).
 *   P2  needle stack:   rho <= rho_n, lam <= x_t rho^{-2/d}, tiered.
 *
 * Zero-libm directed-rounding arithmetic (MT-401): every elementary operation
 * (including acos and sin) uses code/iv_zerolibm.h with hardware SSE/x87 rounding
 * control and zero dependency on libm.so.6.
 *
 * Build (zero libm, MT-401):
 *   gcc -std=c99 -O2 -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin -o cert_O2 polya_4d5d_pillars_cert.c
 *   gcc -std=c99 -O0 -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin -o cert_O0 polya_4d5d_pillars_cert.c
 * Run:   ./cert_O2 d > out.json ; outputs of -O2 and -O0 must be byte identical.
 *
 * Signed-by: mik-tf <mik-tf@noreply.invalid>
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "iv_zerolibm.h"

static const double PI_LO = IV_PI_LO;
static const double PI_HI = IV_PI_HI;

static double up_add(double a, double b) { return iv_add_ru(a, b); }
static double dn_add(double a, double b) { return iv_add_rd(a, b); }
static double up_sub(double a, double b) { return iv_sub_ru(a, b); }
static double up_mul(double a, double b) { return iv_mul_ru(a, b); }
static double dn_mul(double a, double b) { return iv_mul_rd(a, b); }
static double up_div(double a, double b) { return iv_div_ru(a, b); }
static double dn_div(double a, double b) { return iv_div_rd(a, b); }
static double up_sqrt(double a) { return iv_sqrt_ru(a); }
static double dn_sqrt(double a) { return iv_sqrt_rd(a); }

/* certified zero-libm lower bound for acos(t), 0 <= t <= 1, t given as an upper bound */
static double acos_lo(double t_up) {
    if (t_up >= 1.0) return 0.0;
    if (t_up <= 0.0) return iv_ldexp_rd(PI_LO, -1);
    iv r = iv_acos_pt(t_up);
    return r.lo > 0.0 ? r.lo : 0.0;
}

/* upper bound for G_X(nu) = (sqrt(X^2-nu^2) - nu acos(nu/X)) / pi, nu >= 0, X > 0 exact doubles */
static double G_up(double X, double nu) {
    if (nu >= X) return 0.0;
    double s = up_sqrt(up_sub(up_mul(X, X), dn_mul(nu, nu)));
    double t = up_div(nu, X);
    double ac = acos_lo(t);
    double num = up_sub(s, dn_mul(nu, ac));
    if (num < 0) num = 0;
    return up_div(num, PI_LO);
}

/* FLPS (3.2) upper bound on #{k: j_{nu,k} <= X} */
static long row_count_up(double X, double nu) {
    double A = up_add(G_up(X, nu), 0.25);
    return (long)iv_floor(A);
}

/* ball harmonic multiplicity in dimension n, degree l */
static double harm_mult(int n, long l) {
    if (n == 3) return (double)(2 * l + 1);
    if (n == 4) return (double)((l + 1) * (l + 1));
    if (n == 5) return (double)((l + 1) * (l + 2) * (2 * l + 3) / 6);
    abort();
}

/* U_B(X): FLPS upper bound for N_D(X^2; unit d-ball); exact integer valued (fits in double) */
static double UB(int d, double X) {
    double s = 0;
    for (long l = 0;; l++) {
        double nu = (double)l + 0.5 * (d - 2);
        if (nu >= X) break;
        long c = row_count_up(X, nu);
        if (c > 0) s += harm_mult(d, l) * (double)c;   /* integers < 2^53, exact */
    }
    return s;
}

/* zonal (m = 0) row: one copy per degree l */
static double U0(int d, double X) {
    double s = 0;
    for (long l = 0;; l++) {
        double nu = (double)l + 0.5 * (d - 2);
        if (nu >= X) break;
        s += (double)row_count_up(X, nu);
    }
    return s;
}

/* lower bound on W_d(mu) for the unit ball volume, mu = X^2 */
static double W_lo(int d, double X) {
    double X2 = dn_mul(X, X);
    if (d == 4) return dn_div(dn_mul(X2, X2), 64.0);
    double X5 = dn_mul(dn_mul(X2, X2), X);
    return dn_div(dn_mul(2.0, X5), dn_mul(225.0, PI_HI));
}

/* lower bound for j_{nu,k}: largest t found with G_up(t,nu)+1/4 < k (certified), by bisection */
static double jlo_flps(double nu, long k) {
    double lo = nu, hi = nu + 10.0 + 4.0 * (double)k;
    if (up_add(G_up(lo, nu), 0.25) >= (double)k) return 0.0;
    while (up_add(G_up(hi, nu), 0.25) < (double)k) hi *= 2;
    for (int it = 0; it < 80; it++) {
        double mid = 0.5 * (lo + hi);
        if (mid <= lo || mid >= hi) break;
        if (up_add(G_up(mid, nu), 0.25) < (double)k) lo = mid; else hi = mid;
    }
    return lo;   /* certified: count(lo) <= k-1, so j_{nu,k} > lo */
}

/* certified lower bound y for r^{p/q} (r > 0, p >= q when r > 1): y^q (rounded up) <= r^p (rounded down) */
static double root_lo(double r, int p, int q) {
    double rp = 1; for (int i = 0; i < p; i++) rp = dn_mul(rp, r);
    double lo = 0, hi = (r > 1) ? r : 1;
    for (int it = 0; it < 200; it++) {
        double mid = 0.5 * (lo + hi);
        if (mid <= lo || mid >= hi) break;
        double m = 1; for (int i = 0; i < q; i++) m = up_mul(m, mid);
        if (m <= rp) lo = mid; else hi = mid;
    }
    return lo;
}

/* ---------------- P0 ---------------- */
static void p0(int d) {
    double nu = 0.5 * (d - 2);
    double j = jlo_flps(nu, 1);
    double j2 = dn_mul(j, j);
    double Wj = W_lo(d, j);                       /* W(j^2) lower bound */
    double fac = root_lo(2.0, 2, d);      /* certified fac <= 2^{2/d}: fac^d <= 4 with upward rounding */
    double p = 1; for (int i = 0; i < d; i++) p = up_mul(p, fac);
    int fac_ok = (p <= 4.0);
    double L0 = dn_mul(fac, j2);
    iv_set_nearest();
    printf("  \"P0\": {\"nu\": %.17g, \"j_lo\": %.17g, \"j2_lo\": %.17g, \"W_at_j2_lo\": %.17g, \"W_gt_1\": %s,"
           " \"fac\": %.17g, \"fac_pow_d_up\": %.17g, \"fac_ok\": %s, \"lam_floor\": %.17g},\n",
           nu, j, j2, Wj, Wj > 1.0 ? "true" : "false", fac, p, fac_ok ? "true" : "false", L0);
    iv_set_upward();
}

/* ---------------- P1 ---------------- */
static void p1(int d, double X0, double Xmax, double h) {
    static const double tiers[] = {0.70, 0.75, 0.80, 0.85, 0.90, 0.93, 0.95, 0.96, 0.97, 0.98, 0.99, 0.995, 0.999};
    const int nt = (int)(sizeof tiers / sizeof tiers[0]);
    double thr[16]; double Xcov[16]; int dead[16]; double worst[16];
    for (int t = 0; t < nt; t++) {
        double p = 1; for (int i = 0; i < d - 1; i++) p = dn_mul(p, tiers[t]);
        thr[t] = p; Xcov[t] = X0; dead[t] = 0; worst[t] = 0;
    }
    double X = X0; long ncell = 0; double maxR = 0, maxR_at = 0;
    double Unext;
    while (X < Xmax) {
        double Xn = X * (1.0 + h);
        if (Xn > Xmax) Xn = Xmax;
        Unext = UB(d, Xn);
        double Wl = W_lo(d, X);
        double R = up_div(Unext, Wl);
        if (R > maxR) { maxR = R; maxR_at = X; }
        for (int t = 0; t < nt; t++) {
            if (dead[t]) continue;
            /* need U < thr * W : certify with thr*Wl rounded down */
            if (Unext < dn_mul(thr[t], Wl)) { Xcov[t] = Xn; if (R > worst[t]) worst[t] = R; }
            else dead[t] = 1;
        }
        X = Xn; ncell++;
    }
    iv_set_nearest();
    printf("  \"P1\": {\"X0\": %.17g, \"Xmax\": %.17g, \"h\": %.17g, \"cells\": %ld, \"max_cell_ratio\": %.17g, \"max_at_X\": %.17g,\n    \"tiers\": [\n",
           X0, Xmax, h, ncell, maxR, maxR_at);
    iv_set_upward();
    for (int t = 0; t < nt; t++) {
        /* E-lambda covered for every rho >= rho_t: lam <= Xcov^2 * rho_t^{2(d-1)/d}, rounded down */
        double rp = root_lo(tiers[t], 2 * (d - 1), d);        /* certified lower bound for rho_t^{2(d-1)/d} */
        double lamcov = dn_mul(dn_mul(Xcov[t], Xcov[t]), rp);
        double mucov = dn_mul(Xcov[t], Xcov[t]);
        iv_set_nearest();
        printf("      {\"rho_t\": %.17g, \"rho_pow_dm1_lo\": %.17g, \"X_cov\": %.17g, \"mu_cov\": %.17g, \"lam_cov_E\": %.17g, \"worst_cell_ratio\": %.17g, \"hit_Xmax\": %s}%s\n",
               tiers[t], thr[t], Xcov[t], mucov, lamcov, worst[t], dead[t] ? "false" : "true", t + 1 < nt ? "," : "");
        iv_set_upward();
    }
    printf("    ]},\n");
}

/* ---------------- P1r: d = 4, m = 0 row ---------------- */
static void p1r(int d, double X0, double Xmax, double h) {
    double worst = -1e300, worst_at = 0; long n = 0; int ok = 1;
    for (double X = X0; X <= Xmax; X *= (1 + h), n++) {
        double u = U0(d, X);
        double bnd = dn_add(dn_div(dn_mul(X, X), 8.0), dn_div(X, 4.0));
        double gap = up_sub(u, bnd);
        if (gap > worst) { worst = gap; worst_at = X; }
        if (u > bnd) ok = 0;
    }
    iv_set_nearest();
    printf("  \"P1r_m0_row\": {\"claim\": \"U_0(X) <= X^2/8 + X/4, hence N_0(lam;E) <= a^2 lam/8 + a sqrt(lam)/4\", \"X0\": %.17g, \"Xmax\": %.17g, \"points\": %ld, \"max_U0_minus_bound\": %.17g, \"at_X\": %.17g, \"ok\": %s},\n",
           X0, Xmax, n, worst, worst_at, ok ? "true" : "false");
    iv_set_upward();
}

/* ---------------- P2: thin needle stack ---------------- */
typedef struct { double s; double m; } Sig;   /* sigma lower bound, multiplicity */
static int cmp_sig(const void *a, const void *b) { double x = ((const Sig *)a)->s, y = ((const Sig *)b)->s; return (x > y) - (x < y); }

static void p2(int d, int nslab, double xmax) {
    int n = d - 1;                              /* cross-section ball dimension */
    double tmax = up_sqrt(xmax);
    Sig *sg = NULL; long ns = 0, cap = 0;
    for (long l = 0;; l++) {
        double nu = (double)l + 0.5 * (n - 2);
        if (nu >= tmax) break;
        for (long k = 1;; k++) {
            double t = jlo_flps(nu, k);
            if (t > tmax) break;
            if (ns == cap) { cap = cap ? 2 * cap : 1024; sg = realloc(sg, cap * sizeof(Sig)); }
            sg[ns].s = dn_mul(t, t); sg[ns].m = harm_mult(n, l); ns++;
        }
    }
    qsort(sg, ns, sizeof(Sig), cmp_sig);
    /* slab grid on s in [0,1], doubled for [-1,0] (any monotone cut grid is valid) */
    double *s = malloc((nslab + 1) * sizeof(double));
    for (int j = 0; j <= nslab; j++) {
        iv sj, cj;
        double ang = iv_div_ru(iv_mul_ru(1.5707963267948966, (double)j), (double)nslab);
        if (ang > 1.5707963267948965) ang = 1.5707963267948965;
        iv_sincos_pt_q1(ang, &sj, &cj);
        s[j] = sj.lo;
    }
    s[0] = 0.0; s[nslab] = 1.0;
    double *q2 = malloc(nslab * sizeof(double)), *ds = malloc(nslab * sizeof(double));
    for (int j = 0; j < nslab; j++) {
        q2[j] = up_sub(1.0, dn_mul(s[j], s[j]));           /* >= max (r/b)^2 on the slab */
        ds[j] = up_mul(2.0, up_sub(s[j + 1], s[j]));        /* both halves */
    }
    double C = (d == 4) ? (1.0 / 64.0) : dn_div(2.0, dn_mul(225.0, PI_HI));   /* W = C x^{d/2} / rho, C lower bound */
    static const double rhon[] = {0.02, 0.03, 0.05, 0.07, 0.10, 0.15, 0.20};
    const int nr = (int)(sizeof rhon / sizeof rhon[0]);
    double xcov[8]; int dead[8]; double worstR[8];
    double x = (ns ? sg[0].s : xmax) * 0.999;               /* below: numerator is 0 */
    for (int r = 0; r < nr; r++) { xcov[r] = x; dead[r] = 0; worstR[r] = 0; }
    double h = 2e-4; long ncell = 0; double Amax = 0, Amax_at = 0;
    while (x < xmax) {
        double xn = x * (1 + h); if (xn > xmax) xn = xmax;
        double S1 = 0, S2 = 0;   /* at xn, upward */
        for (int j = 0; j < nslab; j++) {
            double a1 = 0, a2 = 0;
            for (long i = 0; i < ns; i++) {
                double thr = dn_div(sg[i].s, q2[j]);
                if (thr > xn) break;
                a1 = up_add(a1, up_mul(sg[i].m, up_sqrt(up_sub(xn, thr))));
                a2 = up_add(a2, sg[i].m);
            }
            S1 = up_add(S1, up_mul(ds[j], a1));
            S2 = up_add(S2, up_mul(2.0, a2));               /* +1 per slab, both halves */
        }
        double den = dn_mul(C, (d == 4) ? dn_mul(x, x) : dn_mul(dn_mul(x, x), dn_sqrt(x)));
        double A = up_div(up_div(S1, PI_LO), den);
        double B = up_div(S2, den);
        if (A > Amax) { Amax = A; Amax_at = x; }
        for (int r = 0; r < nr; r++) {
            if (dead[r]) continue;
            double R = up_add(A, up_mul(rhon[r], B));
            if (R < 1.0) { xcov[r] = xn; if (R > worstR[r]) worstR[r] = R; } else dead[r] = 1;
        }
        x = xn; ncell++;
    }
    iv_set_nearest();
    printf("  \"P2\": {\"nslab\": %d, \"xmax_scan\": %.17g, \"n_sigma\": %ld, \"cells\": %ld, \"max_A\": %.17g, \"max_A_at_x\": %.17g,\n    \"tiers\": [\n",
           nslab, xmax, ns, ncell, Amax, Amax_at);
    for (int r = 0; r < nr; r++)
        printf("      {\"rho_n\": %.17g, \"x_cov\": %.17g, \"worst_ratio\": %.17g, \"hit_xmax\": %s}%s\n",
               rhon[r], xcov[r], worstR[r], dead[r] ? "false" : "true", r + 1 < nr ? "," : "");
    printf("    ]}\n");
    iv_set_upward();
    free(sg); free(s); free(q2); free(ds);
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s d [p1_Xmax] [p2_nslab] [p2_xmax]\n", argv[0]); return 2; }
    int d = atoi(argv[1]);
    if (d != 4 && d != 5) return 2;
    double Xmax = argc > 2 ? atof(argv[2]) : 400.0;
    int nslab = argc > 3 ? atoi(argv[3]) : 24;
    double xm = argc > 4 ? atof(argv[4]) : 3000.0;
    iv_init_rounding();
    iv_init_tables();
    printf("{\n  \"d\": %d,\n", d);
    p0(d);
    double X0 = (d == 4) ? 4.0 : 4.5;   /* X0^2 = 16 resp. 20.25, below the P0 floor */
    p1(d, X0, Xmax, 1e-4);
    if (d == 4) p1r(d, 1.0, Xmax, 1e-4);
    p2(d, nslab, xm);
    printf("}\n");
    return 0;
}
