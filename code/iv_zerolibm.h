/* iv_zerolibm.h : Zero-libm IEEE-754 hardware-directed-rounding C99 interval arithmetic.
 *
 * Compilation contract (MT-401):
 *   gcc -std=c99 -O0|-O2 -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin ...
 *   (NO -lm flag: `readelf -d` must show zero libm.so.6, `objdump -d` must show 0 FMA,
 *    and -O0 / -O2 runs must produce byte-identical stdout and JSON outputs.)
 *
 * Directed rounding:
 *   Sets x86_64 SSE MXCSR (bits 13-14) and x87 CW (bits 10-11) directly via inline
 *   assembly (zero libm).  Under FE_UPWARD:
 *     RU(a + b) = a + b,          RD(a + b) = -((-a) + (-b)),
 *     RU(a - b) = a - b,          RD(a - b) = -(b - a),
 *     RU(a * b) = a * b,          RD(a * b) = -((-a) * b),
 *     RU(a / b) = a / b,          RD(a / b) = -((-a) / b),
 *     RU(sqrt(x)) = sqrtsd(x),    RD(sqrt(x)) = (r*r == x) ? r : prev_double(r).
 *
 * Every transcendental function (exp, log, sinh, cosh, tanh, sin, cos, cot, atan,
 * atan2, asinh, cbrt, nth-root) is implemented purely in directed-rounding interval
 * arithmetic from range-reduced Taylor series with explicit analytic remainder bounds,
 * or verified monotonicity inversion, with zero libm calls.
 *
 * Define IV_ZEROLIBM_PRIMITIVES_ONLY before including this header if a translation
 * unit provides its own interval struct and only needs the rounding-mode, sqrtsd,
 * and IEEE-754 bit helpers.
 *
 * Signed-by: mik-tf <mik-tf@noreply.invalid>
 */
#ifndef IV_ZEROLIBM_H
#define IV_ZEROLIBM_H

#include <stdint.h>
#include <string.h>

#define IV_INL __inline__ __attribute__((always_inline))

/* Exact IEEE-754 bit helpers (zero libm) */
static IV_INL uint64_t iv_d2u(double x) { uint64_t u; memcpy(&u, &x, 8); return u; }
static IV_INL double iv_u2d(uint64_t u) { double x; memcpy(&x, &u, 8); return x; }

#define IV_INF_VAL (iv_u2d(0x7ff0000000000000ULL))
#define IV_NAN_VAL (iv_u2d(0x7ff8000000000000ULL))
#define IV_PI_LO   0x1.921fb54442d18p+1
#define IV_PI_HI   0x1.921fb54442d19p+1
#define IV_LN2_LO  0x1.62e42fefa39efp-1
#define IV_LN2_HI  0x1.62e42fefa39f0p-1

static IV_INL int iv_isfinite(double x) {
    return (iv_d2u(x) & 0x7ff0000000000000ULL) != 0x7ff0000000000000ULL;
}
static IV_INL int iv_isinf(double x) {
    return (iv_d2u(x) & 0x7fffffffffffffffULL) == 0x7ff0000000000000ULL;
}
static IV_INL int iv_isnan(double x) {
    return (iv_d2u(x) & 0x7fffffffffffffffULL) > 0x7ff0000000000000ULL;
}
static IV_INL double iv_fabs(double x) {
    return iv_u2d(iv_d2u(x) & 0x7fffffffffffffffULL);
}
static IV_INL double iv_bit_up1(double x) {
    uint64_t u = iv_d2u(x);
    if (!iv_isfinite(x)) return x;
    if ((u & 0x7fffffffffffffffULL) == 0ULL) return iv_u2d(0x0000000000000001ULL);
    if (x > 0.0) return iv_u2d(u + 1ULL);
    return iv_u2d(u - 1ULL);
}
static IV_INL double iv_bit_dn1(double x) {
    uint64_t u = iv_d2u(x);
    if (!iv_isfinite(x)) return x;
    if ((u & 0x7fffffffffffffffULL) == 0ULL) return iv_u2d(0x8000000000000001ULL);
    if (x > 0.0) return iv_u2d(u - 1ULL);
    return iv_u2d(u + 1ULL);
}

/* Exact IEEE-754 floor / ceil (zero libm) */
static IV_INL double iv_floor(double x) {
    uint64_t u = iv_d2u(x);
    int sign = (int)(u >> 63);
    int exp = (int)((u >> 52) & 0x7ffU) - 1023;
    if (exp >= 52) return x;
    if (exp < 0) {
        if ((u & 0x7fffffffffffffffULL) == 0ULL) return x;
        return sign ? -1.0 : 0.0;
    }
    {
        uint64_t mask = (1ULL << (52 - exp)) - 1ULL;
        uint64_t frac = u & mask;
        uint64_t trunc_u = u & ~mask;
        if (frac == 0ULL) return x;
        if (sign) {
            trunc_u += (1ULL << (52 - exp));
        }
        return iv_u2d(trunc_u);
    }
}
static IV_INL double iv_ceil(double x) {
    return -iv_floor(-x);
}

/* x86_64 SSE MXCSR + x87 CW rounding mode control (zero libm) */
static IV_INL void iv_set_upward(void) {
    unsigned int mxcsr;
    unsigned short cw;
    __asm__ __volatile__("stmxcsr %0" : "=m"(mxcsr) : : "memory");
    mxcsr = (mxcsr & ~0x6000u) | 0x4000u; /* round toward +infinity */
    __asm__ __volatile__("ldmxcsr %0" : : "m"(mxcsr) : "memory");
    __asm__ __volatile__("fnstcw %0" : "=m"(cw) : : "memory");
    cw = (unsigned short)((cw & ~0x0c00u) | 0x0800u);
    __asm__ __volatile__("fldcw %0" : : "m"(cw) : "memory");
}
static IV_INL void iv_set_downward(void) {
    unsigned int mxcsr;
    unsigned short cw;
    __asm__ __volatile__("stmxcsr %0" : "=m"(mxcsr) : : "memory");
    mxcsr = (mxcsr & ~0x6000u) | 0x2000u; /* round toward -infinity */
    __asm__ __volatile__("ldmxcsr %0" : : "m"(mxcsr) : "memory");
    __asm__ __volatile__("fnstcw %0" : "=m"(cw) : : "memory");
    cw = (unsigned short)((cw & ~0x0c00u) | 0x0400u);
    __asm__ __volatile__("fldcw %0" : : "m"(cw) : "memory");
}
static IV_INL void iv_set_nearest(void) {
    unsigned int mxcsr;
    unsigned short cw;
    __asm__ __volatile__("stmxcsr %0" : "=m"(mxcsr) : : "memory");
    mxcsr = (mxcsr & ~0x6000u); /* round to nearest even */
    __asm__ __volatile__("ldmxcsr %0" : : "m"(mxcsr) : "memory");
    __asm__ __volatile__("fnstcw %0" : "=m"(cw) : : "memory");
    cw = (unsigned short)(cw & ~0x0c00u);
    __asm__ __volatile__("fldcw %0" : : "m"(cw) : "memory");
}
static IV_INL void iv_init_rounding(void) {
    iv_set_upward();
}

/* Optimization barrier preventing compile-time RN constant-folding and motion across ldmxcsr */
static IV_INL double iv_op(double x) {
    __asm__ __volatile__("" : "+x"(x));
    return x;
}

/* Hardware directed-rounding scalar ops (requires FE_UPWARD active) */
static IV_INL double iv_add_ru(double a, double b) { return iv_op(a) + iv_op(b); }
static IV_INL double iv_add_rd(double a, double b) { return -(iv_op(-a) + iv_op(-b)); }
static IV_INL double iv_sub_ru(double a, double b) { return iv_op(a) - iv_op(b); }
static IV_INL double iv_sub_rd(double a, double b) { return -(iv_op(b) - iv_op(a)); }
static IV_INL double iv_mul_ru(double a, double b) { return iv_op(a) * iv_op(b); }
static IV_INL double iv_mul_rd(double a, double b) { return -(iv_op(-a) * iv_op(b)); }
static IV_INL double iv_div_ru(double a, double b) { return iv_op(a) / iv_op(b); }
static IV_INL double iv_div_rd(double a, double b) { return -(iv_op(-a) / iv_op(b)); }

static IV_INL double iv_ldexp_ru(double x, int e) {
    if (x == 0.0 || !iv_isfinite(x) || e == 0) return x;
    while (e > 500) { x = iv_mul_ru(x, 0x1p+500); e -= 500; }
    while (e < -500) { x = iv_mul_ru(x, 0x1p-500); e += 500; }
    {
        uint64_t scale_u = (uint64_t)(e + 1023) << 52;
        return iv_mul_ru(x, iv_u2d(scale_u));
    }
}
static IV_INL double iv_ldexp_rd(double x, int e) {
    if (x == 0.0 || !iv_isfinite(x) || e == 0) return x;
    while (e > 500) { x = iv_mul_rd(x, 0x1p+500); e -= 500; }
    while (e < -500) { x = iv_mul_rd(x, 0x1p-500); e += 500; }
    {
        uint64_t scale_u = (uint64_t)(e + 1023) << 52;
        return iv_mul_rd(x, iv_u2d(scale_u));
    }
}
static IV_INL double iv_ldexp(double x, int e) { return iv_ldexp_ru(x, e); }

static IV_INL double iv_sqrt_ru(double x) {
    double r;
    if (!(x > 0.0)) return 0.0;
    __asm__ __volatile__("sqrtsd %1, %0" : "=x"(r) : "x"(x));
    return r;
}
static IV_INL double iv_sqrt_rd(double x) {
    double r;
    if (!(x > 0.0)) return 0.0;
    __asm__ __volatile__("sqrtsd %1, %0" : "=x"(r) : "x"(x));
    if (!iv_isfinite(r)) return r;
    /* Under FE_UPWARD, r >= sqrt(x) and r*r >= exact r^2 >= x; equality iff exact. */
    if (iv_mul_ru(r, r) == x) return r;
    return iv_bit_dn1(r);
}

#ifndef IV_ZEROLIBM_PRIMITIVES_ONLY

typedef struct { double lo, hi; } iv;

/* Basic interval constructors and arithmetic */
static IV_INL iv iv_pt(double a) { iv r; r.lo = a; r.hi = a; return r; }
static IV_INL iv iv_mk(double a, double b) { iv r; r.lo = a; r.hi = b; return r; }
static IV_INL iv iv_neg(iv a) { iv r; r.lo = -a.hi; r.hi = -a.lo; return r; }
static IV_INL iv iv_add(iv a, iv b) { iv r; r.lo = iv_add_rd(a.lo, b.lo); r.hi = iv_add_ru(a.hi, b.hi); return r; }
static IV_INL iv iv_sub(iv a, iv b) { iv r; r.lo = iv_sub_rd(a.lo, b.hi); r.hi = iv_sub_ru(a.hi, b.lo); return r; }
static IV_INL iv iv_mul(iv a, iv b) {
    if (a.lo >= 0.0) {
        if (b.lo >= 0.0) return iv_mk(iv_mul_rd(a.lo, b.lo), iv_mul_ru(a.hi, b.hi));
        if (b.hi <= 0.0) return iv_mk(iv_mul_rd(a.hi, b.lo), iv_mul_ru(a.lo, b.hi));
        return iv_mk(iv_mul_rd(a.hi, b.lo), iv_mul_ru(a.hi, b.hi));
    }
    if (b.lo >= 0.0) {
        if (a.hi <= 0.0) return iv_mk(iv_mul_rd(a.lo, b.hi), iv_mul_ru(a.hi, b.lo));
        return iv_mk(iv_mul_rd(a.lo, b.hi), iv_mul_ru(a.hi, b.hi));
    }
    {
        double d1 = iv_mul_rd(a.lo, b.lo), d2 = iv_mul_rd(a.lo, b.hi);
        double d3 = iv_mul_rd(a.hi, b.lo), d4 = iv_mul_rd(a.hi, b.hi);
        double u1 = iv_mul_ru(a.lo, b.lo), u2 = iv_mul_ru(a.lo, b.hi);
        double u3 = iv_mul_ru(a.hi, b.lo), u4 = iv_mul_ru(a.hi, b.hi);
        double mn = d1, mx = u1;
        if (d2 < mn) mn = d2;
        if (d3 < mn) mn = d3;
        if (d4 < mn) mn = d4;
        if (u2 > mx) mx = u2;
        if (u3 > mx) mx = u3;
        if (u4 > mx) mx = u4;
        return iv_mk(mn, mx);
    }
}
static IV_INL iv iv_sqr(iv a) {
    if (a.lo >= 0.0) return iv_mk(iv_mul_rd(a.lo, a.lo), iv_mul_ru(a.hi, a.hi));
    if (a.hi <= 0.0) return iv_mk(iv_mul_rd(a.hi, a.hi), iv_mul_ru(a.lo, a.lo));
    {
        double u1 = iv_mul_ru(a.lo, a.lo), u2 = iv_mul_ru(a.hi, a.hi);
        return iv_mk(0.0, u1 > u2 ? u1 : u2);
    }
}
static IV_INL iv iv_div(iv a, iv b) {
    if (b.lo > 0.0) {
        if (a.lo >= 0.0) return iv_mk(iv_div_rd(a.lo, b.hi), iv_div_ru(a.hi, b.lo));
        if (a.hi <= 0.0) return iv_mk(iv_div_rd(a.lo, b.lo), iv_div_ru(a.hi, b.hi));
        return iv_mk(iv_div_rd(a.lo, b.lo), iv_div_ru(a.hi, b.lo));
    }
    if (b.hi < 0.0) {
        if (a.lo >= 0.0) return iv_mk(iv_div_rd(a.hi, b.hi), iv_div_ru(a.lo, b.lo));
        if (a.hi <= 0.0) return iv_mk(iv_div_rd(a.hi, b.lo), iv_div_ru(a.lo, b.hi));
        return iv_mk(iv_div_rd(a.hi, b.hi), iv_div_ru(a.lo, b.hi));
    }
    return iv_mk(-IV_INF_VAL, IV_INF_VAL);
}
static IV_INL iv iv_sqrt(iv a) {
    return iv_mk(a.lo > 0.0 ? iv_sqrt_rd(a.lo) : 0.0, a.hi > 0.0 ? iv_sqrt_ru(a.hi) : 0.0);
}
static IV_INL iv iv_pi_iv(void) { return iv_mk(IV_PI_LO, IV_PI_HI); }
static IV_INL iv iv_ln2_iv(void) { return iv_mk(IV_LN2_LO, IV_LN2_HI); }
static IV_INL double iv_mag(iv a) { double u = iv_fabs(a.lo), v = iv_fabs(a.hi); return u > v ? u : v; }

/* ============================================================================
 * Certified zero-libm transcendental interval enclosures
 * ============================================================================ */

/* cbrt(x) for x >= 0: uncertified Newton guess, then certified via x in [lo^3, hi^3] */
static double iv_cbrt_pt_lo(double x) {
    if (!(x > 0.0)) return 0.0;
    if (!iv_isfinite(x)) return x;
    {
        uint64_t u = iv_d2u(x);
        int exp = (int)((u >> 52) & 0x7ffU) - 1023;
        int q = exp >= 0 ? exp / 3 : -((-exp + 2) / 3);
        double r = iv_ldexp(1.0, q);
        int k;
        for (k = 0; k < 12; k++) {
            double r2 = r * r;
            if (r2 == 0.0) break;
            r = (2.0 * r + x / r2) * (1.0 / 3.0);
        }
        r = iv_bit_dn1(iv_bit_dn1(r));
        if (r < 0.0) r = 0.0;
        while (r > 0.0 && iv_mul_ru(iv_mul_ru(r, r), r) > x) {
            double r_next = iv_mul_rd(r, 0.999999999999);
            if (iv_mul_ru(iv_mul_ru(r_next, r_next), r_next) > x) r = r_next;
            else r = iv_bit_dn1(r);
        }
        for (k = 0; k < 8; k++) {
            double r_up = iv_bit_up1(r);
            if (iv_mul_ru(iv_mul_ru(r_up, r_up), r_up) <= x) r = r_up;
            else break;
        }
        return r;
    }
}
static double iv_cbrt_pt_hi(double x) {
    if (!(x > 0.0)) return 0.0;
    if (!iv_isfinite(x)) return x;
    {
        double r = iv_cbrt_pt_lo(x);
        if (iv_mul_rd(iv_mul_rd(r, r), r) >= x) return r;
        r = iv_bit_up1(r);
        while (iv_mul_rd(iv_mul_rd(r, r), r) < x) r = iv_bit_up1(r);
        return r;
    }
}
static IV_INL iv iv_cbrt(iv a) {
    return iv_mk(iv_cbrt_pt_lo(a.lo), iv_cbrt_pt_hi(a.hi));
}

/* Reference exp(x) via range reduction x = m*ln(2) + r, |r| <= 0.35, precomputed 1/k! */
static iv iv_exp_pt_ref(double x) {
    static const iv IF[15] = {
        { 0x1.0000000000000p-1,  0x1.0000000000000p-1  }, /* 1/2!  */
        { 0x1.5555555555555p-3,  0x1.5555555555556p-3  }, /* 1/3!  */
        { 0x1.5555555555555p-5,  0x1.5555555555556p-5  }, /* 1/4!  */
        { 0x1.1111111111111p-7,  0x1.1111111111112p-7  }, /* 1/5!  */
        { 0x1.6c16c16c16c16p-10, 0x1.6c16c16c16c17p-10 }, /* 1/6!  */
        { 0x1.a01a01a01a01ap-13, 0x1.a01a01a01a01bp-13 }, /* 1/7!  */
        { 0x1.a01a01a01a01ap-16, 0x1.a01a01a01a01bp-16 }, /* 1/8!  */
        { 0x1.71de3a556c733p-19, 0x1.71de3a556c734p-19 }, /* 1/9!  */
        { 0x1.27e4fb7789f5cp-22, 0x1.27e4fb7789f5dp-22 }, /* 1/10! */
        { 0x1.ae64567f544e3p-26, 0x1.ae64567f544e4p-26 }, /* 1/11! */
        { 0x1.1eed8eff8d897p-29, 0x1.1eed8eff8d898p-29 }, /* 1/12! */
        { 0x1.6124613a86d09p-33, 0x1.6124613a86d0ap-33 }, /* 1/13! */
        { 0x1.93974a8c07c9dp-37, 0x1.93974a8c07c9ep-37 }, /* 1/14! */
        { 0x1.ae7f3e733b81fp-41, 0x1.ae7f3e733b820p-41 }, /* 1/15! */
        { 0x1.ae7f3e733b81fp-45, 0x1.ae7f3e733b820p-45 }  /* 1/16! */
    };
    if (x > 709.0) return iv_mk(1e307, IV_INF_VAL);
    if (x < -745.0) return iv_mk(0.0, iv_u2d(0x0000000000000001ULL));
    {
        double mf = iv_floor(iv_add_ru(iv_mul_ru(x, 1.4426950408889634), 0.5));
        int m = (int)mf;
        iv r = iv_sub(iv_pt(x), iv_mul(iv_pt(mf), iv_ln2_iv()));
        iv s = IF[14];
        int k;
        for (k = 13; k >= 0; k--) {
            s = iv_add(IF[k], iv_mul(r, s));
        }
        s = iv_add(iv_pt(1.0), iv_mul(r, iv_add(iv_pt(1.0), iv_mul(r, s))));
        {
            double R = iv_mag(r);
            double R2 = iv_mul_ru(R, R);
            double R4 = iv_mul_ru(R2, R2);
            double R8 = iv_mul_ru(R4, R4);
            double R17 = iv_mul_ru(iv_mul_ru(R8, R8), R);
            double rem = iv_mul_ru(R17, 8.434371789e-15); /* > 3 / 17! */
            s = iv_add(s, iv_mk(-rem, rem));
            if (s.lo < 0.0) s.lo = 0.0;
        }
        return iv_mk(iv_ldexp_rd(s.lo, m), iv_ldexp_ru(s.hi, m));
    }
}

static iv IV_EXP32_TBL[32];
static int iv_exp32_ready = 0;

/* Fast table-reduced exp(x): x = (32*q + j)*(ln2/32) + r, |r| <= ln2/64 < 0.0109 */
static iv iv_exp_pt(double x) {
    if (!iv_exp32_ready) return iv_exp_pt_ref(x);
    if (x > 709.0) return iv_mk(1e307, IV_INF_VAL);
    if (x < -745.0) return iv_mk(0.0, iv_u2d(0x0000000000000001ULL));
    {
        static const iv IF2 = { 0x1.0000000000000p-1,  0x1.0000000000000p-1  };
        static const iv IF3 = { 0x1.5555555555555p-3,  0x1.5555555555556p-3  };
        static const iv IF4 = { 0x1.5555555555555p-5,  0x1.5555555555556p-5  };
        static const iv IF5 = { 0x1.1111111111111p-7,  0x1.1111111111112p-7  };
        static const iv IF6 = { 0x1.6c16c16c16c16p-10, 0x1.6c16c16c16c17p-10 };
        double kf = iv_floor(iv_add_ru(iv_mul_ru(x, 46.16624130844683), 0.5)); /* x * 32 / ln2 */
        int k = (int)kf;
        int j = k & 31;
        int q = (k - j) >> 5;
        iv ln2_32 = iv_mk(iv_ldexp_rd(IV_LN2_LO, -5), iv_ldexp_ru(IV_LN2_HI, -5));
        iv r = iv_sub(iv_pt(x), iv_mul(iv_pt(kf), ln2_32));
        iv s = iv_add(IF5, iv_mul(r, IF6));
        s = iv_add(IF4, iv_mul(r, s));
        s = iv_add(IF3, iv_mul(r, s));
        s = iv_add(IF2, iv_mul(r, s));
        s = iv_add(iv_pt(1.0), iv_mul(r, iv_add(iv_pt(1.0), iv_mul(r, s))));
        {
            double R = iv_mag(r);
            double R2 = iv_mul_ru(R, R);
            double R4 = iv_mul_ru(R2, R2);
            double R7 = iv_mul_ru(iv_mul_ru(R4, R2), R);
            double rem = iv_mul_ru(R7, 2.2e-4); /* > 1.1 / 7! for |r| <= 0.02 */
            s = iv_add(s, iv_mk(-rem, rem));
            if (s.lo < 0.0) s.lo = 0.0;
        }
        s = iv_mul(IV_EXP32_TBL[j], s);
        return iv_mk(iv_ldexp_rd(s.lo, q), iv_ldexp_ru(s.hi, q));
    }
}
static IV_INL iv iv_exp(iv a) {
    iv l = iv_exp_pt(a.lo), h = iv_exp_pt(a.hi);
    return iv_mk(l.lo, h.hi);
}

/* Exact 53-bit IEEE-754 enclosures of 1/(2k+1) for k = 0..10 (zero divisions in log/atan loops) */
static const iv IV_INV_ODD[11] = {
    { 0x1.0000000000000p+0, 0x1.0000000000000p+0 }, /* 1/1  */
    { 0x1.5555555555555p-2, 0x1.5555555555556p-2 }, /* 1/3  */
    { 0x1.9999999999999p-3, 0x1.999999999999ap-3 }, /* 1/5  */
    { 0x1.2492492492492p-3, 0x1.2492492492493p-3 }, /* 1/7  */
    { 0x1.c71c71c71c71cp-4, 0x1.c71c71c71c71dp-4 }, /* 1/9  */
    { 0x1.745d1745d1745p-4, 0x1.745d1745d1746p-4 }, /* 1/11 */
    { 0x1.3b13b13b13b13p-4, 0x1.3b13b13b13b14p-4 }, /* 1/13 */
    { 0x1.1111111111111p-4, 0x1.1111111111112p-4 }, /* 1/15 */
    { 0x1.e1e1e1e1e1e1ep-5, 0x1.e1e1e1e1e1e1fp-5 }, /* 1/17 */
    { 0x1.af286bca1af28p-5, 0x1.af286bca1af29p-5 }, /* 1/19 */
    { 0x1.8618618618618p-5, 0x1.8618618618619p-5 }  /* 1/21 */
};

/* Simultaneous sinh(x) and cosh(x) for x >= 0 via a single iv_exp_pt call */
static void iv_sinhcosh_pt(double x, iv *shout, iv *chout) {
    if (x <= 0.0) {
        *shout = iv_pt(0.0);
        *chout = iv_pt(1.0);
        return;
    }
    if (x <= 0.25) {
        /* Odd/even Taylor series with precomputed 1/k! enclosures (zero divisions) */
        static const iv IF2  = { 0x1.0000000000000p-1,  0x1.0000000000000p-1  };
        static const iv IF3  = { 0x1.5555555555555p-3,  0x1.5555555555556p-3  };
        static const iv IF4  = { 0x1.5555555555555p-5,  0x1.5555555555556p-5  };
        static const iv IF5  = { 0x1.1111111111111p-7,  0x1.1111111111112p-7  };
        static const iv IF6  = { 0x1.6c16c16c16c16p-10, 0x1.6c16c16c16c17p-10 };
        static const iv IF7  = { 0x1.a01a01a01a01ap-13, 0x1.a01a01a01a01bp-13 };
        static const iv IF8  = { 0x1.a01a01a01a01ap-16, 0x1.a01a01a01a01bp-16 };
        static const iv IF9  = { 0x1.71de3a556c733p-19, 0x1.71de3a556c734p-19 };
        static const iv IF10 = { 0x1.27e4fb7789f5cp-22, 0x1.27e4fb7789f5dp-22 };
        static const iv IF11 = { 0x1.ae64567f544e3p-26, 0x1.ae64567f544e4p-26 };
        static const iv IF12 = { 0x1.1eed8eff8d897p-29, 0x1.1eed8eff8d898p-29 };
        iv X = iv_pt(x), X2 = iv_mk(iv_mul_rd(x, x), iv_mul_ru(x, x));
        iv s = iv_add(IF9, iv_mul(X2, IF11));
        s = iv_add(IF7, iv_mul(X2, s));
        s = iv_add(IF5, iv_mul(X2, s));
        s = iv_add(IF3, iv_mul(X2, s));
        s = iv_mul(X, iv_add(iv_pt(1.0), iv_mul(X2, s)));
        iv c = iv_add(IF10, iv_mul(X2, IF12));
        c = iv_add(IF8, iv_mul(X2, c));
        c = iv_add(IF6, iv_mul(X2, c));
        c = iv_add(IF4, iv_mul(X2, c));
        c = iv_add(IF2, iv_mul(X2, c));
        c = iv_add(iv_pt(1.0), iv_mul(X2, c));
        /* Remainders for x <= 0.25: sinh <= 2 x^13/13!, cosh <= 2 x^14/14! */
        {
            double X4 = iv_mul_ru(X2.hi, X2.hi);
            double X8 = iv_mul_ru(X4, X4);
            double X12 = iv_mul_ru(X8, X4);
            double rs = iv_mul_ru(iv_mul_ru(X12, x), 0x1.6124613a86d0ap-32); /* > 2/13! */
            double rc = iv_mul_ru(iv_mul_ru(X12, X2.hi), 0x1.93974a8c07c9ep-36); /* > 2/14! */
            s = iv_add(s, iv_mk(0.0, rs));
            c = iv_add(c, iv_mk(0.0, rc));
        }
        if (s.lo < 0.0) s.lo = 0.0;
        if (c.lo < 1.0) c.lo = 1.0;
        *shout = s;
        *chout = c;
        return;
    }
    {
        iv e = iv_exp_pt(x);
        iv inv = iv_div(iv_pt(1.0), e);
        iv d = iv_sub(e, inv);
        iv s = iv_add(e, inv);
        iv sh = iv_mk(iv_ldexp_rd(d.lo, -1), iv_ldexp_ru(d.hi, -1));
        iv ch = iv_mk(iv_ldexp_rd(s.lo, -1), iv_ldexp_ru(s.hi, -1));
        if (sh.lo < 0.0) sh.lo = 0.0;
        if (ch.lo < 1.0) ch.lo = 1.0;
        *shout = sh;
        *chout = ch;
    }
}

/* sinh(x), cosh(x) */
static iv iv_sinh_pt(double x) {
    iv sh, ch;
    if (x < 0.0) { iv_sinhcosh_pt(-x, &sh, &ch); return iv_neg(sh); }
    iv_sinhcosh_pt(x, &sh, &ch);
    return sh;
}
static iv iv_cosh_pt(double x) {
    iv sh, ch;
    iv_sinhcosh_pt(iv_fabs(x), &sh, &ch);
    return ch;
}

/* log(x) for x > 0 via x = 2^m * y, y in [sqrt(2)/2, sqrt(2)], t = (y-1)/(y+1) */
static iv iv_log_pt(double x) {
    uint64_t u;
    int m;
    double y;
    if (!(x > 0.0) || !iv_isfinite(x)) return iv_mk(-IV_INF_VAL, IV_INF_VAL);
    u = iv_d2u(x);
    m = (int)((u >> 52) & 0x7ffU) - 1023;
    if (m == -1023) {
        x = iv_ldexp(x, 60);
        u = iv_d2u(x);
        m = (int)((u >> 52) & 0x7ffU) - 1023 - 60;
    }
    y = iv_u2d((u & 0x000fffffffffffffULL) | 0x3ff0000000000000ULL);
    if (y > 1.4142135623730951) {
        y *= 0.5;
        m += 1;
    }
    {
        iv Y = iv_pt(y);
        iv t = iv_div(iv_sub(Y, iv_pt(1.0)), iv_add(Y, iv_pt(1.0)));
        iv s = iv_sqr(t);
        iv acc = IV_INV_ODD[9];
        int k;
        for (k = 8; k >= 0; k--) {
            acc = iv_add(IV_INV_ODD[k], iv_mul(s, acc));
        }
        acc = iv_mul(iv_mk(iv_ldexp_rd(t.lo, 1), iv_ldexp_ru(t.hi, 1)), acc);
        {
            double T = iv_mag(t);
            double T2 = iv_mul_ru(T, T), T4 = iv_mul_ru(T2, T2), T8 = iv_mul_ru(T4, T4);
            double T21 = iv_mul_ru(iv_mul_ru(T8, T8), iv_mul_ru(T4, T));
            double den = iv_mul_rd(21.0, iv_sub_rd(1.0, T2));
            double rem = iv_div_ru(iv_mul_ru(2.0, T21), den);
            acc = iv_add(acc, iv_mk(-rem, rem));
        }
        return iv_add(iv_mul(iv_pt((double)m), iv_ln2_iv()), acc);
    }
}
static IV_INL iv iv_log(iv a) {
    iv l = iv_log_pt(a.lo), h = iv_log_pt(a.hi);
    return iv_mk(l.lo, h.hi);
}

/* asinh(x) = log(x + sqrt(x^2 + 1)) for x >= 0 */
static IV_INL iv iv_asinh_pos(iv a) {
    return iv_log(iv_add(a, iv_sqrt(iv_add(iv_sqr(a), iv_pt(1.0)))));
}

/* Certified positive integer powers and n-th roots (zero libm) */
static double iv_pow_int_ru(double x, int n) {
    double r = 1.0;
    int i;
    for (i = 0; i < n; i++) r = iv_mul_ru(r, x);
    return r;
}
static double iv_pow_int_rd(double x, int n) {
    double r = 1.0;
    int i;
    for (i = 0; i < n; i++) r = iv_mul_rd(r, x);
    return r;
}
static double iv_root_dn(double a, int n) {
    if (!(a > 0.0)) return 0.0;
    if (n == 1) return a;
    if (n == 2) return iv_sqrt_rd(a);
    if (n == 3) return iv_cbrt_pt_lo(a);
    {
        iv lg = iv_log_pt(a);
        iv est = iv_exp(iv_div(lg, iv_pt((double)n)));
        double c = est.lo;
        while (c > 0.0 && iv_pow_int_ru(c, n) > a) c = iv_bit_dn1(c);
        while (iv_pow_int_ru(iv_bit_up1(c), n) <= a) c = iv_bit_up1(c);
        return c;
    }
}
static double iv_root_up(double a, int n) {
    if (!(a > 0.0)) return 0.0;
    if (n == 1) return a;
    if (n == 2) return iv_sqrt_ru(a);
    if (n == 3) return iv_cbrt_pt_hi(a);
    {
        double c = iv_root_dn(a, n);
        if (iv_pow_int_rd(c, n) >= a) return c;
        c = iv_bit_up1(c);
        while (iv_pow_int_rd(c, n) < a) c = iv_bit_up1(c);
        return c;
    }
}

/* Reference sin(x) and cos(x) for x in [0, pi/2] via quarter-angle u = x/4 <= 0.393 + 2 doublings */
static void iv_sincos_pt_q1_ref(double x, iv *sout, iv *cout) {
    static const iv IF2  = { 0x1.0000000000000p-1,  0x1.0000000000000p-1  };
    static const iv IF3  = { 0x1.5555555555555p-3,  0x1.5555555555556p-3  };
    static const iv IF4  = { 0x1.5555555555555p-5,  0x1.5555555555556p-5  };
    static const iv IF5  = { 0x1.1111111111111p-7,  0x1.1111111111112p-7  };
    static const iv IF6  = { 0x1.6c16c16c16c16p-10, 0x1.6c16c16c16c17p-10 };
    static const iv IF7  = { 0x1.a01a01a01a01ap-13, 0x1.a01a01a01a01bp-13 };
    static const iv IF8  = { 0x1.a01a01a01a01ap-16, 0x1.a01a01a01a01bp-16 };
    static const iv IF9  = { 0x1.71de3a556c733p-19, 0x1.71de3a556c734p-19 };
    static const iv IF10 = { 0x1.27e4fb7789f5cp-22, 0x1.27e4fb7789f5dp-22 };
    static const iv IF11 = { 0x1.ae64567f544e3p-26, 0x1.ae64567f544e4p-26 };
    static const iv IF12 = { 0x1.1eed8eff8d897p-29, 0x1.1eed8eff8d898p-29 };
    static const iv IF13 = { 0x1.6124613a86d09p-33, 0x1.6124613a86d0ap-33 };
    double u = x * 0.25; /* exact scaling by 2^-2 */
    iv U = iv_pt(u);
    iv U2 = iv_mk(iv_mul_rd(u, u), iv_mul_ru(u, u));
    iv U4 = iv_mk(iv_mul_rd(U2.lo, U2.lo), iv_mul_ru(U2.hi, U2.hi));
    iv sp = iv_add(iv_pt(1.0), iv_mul(U4, iv_add(IF5, iv_mul(U4, iv_add(IF9, iv_mul(U4, IF13))))));
    iv sm = iv_mul(U2, iv_add(IF3, iv_mul(U4, iv_add(IF7, iv_mul(U4, IF11)))));
    iv s  = iv_mul(U, iv_sub(sp, sm));
    iv cp = iv_add(iv_pt(1.0), iv_mul(U4, iv_add(IF4, iv_mul(U4, iv_add(IF8, iv_mul(U4, IF12))))));
    iv cm = iv_mul(U2, iv_add(IF2, iv_mul(U4, iv_add(IF6, iv_mul(U4, IF10)))));
    iv c  = iv_sub(cp, cm);
    {
        double U8u = iv_mul_ru(U4.hi, U4.hi);
        double U14u = iv_mul_ru(iv_mul_ru(U8u, U4.hi), U2.hi);
        double U15u = iv_mul_ru(U14u, u);
        double rs = iv_mul_ru(U15u, 0x1.ae7f3e733b820p-41);
        double rc = iv_mul_ru(U14u, 0x1.93974a8c07c9ep-37);
        s = iv_add(s, iv_mk(-rs, rs));
        c = iv_add(c, iv_mk(-rc, rc));
    }
    {
        iv s2 = iv_mul(s, c); s2 = iv_mk(iv_ldexp_rd(s2.lo, 1), iv_ldexp_ru(s2.hi, 1));
        iv ss = iv_sqr(s);
        iv c2 = iv_sub(iv_pt(1.0), iv_mk(iv_ldexp_rd(ss.lo, 1), iv_ldexp_ru(ss.hi, 1)));
        iv s4 = iv_mul(s2, c2); s4 = iv_mk(iv_ldexp_rd(s4.lo, 1), iv_ldexp_ru(s4.hi, 1));
        iv s2s = iv_sqr(s2);
        iv c4 = iv_sub(iv_pt(1.0), iv_mk(iv_ldexp_rd(s2s.lo, 1), iv_ldexp_ru(s2s.hi, 1)));
        if (s4.lo < 0.0) s4.lo = 0.0;
        if (s4.hi > 1.0) s4.hi = 1.0;
        if (c4.lo < 0.0) c4.lo = 0.0;
        if (c4.hi > 1.0) c4.hi = 1.0;
        *sout = s4; *cout = c4;
    }
}

/* Reference atan(x) for x in [0, 1] via two half-angle reductions to [0, tan(pi/16)] < 0.2 */
static iv iv_atan_pt_unit_ref(double x) {
    iv y, u, u2, acc;
    if (x <= 0.0) return iv_pt(0.0);
    y = iv_pt(x);
    u = iv_div(y, iv_add(iv_pt(1.0), iv_sqrt(iv_add(iv_pt(1.0), iv_sqr(y)))));
    u = iv_div(u, iv_add(iv_pt(1.0), iv_sqrt(iv_add(iv_pt(1.0), iv_sqr(u)))));
    u2 = iv_sqr(u);
    acc = IV_INV_ODD[10];
    {
        int k;
        for (k = 9; k >= 0; k--) {
            acc = iv_sub(IV_INV_ODD[k], iv_mul(u2, acc));
        }
        acc = iv_mul(u, acc);
        {
            double U = iv_mag(u);
            double U2 = iv_mul_ru(U, U), U4 = iv_mul_ru(U2, U2), U8 = iv_mul_ru(U4, U4);
            double U23 = iv_mul_ru(iv_mul_ru(U8, U8), iv_mul_ru(U4, iv_mul_ru(U2, U)));
            double rem = iv_div_ru(U23, 23.0);
            acc = iv_add(acc, iv_mk(-rem, rem));
        }
    }
    return iv_mk(iv_ldexp_rd(acc.lo, 2), iv_ldexp_ru(acc.hi, 2));
}

/* Self-initialized lookup tables (built at startup from the zero-libm reference Taylor series) */
static iv IV_ATAN_TBL[17];
static iv IV_SIN_TBL[17];
static iv IV_COS_TBL[17];
static iv IV_PI32_TBL[17];
static int iv_tables_ready = 0;

static void iv_init_tables(void) {
    int j;
    iv pi32 = iv_mk(iv_ldexp_rd(IV_PI_LO, -5), iv_ldexp_ru(IV_PI_HI, -5));
    iv ln2_32 = iv_mk(iv_ldexp_rd(IV_LN2_LO, -5), iv_ldexp_ru(IV_LN2_HI, -5));
    for (j = 0; j < 32; j++) {
        if (j == 0) {
            IV_EXP32_TBL[j] = iv_pt(1.0);
        } else {
            iv arg = iv_mul(iv_pt((double)j), ln2_32);
            iv e1 = iv_exp_pt_ref(arg.lo);
            iv e2 = iv_exp_pt_ref(arg.hi);
            IV_EXP32_TBL[j] = iv_mk(e1.lo, e2.hi);
        }
    }
    iv_exp32_ready = 1;
    for (j = 0; j <= 16; j++) {
        IV_ATAN_TBL[j] = iv_atan_pt_unit_ref((double)j * 0.0625);
        IV_PI32_TBL[j] = iv_mul(iv_pt((double)j), pi32);
        if (j == 0) {
            IV_SIN_TBL[j] = iv_pt(0.0);
            IV_COS_TBL[j] = iv_pt(1.0);
        } else if (j == 16) {
            IV_SIN_TBL[j] = iv_pt(1.0);
            IV_COS_TBL[j] = iv_pt(0.0);
        } else {
            iv s1, c1, s2, c2;
            iv_sincos_pt_q1_ref(IV_PI32_TBL[j].lo, &s1, &c1);
            iv_sincos_pt_q1_ref(IV_PI32_TBL[j].hi, &s2, &c2);
            /* On [0, pi/2], sin is increasing and cos is decreasing */
            IV_SIN_TBL[j] = iv_mk(s1.lo, s2.hi);
            IV_COS_TBL[j] = iv_mk(c2.lo, c1.hi);
        }
    }
    iv_tables_ready = 1;
}

/* Fast table-reduced sin(x), cos(x) for x in [0, pi/2], |r| <= pi/64 < 0.05 */
static void iv_sincos_pt_q1(double x, iv *sout, iv *cout) {
    if (!iv_tables_ready) {
        iv_sincos_pt_q1_ref(x, sout, cout);
        return;
    }
    {
        static const iv IF2 = { 0x1.0000000000000p-1,  0x1.0000000000000p-1  };
        static const iv IF3 = { 0x1.5555555555555p-3,  0x1.5555555555556p-3  };
        static const iv IF4 = { 0x1.5555555555555p-5,  0x1.5555555555556p-5  };
        static const iv IF5 = { 0x1.1111111111111p-7,  0x1.1111111111112p-7  };
        static const iv IF6 = { 0x1.6c16c16c16c16p-10, 0x1.6c16c16c16c17p-10 };
        static const iv IF7 = { 0x1.a01a01a01a01ap-13, 0x1.a01a01a01a01bp-13 };
        static const iv IF8 = { 0x1.a01a01a01a01ap-16, 0x1.a01a01a01a01bp-16 };
        int j = (int)iv_floor(iv_add_ru(iv_mul_ru(x, 10.185916357881302), 0.5));
        iv r, r2, sr, cr, s, c;
        double R, R2, R4, R8, rs, rc;
        if (j < 0) j = 0;
        if (j > 16) j = 16;
        r = iv_sub(iv_pt(x), IV_PI32_TBL[j]);
        r2 = iv_sqr(r);
        /* sin(r) = r * (1 - r2*(1/3! - r2*(1/5! - r2/7!))) + rem_s, |rem_s| <= |r|^9 / 9! */
        sr = iv_mul(r, iv_sub(iv_pt(1.0), iv_mul(r2, iv_sub(IF3, iv_mul(r2, iv_sub(IF5, iv_mul(r2, IF7)))))));
        /* cos(r) = 1 - r2*(1/2! - r2*(1/4! - r2*(1/6! - r2/8!))) + rem_c, |rem_c| <= |r|^10 / 10! */
        cr = iv_sub(iv_pt(1.0), iv_mul(r2, iv_sub(IF2, iv_mul(r2, iv_sub(IF4, iv_mul(r2, iv_sub(IF6, iv_mul(r2, IF8))))))));
        R = iv_mag(r);
        R2 = iv_mul_ru(R, R);
        R4 = iv_mul_ru(R2, R2);
        R8 = iv_mul_ru(R4, R4);
        rs = iv_mul_ru(iv_mul_ru(R8, R), 0x1.71de3a556c734p-19); /* > 1/9! */
        rc = iv_mul_ru(iv_mul_ru(R8, R2), 0x1.27e4fb7789f5dp-22); /* > 1/10! */
        sr = iv_add(sr, iv_mk(-rs, rs));
        cr = iv_add(cr, iv_mk(-rc, rc));
        s = iv_add(iv_mul(IV_SIN_TBL[j], cr), iv_mul(IV_COS_TBL[j], sr));
        c = iv_sub(iv_mul(IV_COS_TBL[j], cr), iv_mul(IV_SIN_TBL[j], sr));
        if (s.lo < 0.0) s.lo = 0.0;
        if (s.hi > 1.0) s.hi = 1.0;
        if (c.lo < 0.0) c.lo = 0.0;
        if (c.hi > 1.0) c.hi = 1.0;
        *sout = s;
        *cout = c;
    }
}

/* sin(x), cos(x) for x in [0, IV_PI_HI] (handles Q1, Q2, and the 1-ulp straddle at pi) */
static void iv_sincos_pt_0_pi(double x, iv *sout, iv *cout) {
    if (x <= 0.0) { *sout = iv_pt(0.0); *cout = iv_pt(1.0); return; }
    if (x <= 1.5707963267948965) {
        iv_sincos_pt_q1(x, sout, cout);
        return;
    }
    if (x <= IV_PI_LO) {
        iv y = iv_sub(iv_pi_iv(), iv_pt(x));
        iv s1, c1;
        double dy;
        if (y.lo < 0.0) y.lo = 0.0;
        if (y.hi > 1.5707963267948966) y.hi = 1.5707963267948966;
        dy = iv_sub_ru(y.hi, y.lo);
        iv_sincos_pt_q1(y.lo, &s1, &c1);
        /* On [0, pi/2], 0 <= sin'(t) <= 1 and -1 <= cos'(t) <= 0 */
        {
            double shi = iv_add_ru(s1.hi, dy);
            double clo = iv_sub_rd(c1.lo, dy);
            if (shi > 1.0) shi = 1.0;
            if (clo < 0.0) clo = 0.0;
            *sout = iv_mk(s1.lo, shi);
            *cout = iv_mk(-c1.hi, -clo);
        }
        return;
    }
    {
        /* x in (IV_PI_LO, IV_PI_HI]: straddles pi, |x - pi| <= 1e-15 */
        double d = iv_sub_ru(x, IV_PI_LO);
        double d2 = iv_mul_ru(d, d);
        *sout = iv_mk(-d, d);
        *cout = iv_mk(-1.0, iv_add_ru(-1.0, d2));
    }
}

/* Fast table-reduced atan(y) for y in [0, 1]: |u| <= 1/32, 5-term Taylor (zero sqrt!) */
static iv iv_atan_pt_unit(double y) {
    if (y <= 0.0) return iv_pt(0.0);
    if (!iv_tables_ready) return iv_atan_pt_unit_ref(y);
    {
        int j = (int)iv_floor(iv_add_ru(iv_mul_ru(y, 16.0), 0.5));
        double tj;
        iv u, u2, acc;
        double U, U2, U4, U11, rem;
        if (j < 0) j = 0;
        if (j > 16) j = 16;
        tj = (double)j * 0.0625; /* exact dyadic */
        /* u = (y - tj) / (1 + y * tj), exact identity atan(y) = atan(tj) + atan(u) */
        u = iv_div(iv_sub(iv_pt(y), iv_pt(tj)), iv_add(iv_pt(1.0), iv_mul(iv_pt(y), iv_pt(tj))));
        u2 = iv_sqr(u);
        acc = iv_mul(u, iv_sub(IV_INV_ODD[0], iv_mul(u2, iv_sub(IV_INV_ODD[1],
              iv_mul(u2, iv_sub(IV_INV_ODD[2], iv_mul(u2, iv_sub(IV_INV_ODD[3],
              iv_mul(u2, IV_INV_ODD[4])))))))));
        U = iv_mag(u);
        U2 = iv_mul_ru(U, U);
        U4 = iv_mul_ru(U2, U2);
        U11 = iv_mul_ru(iv_mul_ru(U4, U4), iv_mul_ru(U2, U));
        rem = iv_mul_ru(U11, IV_INV_ODD[5].hi); /* >= |u|^11 / 11 */
        return iv_add(IV_ATAN_TBL[j], iv_add(acc, iv_mk(-rem, rem)));
    }
}

/* atan(x) for x in R */
static iv iv_atan_pt(double x) {
    int neg = 0, inv = 0;
    iv r;
    if (x == 0.0) return iv_pt(0.0);
    if (!iv_isfinite(x)) {
        iv hp = iv_mk(iv_ldexp_rd(IV_PI_LO, -1), iv_ldexp_ru(IV_PI_HI, -1));
        return x > 0.0 ? hp : iv_neg(hp);
    }
    if (x < 0.0) { neg = 1; x = -x; }
    if (x > 1.0) {
        inv = 1;
        /* atan(x) = pi/2 - atan(1/x): 1/x in [RD(1/x), RU(1/x)] */
        {
            iv l = iv_atan_pt_unit(iv_div_rd(1.0, x));
            iv h = iv_atan_pt_unit(iv_div_ru(1.0, x));
            r = iv_mk(l.lo, h.hi);
        }
    } else {
        r = iv_atan_pt_unit(x);
    }
    if (inv) {
        iv halfpi = iv_mk(iv_ldexp_rd(IV_PI_LO, -1), iv_ldexp_ru(IV_PI_HI, -1));
        r = iv_sub(halfpi, r);
    }
    if (neg) r = iv_neg(r);
    return r;
}
static IV_INL iv iv_atan(iv a) {
    iv l = iv_atan_pt(a.lo), h = iv_atan_pt(a.hi);
    return iv_mk(l.lo, h.hi);
}

/* Certified upper bound on atan2(y, x) for y in [y_lo, y_hi] (y >= 0), x in [x_lo, x_hi] */
static IV_INL double iv_atan2_up(double y_lo, double y_hi, double x_lo, double x_hi) {
    (void)x_hi;
    if (y_lo < 0.0) y_lo = 0.0;
    if (x_lo > 0.0) {
        if (y_hi <= 0.0) return 0.0;
        if (y_hi <= x_lo) {
            double q_hi = iv_div_ru(y_hi, x_lo);
            double a_hi = (q_hi <= 1.0) ? iv_atan_pt_unit(q_hi).hi : iv_atan_pt(q_hi).hi;
            return a_hi > IV_PI_HI ? IV_PI_HI : a_hi;
        } else {
            /* atan(y_hi / x_lo) = pi/2 - atan(x_lo / y_hi) <= pi/2 - atan(RD(x_lo / y_hi)) */
            double r_lo = iv_div_rd(x_lo, y_hi);
            double a_lo = (r_lo <= 1.0) ? iv_atan_pt_unit(r_lo).lo : iv_atan_pt(r_lo).lo;
            double res = iv_sub_ru(iv_ldexp_ru(IV_PI_HI, -1), a_lo);
            return res > IV_PI_HI ? IV_PI_HI : res;
        }
    }
    if (x_lo == 0.0) {
        if (y_hi <= 0.0) return 0.0;
        return iv_ldexp_ru(IV_PI_HI, -1);
    }
    /* x_lo < 0: atan2(y, x_lo) = pi - atan(y / (-x_lo)), decreasing in y */
    if (y_lo <= 0.0) return IV_PI_HI;
    {
        double ax = -x_lo;
        if (y_lo <= ax) {
            double q_lo = iv_div_rd(y_lo, ax);
            double a_lo = (q_lo <= 1.0) ? iv_atan_pt_unit(q_lo).lo : iv_atan_pt(q_lo).lo;
            double res = iv_sub_ru(IV_PI_HI, a_lo);
            return res > IV_PI_HI ? IV_PI_HI : res;
        } else {
            /* pi - (pi/2 - atan(ax / y_lo)) = pi/2 + atan(ax / y_lo) */
            double r_hi = iv_div_ru(ax, y_lo);
            double a_hi = (r_hi <= 1.0) ? iv_atan_pt_unit(r_hi).hi : iv_atan_pt(r_hi).hi;
            double res = iv_add_ru(iv_ldexp_ru(IV_PI_HI, -1), a_hi);
            return res > IV_PI_HI ? IV_PI_HI : res;
        }
    }
}

/* Certified zero-libm atanh(x) = (1/2) * log((1 + x) / (1 - x)) for |x| < 1 */
static IV_INL iv iv_atanh_pt(double x) {
    iv num, den, lg;
    if (x == 0.0) return iv_pt(0.0);
    num = iv_add(iv_pt(1.0), iv_pt(x));
    den = iv_sub(iv_pt(1.0), iv_pt(x));
    lg = iv_log(iv_div(num, den));
    return iv_mk(iv_ldexp_rd(lg.lo, -1), iv_ldexp_ru(lg.hi, -1));
}

/* Certified zero-libm acos(x) for x in [-1, 1] via atan(sqrt(1-x^2)/x) */
static iv iv_acos_pt(double x) {
    iv halfpi = iv_mk(iv_ldexp_rd(IV_PI_LO, -1), iv_ldexp_ru(IV_PI_HI, -1));
    if (x >= 1.0) return iv_pt(0.0);
    if (x <= -1.0) return iv_pi_iv();
    if (x == 0.0) return halfpi;
    if (x < 0.0) {
        iv pos = iv_acos_pt(-x);
        iv r = iv_sub(iv_pi_iv(), pos);
        if (r.lo < 0.0) r.lo = 0.0;
        if (r.hi > IV_PI_HI) r.hi = IV_PI_HI;
        return r;
    }
    {
        iv s = iv_sqrt(iv_sub(iv_pt(1.0), iv_sqr(iv_pt(x))));
        iv q = iv_div(s, iv_pt(x));
        iv r = iv_atan(q);
        if (r.lo < 0.0) r.lo = 0.0;
        if (r.hi > halfpi.hi) r.hi = halfpi.hi;
        return r;
    }
}

/* Certified zero-libm x^p for x >= 0, p > 0 */
static IV_INL iv iv_pow_pos_pt(double x, double p) {
    if (!(x > 0.0)) return iv_pt(0.0);
    return iv_exp(iv_mul(iv_pt(p), iv_log_pt(x)));
}

#endif /* IV_ZEROLIBM_PRIMITIVES_ONLY */

#endif /* IV_ZEROLIBM_H */
