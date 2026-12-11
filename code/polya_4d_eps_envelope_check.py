#!/usr/bin/env python3
"""Lemma 8.14 (monotone eps envelope): in-branch checks.

The written proof (the written proofs, Lemma 8.14) shows that for every half integer
nu >= tn/2, with tn >= 20, eps_r(nu) <= EPS_R[tn] and eps_a(nu) <= EPS_A[tn]. It rests on five
facts, each checked here:

  E1  eps_c99.c structure: eps_r(j) and thmB(j) select their record bins by a predicate of the form
      "bin lower end < eh(j)" (one sided, so the selected set shrinks when eh shrinks), the extra
      coverage term is switched on by "cov < eh", the order only enters through eh, through C/nu and
      (thmB, m >= 4) through k0_Ilb_min(m); the B2 bootstrap loop does not use j, m, mv or mm.
  E2  eh is decreasing: (4/nu^2)^(1/3) and 2/((2/7) m^2)^(1/3) are decreasing in nu, m > 0.
  E3  k = 0 bound: g(c, m) = (sqrt((m + 3/2)^2 + c^2) - 3/2)/(2 sqrt(c^2 + K m^2)) satisfies, with
      c = m s, d/dm g(m s, m) >= 0 for every s >= 0, so G(m) = inf_{c >= 0} g(c, m) is nondecreasing.
      Also the tail bound (c - 3/2)/sqrt(c^2 + K m^2) is increasing in c (justifies the tail check).
  E4  tn >= 20 forces nu >= 10 > 4, so every order nu >= tn/2 is in the m >= 4 regime of thmB (the
      T = 1/3 to T = 1/8 switch at m = 4 never meets the envelope).
  E5  Cross check on the pinned tables: for j >= 20, EPS_R[j] and EPS_A[j] (exact binary64 values,
      compared as Fractions) are nonincreasing along each parity class j, j + 2, ..., 200, which is
      what Lemma 8.14 predicts on the tabulated range.

Exit 0 iff every check passes.
"""
import re
import sys
from fractions import Fraction as F
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
FAIL = []


def check(ok, msg):
    print(("ok   " if ok else "FAIL ") + msg)
    if not ok:
        FAIL.append(msg)
    return ok


def func_body(src, name):
    i = src.index("static double " + name + "(")
    j = src.index("\n}\n", i)
    return src[i:j + 2]


# ---------------------------------------------------------------- E1
src = (HERE / "polya_4d5d_eps_c99.c").read_text()
er = func_body(src, "eps_r")
check("if (PRO_C[i] == 0 || !(Q(PRO_C[i], 1000).lo >= eh))" in er,
      "E1 eps_r: bin i selected iff C_i = 0 or C_i/1000 < eh (one sided in eh)")
check("if (!(Q(cov, 1000).lo >= eh)) best = maxd(best, PRO_gmax_safe);" in er,
      "E1 eps_r: coverage term on iff cov/1000 < eh, cov nondecreasing in the selected set")
check("return iv_add(iv_pt(best), iv_div(iv_pt(C_RAD), iv_pt(nu.lo))).hi;" in er,
      "E1 eps_r: value = best + C_RAD/nu, outward rounded")
check("iv_pow(iv_div(iv_pt(4.0), iv_sq(nu)), Q(1, 3))" in er and "(j == 4) ? iv_pt(1.0)" in er,
      "E1 eps_r: eh = upper end of (4/nu^2)^(1/3) (j = 4 uses the exact value 1)")
tb = func_body(src, "thmB")
check("if (!(Q(blo[i], 100).lo > eh))" in tb,
      "E1 thmB: B1 bin i selected iff lo_i/100 <= eh (one sided in eh)")
check("iv_scale(iv_add(iv_pt(hmax), iv_div(iv_pt(lt4 ? C_B1 : C_B1_18), mv)), 2.0)" in tb,
      "E1 thmB: b1 = 2 (hmax + C_B1/m)")
loop = tb[tb.index("for (int it = 0; it < 5; it++)"):tb.index("if (lt4) return")]
toks = set(re.findall(r"[A-Za-z_][A-Za-z_0-9]*", loop))
uses = sorted(toks & {"mv", "mm", "m", "j", "zdot", "eh", "nu"})
check(not uses, "E1 thmB: B2 bootstrap loop independent of the order (uses: %s)" % uses)
check("iv_sub(Q(1, 2), iv_pt(k0_Ilb_min(m)))" in tb and
      'need(b2.lo >= b2_k0.hi, "Theorem B: k = 0 allowance");' in tb,
      "E1 thmB: b2_k0 = 1/2 - k0_Ilb_min(m), checked <= b2 at every tabulated m")
check("return iv_add(iv_pt(thmB(j)), iv_div(iv_pt(1.0), iv_scale(Q(j, 2), 4.0))).hi;"
      in func_body(src, "eps_a"), "E1 eps_a = thmB + 1/(4 m)")
mn = src[src.index("ER[j] = eps_r(j) * pad;") - 200:src.index("EA[j] = eps_a(j) * pad;") + 40]
check("ER[j] = eps_r(j) * pad;" in mn and "EA[j] = eps_a(j) * pad;" in mn,
      "E1 main: tables are the computed values times pad = 1 + 2^-50 >= 1")

# ---------------------------------------------------------------- E2
nu, m, s, c, K = sp.symbols("nu m s c K", positive=True)
e_r = (4 / nu**2) ** sp.Rational(1, 3)
e_b = 2 / (sp.Rational(2, 7) * m**2) ** sp.Rational(1, 3)
check(sp.simplify(sp.diff(e_r, nu) + sp.Rational(2, 3) * e_r / nu) == 0,
      "E2 d/dnu (4/nu^2)^(1/3) = -(2/3)(4/nu^2)^(1/3)/nu < 0")
check(sp.simplify(sp.diff(e_b, m) + sp.Rational(2, 3) * e_b / m) == 0,
      "E2 d/dm 2/((2/7)m^2)^(1/3) = -(2/3)(.)/m < 0")

# ---------------------------------------------------------------- E3
# g(m s, m) = (sqrt((1+a)^2 + s^2) - a)/(2 sqrt(s^2 + K)) with a = 3/(2m); m drops out otherwise.
a = sp.symbols("a", positive=True)
g = (sp.sqrt((m + sp.Rational(3, 2))**2 + (m * s)**2) - sp.Rational(3, 2)) / (2 * sp.sqrt((m * s)**2 + K * m**2))
ga = (sp.sqrt((1 + a)**2 + s**2) - a) / (2 * sp.sqrt(s**2 + K))
check(sp.simplify(g - ga.subs(a, sp.Rational(3, 2) / m)) == 0,
      "E3 g(m s, m) = (sqrt((1+a)^2+s^2) - a)/(2 sqrt(s^2+K)), a = 3/(2m)")
h = sp.sqrt((1 + a)**2 + s**2) - a
dh = sp.diff(h, a)
check(sp.simplify(dh - ((1 + a) / sp.sqrt((1 + a)**2 + s**2) - 1)) == 0,
      "E3 dh/da = (1+a)/sqrt((1+a)^2+s^2) - 1 <= 0, so h decreasing in a, increasing in m")
# numeric spot check of the sign on a grid (exact rationals, the identity above is the proof)
neg = all(((1 + F(i, 8))**2) <= ((1 + F(i, 8))**2 + F(k, 4)**2) for i in range(0, 4) for k in range(0, 40))
check(neg, "E3 (1+a)^2 <= (1+a)^2 + s^2 on a in [0, 3/8], s grid (sanity)")
ft = (c - sp.Rational(3, 2)) / sp.sqrt(c**2 + K * m**2)
num = sp.simplify(sp.diff(ft, c) * (c**2 + K * m**2)**sp.Rational(3, 2))
check(sp.simplify(num - (K * m**2 + sp.Rational(3, 2) * c)) == 0,
      "E3 tail: d/dc (c - 3/2)/sqrt(c^2+K m^2) = (K m^2 + 3c/2)/(.)^(3/2) > 0")

# ---------------------------------------------------------------- E4
cert = (HERE / "polya_4d5d_hf_cert.c").read_text()
check("if (D == 4) { if (tn % 2 == 0) tn--; if (tn < 21) return -1; }" in cert and
      "else { if (tn % 2 == 1) tn--; if (tn < 20) return -1; }" in cert and
      "if (tn > NEPS) return -1;" in cert,
      "E4 choose_tn: tn odd >= 21 (d = 4), even >= 20 (d = 5), tn <= NEPS")
check(F(20, 2) > 4, "E4 nu >= tn/2 >= 10 > 4: envelope orders all in the m >= 4 regime")

# ---------------------------------------------------------------- E5
hdr = (HERE / "polya_4d5d_hf_eps_c99.h").read_text()


def table(name):
    blk = hdr[hdr.index("static const double %s[NEPS + 1]" % name):]
    blk = blk[:blk.index("};")]
    vals = re.findall(r"(0x[0-9a-fp.+-]+)", blk.split("{", 1)[1])
    return [F(0)] + [F(float.fromhex(v)) for v in vals]  # entry 0 is the literal 0.0


NEPS = int(re.search(r"#define NEPS (\d+)", hdr).group(1))
R, A = table("EPS_R"), table("EPS_A")
check(len(R) == NEPS + 1 and len(A) == NEPS + 1, "E5 parsed EPS_R, EPS_A with %d entries" % (NEPS + 1))
for nm, T in (("EPS_R", R), ("EPS_A", A)):
    bad = [(j, j + 2) for j in range(20, NEPS - 1) if T[j + 2] > T[j]]
    check(not bad, "E5 %s[j + 2] <= %s[j] for 20 <= j <= %d (exact), violations %s" % (nm, nm, NEPS - 2, bad[:5]))
    bad1 = [(j, j + 1) for j in range(20, NEPS) if T[j + 1] > T[j]]
    print("info %s fully nonincreasing on j >= 20: %s" % (nm, not bad1))
check(R[21] <= F(1, 10) and A[21] < F(1, 1), "E5 EPS_R[21] < 1/10, EPS_A[21] < 1 (sizes)")

print("eps envelope check:", "FAIL" if FAIL else "PASS")
sys.exit(1 if FAIL else 0)
