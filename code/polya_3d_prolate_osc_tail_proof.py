#!/usr/bin/env python3
"""
Rigorous proofs of the two tail bounds used in polya_3d_prolate_osc_cert.c.

Setting.  Inner integrand (tau variable, w = e^{2 tau} - 1, dtau = dw / (2 (w + 1))):
    d_ub = t1 - t2,  t2 >= 0,  so the part of the integral beyond tau_end = (1/2) ln K is
    at most (1/pi) * int_{K-1}^inf t1(w; b, g b) dw / (2 (w + 1)).
    t1 = rad_t1(w, b, d) in the C code, d = g b, 0 <= g, b <= 1.

(a) Bessel (b = d = 0):  t1 = (5 + w)(w + 1) / (4 w^{5/2}), hence
        (1/pi) int_{K-1}^inf (5 + w)/(8 w^{5/2}) dw = (1/(8 pi)) (10/3 (K-1)^{-3/2} + 2 (K-1)^{-1/2})
                                                    = (3K + 2) / (12 pi (K-1)^{3/2}).

(b) Radial.  Put u = b w, v = d w = g u (0 <= v <= u).  Clearing denominators,
        t1 = (w + 1) (A w + B) / (4 w^{5/2} (1+u)^{5/2} (1+v)^{3/2}),
        A = 1 + 4v + 4u^2 + 2uv + 8u^2 v - 4u v^2 + u^2 v^2,
        B = 5 + 12u + 8v + 12u^2 + 18uv + 20u^2 v + 5u^2 v^2          (checked symbolically below).
    Claim: for all u >= 0 and 0 <= g <= 1 (v = g u):
        A <= CA (1+u)^{5/2} (1+v)^{3/2},   B <= CB (1+u)^{5/2} (1+v)^{3/2},   CA = 4/3, CB = 21/4.
    Both sides are >= 0 (A >= 0 since 4 u v^2 <= 4 u^2 v), so it suffices to prove the squared
    polynomial inequalities F_A = CA^2 (1+u)^5 (1+v)^3 - A^2 >= 0 and F_B likewise, which is done by
    substituting u = s/(1-s), s in [0,1), multiplying by (1-s)^8, and showing the resulting polynomial
    in (s, g) in [0,1]^2 has all Bernstein coefficients >= 0 on every box of an exact rational
    subdivision (Bernstein coefficients bound the polynomial from below).  Then, for every w > 0,
    every b, g in [0,1] (so every pref <= 1 as well):
        t1 <= M(w) = (w + 1)(CA w + CB) / (4 w^{5/2}),
    and
        tail_rad = (1/pi) int_{K-1}^inf M(w) dw / (2 (w+1)) = (1/(8 pi)) (2 CA (K-1)^{-1/2} + (2/3) CB (K-1)^{-3/2}).
    Because pref = sqrt((1-b)/(1-g b)) <= 1 for the radial family, pref * (inner + tail_true) <= pref * inner + tail_rad,
    so the tail needs no pref factor (this also covers the boundary b -> 1, where pref -> 0 but t1 stays bounded).
Exit status 0 on success.
"""
import sys
from fractions import Fraction as Fr
from math import comb, pi, sqrt
import sympy as sp

def require(c, msg):
    if not c:
        raise RuntimeError("FAILED: " + msg)

w, b, g, u, s = sp.symbols("w b g u s", nonnegative=True)
d = g * b
# t1 numerator exactly as in rad_t1
P = (5 + (1 + 12*b + 8*d)*w + (12*b**2 + 18*b*d + 4*d)*w**2 + (4*b**2 + 20*b**2*d + 2*b*d)*w**3
     + (5*b**2*d**2 + 4*b*d*(2*b - d))*w**4 + b**2*d**2*w**5)
v = g*u
A = 1 + 4*v + 4*u**2 + 2*u*v + 8*u**2*v - 4*u*v**2 + u**2*v**2
B = 5 + 12*u + 8*v + 12*u**2 + 18*u*v + 20*u**2*v + 5*u**2*v**2
require(sp.expand(P.subs(b, u/w) - (A*w + B)) == 0, "P = A w + B identity")

CA, CB = sp.Rational(4, 3), sp.Rational(21, 4)

def bern_nonneg(poly, vars_, maxdepth=60):
    """Exact check that poly >= 0 on [0,1]^2 by Bernstein subdivision (Fractions)."""
    x, y = vars_
    p = sp.Poly(poly, x, y)
    nx, ny = p.degree(x), p.degree(y)
    coef = {m: Fr(int(c.p), int(c.q)) for m, c in p.terms()}
    boxes = 0
    stack = [(Fr(0), Fr(1), Fr(0), Fr(1), 0)]
    while stack:
        x0, x1, y0, y1, dep = stack.pop()
        boxes += 1
        # substitute x = x0 + (x1-x0) X, y = y0 + (y1-y0) Y -> coefficients in X, Y
        a = {}
        for (i, j), c in coef.items():
            for k in range(i + 1):
                for l in range(j + 1):
                    val = c * comb(i, k) * x0**(i-k) * (x1-x0)**k * comb(j, l) * y0**(j-l) * (y1-y0)**l
                    a[(k, l)] = a.get((k, l), 0) + val
        mn = None
        for i in range(nx + 1):
            for j in range(ny + 1):
                bc = Fr(0)
                for k in range(i + 1):
                    for l in range(j + 1):
                        ak = a.get((k, l), 0)
                        if ak:
                            bc += ak * Fr(comb(i, k) * comb(j, l), comb(nx, k) * comb(ny, l))
                mn = bc if mn is None or bc < mn else mn
        if mn >= 0:
            continue
        require(dep < maxdepth, "subdivision depth exceeded")
        # corner values equal Bernstein corner coeffs: a negative corner is a true violation
        xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
        if (x1 - x0) >= (y1 - y0):
            stack += [(x0, xm, y0, y1, dep + 1), (xm, x1, y0, y1, dep + 1)]
        else:
            stack += [(x0, x1, y0, ym, dep + 1), (x0, x1, ym, y1, dep + 1)]
    return boxes

for name, X, C in (("A", A, CA), ("B", B, CB)):
    F = C**2 * (1 + u)**5 * (1 + g*u)**3 - X**2
    G = sp.expand(sp.simplify((F.subs(u, s/(1 - s)) * (1 - s)**8)))
    G = sp.expand(sp.cancel(G))
    require(sp.Poly(G, s, g).degree() <= 8 + 4, "degree")
    nb = bern_nonneg(G, (s, g))
    print(f"  {name} <= {C} (1+u)^(5/2) (1+v)^(3/2) for all u>=0, g in [0,1]: proven ({nb} Bernstein boxes)")

def bessel_tail(K):
    return (3*K + 2) / (12*pi*(K - 1)**1.5)

def radial_tail(K, ca=4/3, cb=21/4):
    return (2*ca*(K - 1)**-0.5 + (2/3)*cb*(K - 1)**-1.5) / (8*pi)

# closed forms symbolically
Kk = sp.symbols("K", positive=True)
ca, cb = sp.symbols("c_A c_B", positive=True)
W = sp.symbols("W", positive=True)
M = (W + 1)*(ca*W + cb)/(4*W**sp.Rational(5, 2))
integrand = sp.simplify(M/(2*(W + 1)))
Fanti = -sp.Rational(1, 8)*(2*ca*W**sp.Rational(-1, 2) + sp.Rational(2, 3)*cb*W**sp.Rational(-3, 2))
require(sp.simplify(sp.diff(Fanti, W) - integrand) == 0, "antiderivative")
require(sp.limit(Fanti, W, sp.oo) == 0, "antiderivative limit")
closed = sp.simplify(-Fanti.subs(W, Kk - 1))   # = int_{K-1}^inf integrand
b_int = (5 + W)/(8*W**sp.Rational(5, 2))
Fb = -sp.Rational(1, 8)*(2*W**sp.Rational(-1, 2) + sp.Rational(10, 3)*W**sp.Rational(-3, 2))
require(sp.simplify(sp.diff(Fb, W) - b_int) == 0, "bessel antiderivative")
require(sp.simplify(-Fb.subs(W, Kk - 1) - (3*Kk + 2)/(12*(Kk - 1)**sp.Rational(3, 2))) == 0, "bessel closed form")

# independent numeric spot check: sup over a grid of pref*t1 <= M
import numpy as np
def t1n(wv, bv, dv):
    Pn = (5 + (1+12*bv+8*dv)*wv + (12*bv*bv+18*bv*dv+4*dv)*wv**2 + (4*bv*bv+20*bv*bv*dv+2*bv*dv)*wv**3
          + (5*bv*bv*dv*dv+4*bv*dv*(2*bv-dv))*wv**4 + bv*bv*dv*dv*wv**5)
    return Pn*(wv+1)/(4*wv**2.5*(1+bv*wv)**2.5*(1+dv*wv)**1.5)
bs = np.concatenate([[0.0], np.logspace(-9, 0, 300)]); gs = np.linspace(0, 1, 101)
Bm, Gm = np.meshgrid(bs, gs)
for wv in (29.0, 100.0, 1e3, 1e5):
    lhs = t1n(wv, Bm, Gm*Bm).max(); rhs = (wv+1)*(4/3*wv + 21/4)/(4*wv**2.5)
    require(lhs <= rhs, "numeric spot check")

print("  Bessel tail  (3K+2)/(12 pi (K-1)^{3/2}),  K=60 :", bessel_tail(60.0))
print("  Radial tail  (1/(8 pi)) (2 CA (K-1)^{-1/2} + (2/3) CB (K-1)^{-3/2}), K=30, CA=4/3, CB=21/4 :", radial_tail(30.0))
print("  closed form:", sp.simplify(closed))
print("OK")
