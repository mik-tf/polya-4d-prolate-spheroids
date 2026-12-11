#!/usr/bin/env python3
"""
Exact symbolic proof of the tau-vs-y Langer-term identity for the radial prolate family.

Conventions (taken from polya_3d_prolate_radial_family_check.py and the 3D paper [Per26], section 2):
  mu = radial coordinate, s = S (1 + w) (S = s*, the turning point),
  t = (1/2) ln(s/S), w = e^{2t} - 1, dt = dmu coth(mu), dy = dmu / sinh(mu),
  so (dy/dt)^2 = 1/kappa^2 with kappa^2 = 1 + s = (1+S)(1+d w), d = S/(1+S) = b*g in [0,1).
  Radial family in y (scale removed):  Q_y = w (1 + b w) / (1 - d)   (1/(1-d) = 1 + S).
  Q in t:  Q_t = Q_y (dy/dt)^2 = w (1 + b w) / (1 + d w).
  d/dt = 2 (1+w) d/dw,  d/dy = kappa d/dt.
  t1_var = (5 Q'^2 - 4 Q Q'') / (16 Q^{5/2}) in that variable; both are compared per dt,
  i.e. t1_y is multiplied by dy/dt = 1/kappa.
Claim:  t1_tau - t1_y = d (w+1)(4 - 3d + d w) / (4 sqrt(w) (1+b w)^{1/2} (1+d w)^{3/2}) >= 0.
Also: sqrt(Q) dvar is invariant (so Phi and the t2 term 5 sqrt(Q)/(36 Phi^2) dvar are invariant).
Exit 0 on success; uses require() (survives python3 -O).
Run: python3 -I polya_3d_prolate_tau_y_identity_proof.py
"""
import sys
import sympy as sp


def require(cond, msg):
    if not cond:
        sys.stderr.write("FAIL: " + msg + "\n")
        sys.exit(1)


w, b, d = sp.symbols("w b d", positive=True)
one_m_d = 1 - d

# Q in each variable, as functions of w
Q_y = w * (1 + b * w) / one_m_d
kap2 = (1 + d * w) / one_m_d          # kappa^2 = 1 + s
kap = sp.sqrt(kap2)
dy_dt2 = 1 / kap2
Q_t = sp.simplify(Q_y * dy_dt2)
require(sp.simplify(Q_t - w * (1 + b * w) / (1 + d * w)) == 0, "Q_t = w(1+bw)/(1+dw)")
# consistency of kappa^2 with s = S(1+w), d = S/(1+S): 1 + s = (1+S)(1+d w)
S = sp.symbols("S", positive=True)
require(sp.simplify((1 + S * (1 + w)) - (1 + S) * (1 + (S / (1 + S)) * w)) == 0, "kappa^2 identity")
require(sp.simplify(1 / (1 - S / (1 + S)) - (1 + S)) == 0, "1/(1-d) = 1+S")

Dt = lambda f: 2 * (1 + w) * sp.diff(f, w)
Dy = lambda f: kap * Dt(f)


def t1(Q, D):
    Q1 = D(Q)
    Q2 = D(Q1)
    return (5 * Q1**2 - 4 * Q * Q2) / (16 * Q ** sp.Rational(5, 2))


t1_tau = t1(Q_t, Dt)                    # per dt
t1_y_per_dy = t1(Q_y, Dy)
t1_y = t1_y_per_dy / kap                # per dt: dy = dt / kappa

rhs = d * (w + 1) * (4 - 3 * d + d * w) / (4 * sp.sqrt(w) * sp.sqrt(1 + b * w) * (1 + d * w) ** sp.Rational(3, 2))
diff = t1_tau - t1_y - rhs

# zero remainder: square-root-free reduction by clearing the common radical
rad = sp.sqrt(w) * sp.sqrt(1 + b * w) * sp.sqrt(1 + d * w)
red = sp.simplify(sp.powsimp(sp.expand(diff / (1 / rad)), force=True))
require(sp.cancel(sp.together(red)) == 0, "t1_tau - t1_y - RHS == 0 (cancel)")
require(sp.simplify(diff) == 0, "t1_tau - t1_y - RHS == 0 (simplify)")
print("identity: t1_tau - t1_y = d (w+1)(4-3d+dw) / (4 sqrt(w)(1+bw)^(1/2)(1+dw)^(3/2)): zero remainder")

# sign: each factor is nonnegative for w>0, b>=0, d in [0,1]
dd, ww, bb = sp.symbols("dd ww bb", nonnegative=True)
slack = sp.expand((4 - 3 * dd + dd * ww) - (1 + dd * ww))
require(sp.simplify(slack - 3 * (1 - dd)) == 0, "4-3d+dw = 1 + dw + 3(1-d)")
# 1 + 3e + ww(1-e) with 0 <= e <= 1 : every term >= 0
# direct: 4 - 3d + d w = (1 + d w) + 3 (1 - d), 1 + d w > 0, 1 - d >= 0
require(sp.simplify((4 - 3 * dd + dd * ww) - ((1 + dd * ww) + 3 * (1 - dd))) == 0, "decomposition")
print("sign: 4 - 3d + dw = (1 + dw) + 3(1 - d) >= 1 + dw > 0 for d in [0,1]; d, (w+1), sqrt factors > 0 => RHS >= 0")

# invariance of the Phi integrand: sqrt(Q_t) dt = sqrt(Q_y) dy, dy = dt/kappa
inv = sp.sqrt(Q_t) - sp.sqrt(Q_y) * (1 / kap)
require(sp.simplify(inv) == 0, "sqrt(Q_t) dt = sqrt(Q_y) dy")
# generic form: Q_t = Q_y (dy/dt)^2 implies sqrt(Q_t) = sqrt(Q_y) * dy/dt for dy/dt > 0
Qy_g, J = sp.symbols("Qy_g J", positive=True)
require(sp.simplify(sp.sqrt(Qy_g * J**2) - sp.sqrt(Qy_g) * J) == 0, "generic invariance")
print("invariance: sqrt(Q_t) dt = sqrt(Q_y) dy exactly, so Phi = int sqrt(Q) dvar is the same, and")
print("            t2 dvar = 5 sqrt(Q) dvar / (36 Phi^2) is invariant; only t1 depends on the variable")
print("PASS tau_y_identity_proof")
