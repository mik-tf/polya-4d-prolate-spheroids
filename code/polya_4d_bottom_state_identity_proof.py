#!/usr/bin/env python3
"""Symbolic checks for the bottom state identity of the written proofs.

Every algebraic identity used in the proofs of Theorems A and B at real m is checked here.
Exit 0 means every check passed.

Part 1  Change of variables: radial y form (3.5.3), angular x form (3.5.4), and the phi form
        F = cos^2 phi (E - c^2 sin^2 phi - m^2 tan^2 phi) with eta = tanh x = sin phi,
        dx/dphi = 1/cos phi.
Part 2  Factorisation (3.5.5) F = (t* - w)(m^2/(1 - t*) + c^2 (1 - w)) when
        Lambda = c^2 t* + m^2/(1 - t*), and E = t* (m^2/(1 - t*) + c^2).
Part 3  Liouville: with y = Y(z), R = Y'(z)^{1/2} W(z) and Q = z_y^2 z,
        R_yy + Q R = z_y^{3/2} (W_zz + z W - Delta W), Delta = ydot^{1/2} (ydot^{-1/2})_zz.
Part 4  -Delta z^{-1/2} dz/dy = t1 - t2 with t1 = (5 Q'^2 - 4 Q Q'')/(16 Q^{5/2}),
        t2 = 5 sqrt(Q)/(36 Phi^2), Phi = int sqrt(Q), (2/3) z^{3/2} = Phi.
Part 5  Pruefer form (3.5.6) from the Airy Wronskian, omega(0) = pi/6, and the turning point
        identity theta(0) = pi/6 + atan(b/a) with W_z/W = alpha at z = 0.
Part 6  phi Liouville form: S = u cos^{-1/2} phi turns (3.5.1) into
        -u'' + V u = (Lambda + 1/4) u, V = c^2 sin^2 phi + (m^2 - 1/4)/cos^2 phi.
Part 7  Riccati identity: w = alpha tan phi + beta sin phi cos phi gives
        V + w' - w^2 = alpha^2 + beta + beta^2 sin^4 phi + (c^2 - beta^2 - (2m+3) beta) sin^2 phi,
        and the quoted beta is a root of beta^2 + (2m + 3) beta = c^2.
Part 8  sin^2 phi_ref = 1/8 gives tan^2 phi_ref = 1/7, and
        int_{-sqrt(E)/a}^{sqrt(E)/a} sqrt(E - a^2 phi^2) dphi = pi E/(2a).
"""
import sys

import mpmath as mpm
import sympy as sp

FAILS = []


def check(name, expr_is_zero):
    ok = bool(expr_is_zero)
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        FAILS.append(name)


def zero(e):
    return sp.simplify(sp.expand(e)) == 0


# ---------------------------------------------------------------- Part 1
mu, x, ph, eta, c, m, Lam, E = sp.symbols("mu x phi eta c m Lambda E", real=True)
mu_p = sp.symbols("mu_p", positive=True)
xi = sp.cosh(mu_p)
yfun = sp.log(sp.tanh(mu_p / 2))
dy_dmu = sp.simplify(sp.diff(yfun, mu_p))
check("part 1a: dy/dmu = 1/sinh mu", zero(sp.simplify(dy_dmu - 1 / sp.sinh(mu_p)).rewrite(sp.exp)))
# (xi^2 - 1) dR/dxi = (xi^2 - 1) (dR/dmu)/(dxi/dmu) = sinh mu dR/dmu = dR/dy since dmu/dy = sinh mu
check("part 1a: (xi^2-1)/(dxi/dmu) = 1/(dy/dmu)",
      zero(sp.simplify(((xi**2 - 1) / sp.diff(xi, mu_p)) - 1 / dy_dmu).rewrite(sp.exp)))
# then d/dy((xi^2-1)R') = (xi^2-1)... : ((xi^2-1)R')' w.r.t. xi equals (1/(xi^2-1)) R_yy, so
# multiplying (3.5.2) by s = xi^2 - 1 = sinh^2 mu gives R_yy + s V R = 0.
s_ = sp.symbols("s", positive=True)
V2 = c**2 * (1 + s_) - Lam - m**2 / s_
check("part 1a: Q = s V = c^2 s (1+s) - Lambda s - m^2",
      zero(s_ * V2 - (c**2 * s_ * (1 + s_) - Lam * s_ - m**2)))
# angular x form: eta = tanh x, d/dx = (1 - eta^2) d/deta, multiply (3.5.1) by (1 - eta^2)
w_ = eta**2
Fx = (Lam - c**2 * w_) * (1 - w_) - m**2
check("part 1b: (1-eta^2)(Lambda - c^2 eta^2 - m^2/(1-eta^2)) = F",
      zero((1 - eta**2) * (Lam - c**2 * eta**2 - m**2 / (1 - eta**2)) - Fx))
check("part 1b: d tanh x/dx = 1 - tanh^2 x",
      zero(sp.diff(sp.tanh(x), x) - (1 - sp.tanh(x)**2)))
# phi form: eta = sin phi, F/cos^2 phi = E - c^2 sin^2 - m^2 tan^2 with E = Lambda - m^2
Fphi = Fx.subs(eta, sp.sin(ph))
target = sp.cos(ph)**2 * ((Lam - m**2) - c**2 * sp.sin(ph)**2 - m**2 * sp.tan(ph)**2)
check("part 1c: F = cos^2 phi (E - c^2 sin^2 phi - m^2 tan^2 phi)",
      zero(sp.simplify(sp.expand_trig(Fphi - target)).rewrite(sp.cos)))
# dx/dphi = 1/cos phi when tanh x = sin phi: dx/dphi = (d sin phi/dphi)/(1 - sin^2 phi)
check("part 1c: dx/dphi = 1/cos phi", zero(sp.simplify(sp.cos(ph) / (1 - sp.sin(ph)**2) - 1 / sp.cos(ph))))

# ---------------------------------------------------------------- Part 2
t, w = sp.symbols("t w", real=True)
Lam_t = c**2 * t + m**2 / (1 - t)
F_t = (Lam_t - c**2 * w) * (1 - w) - m**2
check("part 2: factorisation (3.5.5)", zero(sp.together(F_t - (t - w) * (m**2 / (1 - t) + c**2 * (1 - w)))))
check("part 2: E = t* (m^2/(1-t*) + c^2)", zero(sp.together(Lam_t - m**2 - t * (m**2 / (1 - t) + c**2))))

# ---------------------------------------------------------------- Part 3
z = sp.symbols("z", real=True)
Pf3 = sp.Function("P", positive=True)(z)   # P = dy/dz = Y'(z) > 0
Wf = sp.Function("W")
Yp = Pf3
zy = 1 / Yp                      # dz/dy
Dy = lambda f: zy * sp.diff(f, z)  # d/dy written in z
R = sp.sqrt(Yp) * Wf(z)
Q = zy**2 * z
lhs = Dy(Dy(R)) + Q * R
Delta = sp.sqrt(Yp) * sp.diff(1 / sp.sqrt(Yp), z, 2)
rhs = zy**sp.Rational(3, 2) * (sp.diff(Wf(z), z, 2) + z * Wf(z) - Delta * Wf(z))
d3 = sp.simplify(sp.expand((lhs - rhs) * Yp**sp.Rational(3, 2)))
check("part 3: Liouville identity R_yy + Q R = z_y^{3/2}(W_zz + zW - Delta W)", d3 == 0)

# ---------------------------------------------------------------- Part 4
yv = sp.symbols("y", real=True)
q0, q1, q2, P = sp.symbols("q0 q1 q2 P", positive=True)
# z as a function of y: z = (3 P/2)^{2/3}, P' = sqrt(q), q' = q1, q'' = q2.
qf = sp.Function("q")(yv)
Pf = sp.Function("P")(yv)
zf = (sp.Rational(3, 2) * Pf)**sp.Rational(2, 3)


def subs_derivs(e):
    e = e.subs(sp.Derivative(Pf, (yv, 3)), sp.diff(sp.sqrt(qf), yv, 2))
    e = e.subs(sp.Derivative(Pf, (yv, 2)), sp.diff(sp.sqrt(qf), yv))
    e = e.subs(sp.Derivative(Pf, yv), sp.sqrt(qf))
    e = e.subs(sp.Derivative(qf, (yv, 2)), q2).subs(sp.Derivative(qf, yv), q1)
    return e.subs(qf, q0).subs(Pf, P)


zyf = sp.diff(zf, yv)
check("part 4: z_y^2 z = Q", zero(sp.simplify(subs_derivs(zyf**2 * zf) - q0)))
ydot = 1 / zyf                       # dy/dz as a function of y
Dz = lambda f: sp.diff(f, yv) / zyf  # d/dz written in y
Delta_y = sp.sqrt(ydot) * Dz(Dz(1 / sp.sqrt(ydot)))
expr4 = -Delta_y * zf**sp.Rational(-1, 2) * zyf
t1 = (5 * q1**2 - 4 * q0 * q2) / (16 * q0**sp.Rational(5, 2))
t2 = 5 * sp.sqrt(q0) / (36 * P**2)
d4 = sp.simplify(subs_derivs(expr4) - (t1 - t2))
check("part 4: -Delta z^{-1/2} dz/dy = t1 - t2", d4 == 0)
check("part 4: (2/3) z^{3/2} = Phi", zero(sp.simplify(sp.Rational(2, 3) * zf**sp.Rational(3, 2) - Pf)))

# ---------------------------------------------------------------- Part 5
a, b, ap, Dl, th, r = sp.symbols("a b ap Delta theta r", real=True)
bp = (ap * b - 1 / sp.pi) / a       # Wronskian a b' - a' b = -1/pi
M = sp.sqrt(a**2 + b**2)
Mp = (a * ap + b * bp) / M
# a'' = -z a, b'' = -z b
Mpp = (ap**2 + bp**2 - z * (a**2 + b**2)) / M - (a * ap + b * bp)**2 / M**3
check("part 5: M'' = -z M + 1/(pi^2 M^3)", zero(sp.simplify(Mpp - (-z * M + 1 / (sp.pi**2 * M**3)))))
# W = r M sin th, W' = r (M' sin th + cos th/(pi M)); unknowns r', th'
rp, thp = sp.symbols("rp thp", real=True)
Wv = r * M * sp.sin(th)
Wz_def = r * (Mp * sp.sin(th) + sp.cos(th) / (sp.pi * M))
eq1 = rp * M * sp.sin(th) + r * Mp * sp.sin(th) + r * M * sp.cos(th) * thp - Wz_def
Wzz = (rp * (Mp * sp.sin(th) + sp.cos(th) / (sp.pi * M))
       + r * (Mpp * sp.sin(th) + Mp * sp.cos(th) * thp
              - sp.sin(th) * thp / (sp.pi * M) - sp.cos(th) * Mp / (sp.pi * M**2)))
eq2 = Wzz - (-z * Wv + Dl * Wv)
sol = sp.solve([eq1, eq2], [rp, thp], dict=True)[0]
check("part 5: theta_z = 1/(pi M^2) - pi Delta M^2 sin^2 theta",
      zero(sp.simplify(sol[thp] - (1 / (sp.pi * M**2) - sp.pi * Dl * M**2 * sp.sin(th)**2))))
check("part 5: W_z/W = M_z/M + cot theta/(pi M^2)",
      zero(sp.simplify(Wz_def / Wv - (Mp / M + sp.cot(th) / (sp.pi * M**2)))))
check("part 5: omega_z = 1/(pi M^2) for a = M sin omega, b = M cos omega",
      zero(sp.simplify((ap * b - a * bp) / (a**2 + b**2) - 1 / (sp.pi * M**2))))
# Airy values (DLMF 9.2.3 to 9.2.6) and Wronskian (DLMF 9.2.8)
Ai0 = 1 / (3**sp.Rational(2, 3) * sp.gamma(sp.Rational(2, 3)))
Aip0 = -1 / (3**sp.Rational(1, 3) * sp.gamma(sp.Rational(1, 3)))
Bi0 = sp.sqrt(3) * Ai0
Bip0 = -sp.sqrt(3) * Aip0
check("part 5: Bi(0)/Ai(0) = sqrt 3 so omega(0) = atan(1/sqrt 3) = pi/6",
      zero(sp.atan(Ai0 / Bi0) - sp.pi / 6))
wr0 = sp.simplify(Ai0 * Bip0 - Aip0 * Bi0)
check("part 5: W{Ai, Bi}(0) = 1/pi", abs(sp.N(wr0 - 1 / sp.pi, 40)) < sp.Float("1e-35"))
mpm.mp.dps = 40
for zz in ["-3.7", "0", "2.5", "11"]:
    zz = mpm.mpf(zz)
    wr = mpm.airyai(zz) * mpm.airybi(zz, 1) - mpm.airyai(zz, 1) * mpm.airybi(zz)
    check(f"part 5: W{{Ai, Bi}}({zz}) = 1/pi (40 digits)", abs(wr - 1 / mpm.pi) < mpm.mpf("1e-35"))
# turning point identity: at z = 0, a = Ai(0), a_z = -Ai'(0), b = Bi(0), b_z = -Bi'(0),
# W_z/W = alpha; cot theta0 = pi M0^2 (alpha - M_z/M); claim theta0 = pi/6 + atan(B/A).
al = sp.symbols("alpha", positive=True)
# Symbolic in A = Ai(0) > 0, Ap = Ai'(0) < 0 with Bi(0) = sqrt3 A, Bi'(0) = -sqrt3 Ap and the
# Wronskian A Bi'(0) - Ap Bi(0) = -2 sqrt3 A Ap = 1/pi (checked above).
A_, Ap_ = sp.symbols("A Ap", real=True)
Bq, Bpq = sp.sqrt(3) * A_, -sp.sqrt(3) * Ap_
pi_v = -1 / (2 * sp.sqrt(3) * A_ * Ap_)
cot0 = pi_v * (al * (A_**2 + Bq**2) + A_ * Ap_ + Bq * Bpq)
Acoef = pi_v * (Bpq + Bq * al)
Bcoef = pi_v * (-Ap_ - A_ * al)
# cot(pi/6 + u) with tan u = B/A: (sqrt3 - B/A)/(1 + sqrt3 B/A) = (sqrt3 A - B)/(A + sqrt3 B)
cot_claim = (sp.sqrt(3) * Acoef - Bcoef) / (Acoef + sp.sqrt(3) * Bcoef)
check("part 5: cot theta(0) = cot(pi/6 + atan(b/a)) identically in alpha",
      zero(sp.simplify(sp.together(cot0 - cot_claim))))
for av in ["0", "0.3", "2", "50"]:
    av = mpm.mpf(av)
    A0, A1, B0, B1 = mpm.airyai(0), mpm.airyai(0, 1), mpm.airybi(0), mpm.airybi(0, 1)
    cc = mpm.pi * (av * (A0**2 + B0**2) + A0 * A1 + B0 * B1)
    th0 = mpm.acot(cc)
    claim = mpm.pi / 6 + mpm.atan((-A1 - A0 * av) / (B1 + B0 * av))
    check(f"part 5: theta(0) in (0, pi/3] and = pi/6 + pi lead at alpha = {av}",
          abs(th0 - claim) < mpm.mpf("1e-30") and 0 < th0 <= mpm.pi / 3 + mpm.mpf("1e-30"))

# ---------------------------------------------------------------- Part 6
uf = sp.Function("u")
Sv = uf(ph) / sp.sqrt(sp.cos(ph))
# (3.5.1) with eta = sin phi: d/deta = (1/cos phi) d/dphi, 1 - eta^2 = cos^2 phi
Sp_eta = sp.diff(Sv, ph) / sp.cos(ph)
lhs6 = sp.diff(sp.cos(ph)**2 * Sp_eta, ph) / sp.cos(ph) \
    + (Lam - c**2 * sp.sin(ph)**2 - m**2 / sp.cos(ph)**2) * Sv
V6 = c**2 * sp.sin(ph)**2 + (m**2 - sp.Rational(1, 4)) / sp.cos(ph)**2
rhs6 = (sp.diff(uf(ph), ph, 2) - V6 * uf(ph) + (Lam + sp.Rational(1, 4)) * uf(ph)) / sp.sqrt(sp.cos(ph))
check("part 6: -u'' + V u = (Lambda + 1/4) u", zero(sp.simplify(sp.expand(lhs6 - rhs6))))

# ---------------------------------------------------------------- Part 7
alp, be = sp.symbols("alpha_ beta", real=True)
wr7 = alp * sp.tan(ph) + be * sp.sin(ph) * sp.cos(ph)
V7 = c**2 * sp.sin(ph)**2 + (alp**2 - alp) / sp.cos(ph)**2   # (m^2 - 1/4) = alpha^2 - alpha at alpha = m + 1/2
check("part 7: m^2 - 1/4 = alpha^2 - alpha at alpha = m + 1/2",
      zero((m + sp.Rational(1, 2))**2 - (m + sp.Rational(1, 2)) - (m**2 - sp.Rational(1, 4))))
lhs7 = V7 + sp.diff(wr7, ph) - wr7**2
# With alpha = m + 1/2, (2m + 3) = 2 alpha + 2.
rhs7 = alp**2 + be + be**2 * sp.sin(ph)**4 + (c**2 - be**2 - (2 * alp + 2) * be) * sp.sin(ph)**2
d7 = sp.simplify(sp.expand(sp.expand_trig((lhs7 - rhs7).rewrite(sp.cos))))
d7 = sp.simplify(d7.subs(sp.sin(ph)**2, 1 - sp.cos(ph)**2))
check("part 7: V + w' - w^2 identity", d7 == 0)
# factorisation -u'' + V u = (-D + w)(D + w) u + (V + w' - w^2) u
uu = uf(ph)
Dw = sp.diff(uu, ph) + wr7 * uu
fact = -sp.diff(Dw, ph) + wr7 * Dw + (V7 + sp.diff(wr7, ph) - wr7**2) * uu
check("part 7: (-D + w)(D + w) u + (V + w' - w^2) u = -u'' + V u",
      zero(sp.simplify(fact - (-sp.diff(uu, ph, 2) + V7 * uu))))
mp_ = sp.symbols("m_p", positive=True)
beta_q = sp.sqrt((mp_ + sp.Rational(3, 2))**2 + c**2) - (mp_ + sp.Rational(3, 2))
check("part 7: beta^2 + (2m + 3) beta = c^2", zero(sp.simplify(beta_q**2 + (2 * mp_ + 3) * beta_q - c**2)))
check("part 7: alpha^2 + beta - 1/4 = m(m + 1) + beta at alpha = m + 1/2",
      zero((m + sp.Rational(1, 2))**2 - sp.Rational(1, 4) - m * (m + 1)))
check("part 7: m + beta = sqrt(A^2 + c^2) - 3/2, A = m + 3/2",
      zero(sp.simplify(mp_ + beta_q - (sp.sqrt((mp_ + sp.Rational(3, 2))**2 + c**2) - sp.Rational(3, 2)))))

# ---------------------------------------------------------------- Part 8
sr = sp.Rational(1, 8)
check("part 8: sin^2 = 1/8 gives tan^2 = sin^2/(1 - sin^2) = 1/7", sr / (1 - sr) == sp.Rational(1, 7))
Ep, ap_ = sp.symbols("E_p a_p", positive=True)
integral = sp.integrate(sp.sqrt(Ep - ap_**2 * ph**2), (ph, -sp.sqrt(Ep) / ap_, sp.sqrt(Ep) / ap_))
check("part 8: int sqrt(E - a^2 phi^2) = pi E/(2a)", zero(sp.simplify(integral - sp.pi * Ep / (2 * ap_))))
# tan phi/phi increasing on (0, pi/2): derivative numerator phi - sin phi cos phi > 0
num = sp.simplify(sp.diff(sp.tan(ph) / ph, ph) * ph**2 * sp.cos(ph)**2)
check("part 8: d/dphi(tan phi/phi) numerator = phi - sin phi cos phi",
      zero(sp.simplify(num - (ph - sp.sin(ph) * sp.cos(ph)))))
check("part 8: phi - sin phi cos phi = (2 phi - sin 2 phi)/2 > 0 (sin u < u for u > 0)",
      zero(sp.simplify(ph - sp.sin(ph) * sp.cos(ph) - (2 * ph - sp.sin(2 * ph)) / 2)))

print()
if FAILS:
    print("FAIL:", len(FAILS), "checks failed")
    sys.exit(1)
print("ALL PASS")
