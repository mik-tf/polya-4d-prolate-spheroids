"""Prop 3.4 (4D): SymPy proof of the Liouville-Green error identity.

With Langer variable z (z^{3/2} = (3/2) Phi, dPhi = sqrt(Q) dy, so dz/dy = sqrt(Q/z))
and ydot = dy/dz = sqrt(z/Q), the Olver error function
    Delta = ydot^{1/2} d^2/dz^2 ydot^{-1/2}
satisfies, as an exact identity,
    -Delta * z^{-1/2} * dz/dy = t1 - t2,
    t1 = (5 Q'^2 - 4 Q Q'')/(16 Q^{5/2}),  t2 = 5 sqrt(Q)/(36 Phi^2).
Prufer: (theta - omega)' = -pi Delta M^2 sin^2(theta) in z, and Nicholson
pi sqrt(z) M^2 <= 1, so the phase excess is at most int [t1 - t2]_+ dy.
"""
import sympy as sp

y = sp.symbols('y')
Q = sp.Function('Q')(y)
z = sp.Function('z')(y)
q, Z, q1, q2 = sp.symbols('q Z q1 q2', positive=True)
zp = sp.sqrt(Q / z)
sub = {sp.Derivative(z, y): zp}


def Dz(e):
    return sp.diff(e, y).subs(sub) / zp


yd = sp.sqrt(z / Q)
Delta = yd**sp.Rational(1, 2) * Dz(Dz(yd**sp.Rational(-1, 2)))
Phi = sp.Rational(2, 3) * z**sp.Rational(3, 2)
t1 = (5 * sp.diff(Q, y)**2 - 4 * Q * sp.diff(Q, y, 2)) / (16 * Q**sp.Rational(5, 2))
t2 = 5 * sp.sqrt(Q) / (36 * Phi**2)


def rep(e):
    return (e.subs(sp.Derivative(Q, (y, 2)), q2).subs(sp.Derivative(Q, y), q1)
             .subs(Q, q).subs(z, Z))


res = sp.simplify(rep(-Delta / sp.sqrt(z) * zp - (t1 - t2)))
print("residual:", res)
assert res == 0
print("PASS: -Delta z^{-1/2} dz/dy == t1 - t2 identically")
