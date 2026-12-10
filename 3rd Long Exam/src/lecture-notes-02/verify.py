"""SymPy check of every numerical answer in Lecture Notes 02 (3rd Long Exam).

Run:  python verify.py      (prints each label with its value and OK/FAIL)
"""
from sympy import (symbols, sin, cos, pi, sqrt, integrate, Rational, simplify,
                   Matrix, diff, exp, sympify)

t, u, v, x, y, z, r, th, ph, rho = symbols('t u v x y z r theta phi rho', real=True)
results = []


def check(label, got, want):
    ok = simplify(got - want) == 0
    results.append(ok)
    print(f"{'OK  ' if ok else 'FAIL'} {label}: {simplify(got)}  (expected {want})")


def curl(F):
    P, Q, R = F
    return Matrix([diff(R, y) - diff(Q, z), diff(P, z) - diff(R, x), diff(Q, x) - diff(P, y)])


def div(F):
    return diff(F[0], x) + diff(F[1], y) + diff(F[2], z)


def line(F, rr, a, b):  # vector line integral
    sub = {x: rr[0], y: rr[1], z: rr[2]}
    Fv = Matrix([sympify(c).subs(sub) for c in F])
    return integrate(Fv.dot(Matrix(rr).diff(t)), (t, a, b))


def flux(F, rr, s1, s2):  # rr(s1,s2) with normal r_s1 x r_s2
    p, q = s1[0], s2[0]
    sub = {x: rr[0], y: rr[1], z: rr[2]}
    Fv = Matrix([sympify(c).subs(sub) for c in F])
    n = Matrix(rr).diff(p).cross(Matrix(rr).diff(q))
    return integrate(Fv.dot(n), s1, s2)


# ---------------- Official slides ----------------
# 1.1 scalar line integral, right half of x^2+y^2=16
check("Ex 1.1", integrate((4*cos(t))*(4*sin(t))**4*4, (t, -pi/2, pi/2)), Rational(8192, 5))
# 1.2 triangle (0,0)->(2,1)->(3,0)->(0,0)
F12 = [x + 2*y, x**2, 0]
segs = [([2*t, t, 0], 0, 1), ([2 + t, 1 - t, 0], 0, 1), ([3 - 3*t, 0, 0], 0, 1)]
parts = [line(F12, s, a, b) for s, a, b in segs]
check("Ex 1.2 C1", parts[0], Rational(16, 3))
check("Ex 1.2 C2", parts[1], Rational(-17, 6))
check("Ex 1.2 C3", parts[2], Rational(-9, 2))
check("Ex 1.2 total", sum(parts), -2)
# 1.3 FTLI and the same integral done directly along the segment
F13 = [y*z, x*z, x*y + 2*z]
check("Ex 1.3 curl=0", curl(F13).norm(), 0)
f13 = x*y*z + z**2
check("Ex 1.3 FTLI", f13.subs({x: 4, y: 6, z: 3}) - f13.subs({x: 1, y: 0, z: -2}), 77)
check("Ex 1.3 direct", line(F13, [1 + 3*t, 6*t, -2 + 5*t], 0, 1), 77)
# 1.4
f14 = x**2*y
check("Ex 1.4", f14.subs({x: 3, y: 2}) - f14.subs({x: 1, y: 2}), 16)
# 2.1 Green (clockwise)
check("Ex 2.1", -integrate(integrate(2*x - 2, (x, 2*y, 3 - y)), (y, 0, 1)), -2)
# 2.2 area between ellipse and circle
check("Ex 2.2 D1", Rational(1, 2)*integrate(25, (t, 0, 2*pi)), 25*pi)
check("Ex 2.2 D2", Rational(1, 2)*integrate(6, (t, 0, 2*pi)), 6*pi)
check("Ex 2.2 choice 1", integrate(25*cos(t)**2, (t, 0, 2*pi)), 25*pi)
check("Ex 2.2 choice 2", integrate(25*sin(t)**2, (t, 0, 2*pi)), 25*pi)
# 2xy dA reverse-Green table: all three line integrals agree on the unit square
sq = [([t, 0, 0], 0, 1), ([1, t, 0], 0, 1), ([1 - t, 1, 0], 0, 1), ([0, 1 - t, 0], 0, 1)]
for name, F in [("Q=x^2y", [0, x**2*y, 0]), ("P=-xy^2", [-x*y**2, 0, 0]),
                ("half/half", [-x*y**2/2, x**2*y/2, 0])]:
    check(f"2xy table {name}", sum(line(F, s, a, b) for s, a, b in sq),
          integrate(integrate(2*x*y, (x, 0, 1)), (y, 0, 1)))
# 3.2
F32 = [y**2*z**3, 2*x*y*z**3, 3*x*y**2*z**2]
check("Ex 3.2 curl=0", curl(F32).norm(), 0)
check("Ex 3.2 potential", (Matrix([diff(x*y**2*z**3, s) for s in (x, y, z)]) - Matrix(F32)).norm(), 0)
check("|<2,3,6>|", sqrt(4 + 9 + 36), 7)
# 4.1
check("Ex 4.1", integrate(integrate(sqrt(14), (y, 0, (6 - 3*x)/2)), (x, 0, 2)), 3*sqrt(14))
# 4.2
R_, h_ = symbols('R h', positive=True)
check("Ex 4.2", integrate(integrate(R_, (u, 0, 2*pi)), (v, 0, h_)), 2*pi*R_*h_)
# 4.3
check("Ex 4.3 S2", integrate(integrate(u*3*sin(v)*3, (u, 0, 5 - 3*cos(v))), (v, 0, 2*pi)), 0)
check("Ex 4.3 S3", sqrt(2)*integrate(integrate((5*r*sin(th) - r**2*cos(th)*sin(th))*r, (r, 0, 3)), (th, 0, 2*pi)), 0)
# 4.4 flux through paraboloid patch
F44 = [x*y, y*z, z*x]
g = 4 - x**2 - y**2
integrand = (Matrix([sympify(c).subs(z, g) for c in F44]).dot(Matrix([2*x, 2*y, 1])))
check("Ex 4.4", integrate(integrate(integrand, (x, 0, 1)), (y, 0, 1)), Rational(713, 180))
# 5.1 Stokes, plus a direct line-integral check (clockwise from above)
F51 = [2*y, x*z, x + y]
check("Ex 5.1 curl", (curl(F51) - Matrix([1 - x, -1, z - 2])).norm(), 0)
check("Ex 5.1 Stokes", -integrate(integrate((r*sin(th) + 1)*r, (r, 0, 1)), (th, 0, 2*pi)), -pi)
check("Ex 5.1 direct", line(F51, [cos(t), -sin(t), 2 - sin(t)], 0, 2*pi), -pi)
# Divergence-theorem example: cylinder y^2+z^2<=1, -1<=x<=2
F_div = [3*x*y**2, x*exp(z), z**3]
check("Div ex div", div(F_div) - 3*(y**2 + z**2), 0)
check("Div ex", integrate(integrate(integrate(3*r**2*r, (r, 0, 1)), (th, 0, 2*pi)), (x, -1, 2)), 9*pi/2)
check("Div ex (slide's 0<=x<=1 typo)", integrate(integrate(integrate(3*r**3, (r, 0, 1)), (th, 0, 2*pi)), (x, 0, 1)), 3*pi/2)

# ---------------- "Which method should we use?" (10 problems) ----------------
check("WM1", integrate(integrate(2, (y, 0, 2 - x)), (x, 0, 2)), 4)
check("WM1 direct", line([x**2 - y, x + y**2, 0], [2*t, 0, 0], 0, 1)
      + line([x**2 - y, x + y**2, 0], [2 - 2*t, 2*t, 0], 0, 1)
      + line([x**2 - y, x + y**2, 0], [0, 2 - 2*t, 0], 0, 1), 4)
check("WM2", integrate(integrate(integrate(3*rho**4*sin(ph), (rho, 0, 2)), (ph, 0, pi)), (th, 0, 2*pi)), 384*pi/5)
check("WM2 direct", flux([x**3, y**3, z**3], [2*sin(u)*cos(v), 2*sin(u)*sin(v), 2*cos(u)], (u, 0, pi), (v, 0, 2*pi)), 384*pi/5)
check("WM3", integrate(integrate(-3*r, (r, 0, 1)), (th, 0, 2*pi)), -3*pi)
check("WM3 direct", line([y, z, x], [cos(t), sin(t), 1 - cos(t) - sin(t)], 0, 2*pi), -3*pi)
check("WM4", integrate(9, (t, 0, 2*pi)), 18*pi)
check("WM4 curl", (curl([-y, x, z]) - Matrix([0, 0, 2])).norm(), 0)
check("WM5", integrate(integrate(integrand, (y, 0, 1)), (x, 0, 1)), Rational(713, 180))
check("WM6", integrate(integrate(sqrt(3)*x*y*(4 - x - y), (y, 0, 4 - x)), (x, 0, 4)), 128*sqrt(3)/15)
f7 = x**2*y + 2*y*z
check("WM7 grad", (Matrix([diff(f7, s) for s in (x, y, z)]) - Matrix([2*x*y, x**2 + 2*z, 2*y])).norm(), 0)
check("WM7", f7.subs({x: 1, y: 2, z: 3}), 14)
check("WM8 triple", integrate(integrate(integrate(2*x + 2*y + 2*z, (x, 0, 1)), (y, 0, 2)), (z, 0, 3)), 36)
check("WM9", integrate(integrate(2, (v, 0, 3 + 2*cos(u))), (u, 0, 2*pi)), 12*pi)
check("WM10", integrate(4*sqrt(5), (t, 0, 2*pi)), 8*sqrt(5)*pi)

# ---------------- Extra drills ----------------
check("D1 xyz ds", integrate(t*2*t*2*t*3, (t, 0, 1)), 3)
check("D2 y dx + x^2 dy", line([y, x**2, 0], [t, t**2, 0], 0, 1), Rational(5, 6))
check("D3 Green circle", 4*pi*9, 36*pi)
a_, b_ = symbols('a b', positive=True)
check("D4 ellipse area", Rational(1, 2)*integrate(a_*cos(t)*b_*cos(t) + b_*sin(t)*a_*sin(t), (t, 0, 2*pi)), pi*a_*b_)
check("D5 vortex", line([-y/(x**2 + y**2), x/(x**2 + y**2), 0], [cos(t), sin(t), 0], 0, 2*pi), 2*pi)
F6 = [y**2*z, 2*x*y*z, x*y**2 + 1]
f6 = x*y**2*z + z
check("D6 grad", (Matrix([diff(f6, s) for s in (x, y, z)]) - Matrix(F6)).norm(), 0)
check("D6", f6.subs({x: 1, y: 1, z: 2}) - f6.subs({x: 0, y: 0, z: 0}), 4)
check("D7 Stokes sphere cap", line([x*z, y*z, x*y], [cos(t), sin(t), sqrt(3)], 0, 2*pi), 0)
check("D8 Stokes", integrate(integrate((1 + 2*r*sin(th))*r, (r, 0, 1)), (th, 0, 2*pi)), pi)
check("D8 direct", line([-y**2, x, z**2], [cos(t), sin(t), 2 - sin(t)], 0, 2*pi), pi)
check("D9 div cylinder", integrate(integrate(integrate((3*r**2 + 2*z)*r, (r, 0, 1)), (th, 0, 2*pi)), (z, 0, 2)), 7*pi)
check("D10 capping", 3*integrate(integrate((1 - r**2)*r, (r, 0, 1)), (th, 0, 2*pi)), 3*pi/2)
check("D10 direct", integrate(integrate((1 + r**2)*r, (r, 0, 1)), (th, 0, 2*pi)), 3*pi/2)
check("D11 paraboloid area", integrate(integrate(sqrt(1 + 4*r**2)*r, (r, 0, 2)), (th, 0, 2*pi)), pi*(17*sqrt(17) - 1)/6)
check("D12 z^2 dS sphere", integrate(integrate(cos(ph)**2*sin(ph), (ph, 0, pi)), (th, 0, 2*pi)), 4*pi/3)
check("D13 div<x,y,z>", div([x, y, z]), 3)

print(f"\n{sum(results)}/{len(results)} checks passed")
