"""SymPy check of every numerical answer in Lecture Notes 02 (3rd Long Exam).

Run:  py -3.13 verify.py      (prints each label with its value and OK/FAIL)
"""
from sympy import (symbols, sin, cos, pi, sqrt, integrate, Rational, simplify,
                   Matrix, diff, exp, sympify, E, log)

t, u, v, x, y, z, r, th, ph, rho = symbols('t u v x y z r theta phi rho', real=True)
results = []


def check(label, got, want):
    d = simplify(got - want)
    ok = d.is_zero_matrix if hasattr(d, 'is_zero_matrix') else d == 0
    results.append(bool(ok))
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

# =====================================================================
#  PRACTICE PROBLEMS (one set per chapter, modelled on the official examples)
# =====================================================================
def sline(f, rr, a, b):  # scalar line integral
    sub = {x: rr[0], y: rr[1], z: rr[2]}
    speed = sqrt(sum(diff(c, t)**2 for c in rr))
    return integrate(sympify(f).subs(sub, simultaneous=True) * speed, (t, a, b))


def grad(f):
    return Matrix([diff(f, s) for s in (x, y, z)])


# ---------------- I. Line integrals ----------------
check("P1.1", sline(x, [t, t**2, 0], 0, 1), (5*sqrt(5) - 1)/12)
check("P1.2", sline(2 + x**2*y, [cos(t), sin(t), 0], 0, pi), 2*pi + Rational(2, 3))
check("P1.3", sline(x*exp(y*z), [t, 2*t, 3*t], 0, 1), sqrt(14)*(exp(6) - 1)/12)
check("P1.4", line([y**2, x, 0], [4 - t**2, t, 0], -3, 2), Rational(245, 6))
check("P1.5", line([y, z, x], [t, t, 0], 0, 1) + line([y, z, x], [1, 1, t], 0, 1), Rational(3, 2))
check("P1.6", line([x*y, y*z, z*x], [t, t**2, t**3], 0, 1), Rational(27, 28))
F_17 = [3 + 2*x*y, x**2 - 3*y**2, 0]
f_17 = 3*x + x**2*y - y**3
check("P1.7 grad", grad(f_17) - Matrix(F_17), Matrix([0, 0, 0]))
check("P1.7 FTLI", f_17.subs({x: 0, y: -exp(pi)}) - f_17.subs({x: 0, y: 1}), exp(3*pi) + 1)
check("P1.7 direct", line(F_17, [exp(t)*sin(t), exp(t)*cos(t), 0], 0, pi), exp(3*pi) + 1)
F_18 = [2*x*z + y**2, 2*x*y, x**2 + 3*z**2]
f_18 = x**2*z + x*y**2 + z**3
check("P1.8 curl", curl(F_18), Matrix([0, 0, 0]))
check("P1.8 grad", grad(f_18) - Matrix(F_18), Matrix([0, 0, 0]))
check("P1.8", f_18.subs({x: 2, y: 1, z: -1}) - f_18.subs({x: 0, y: 1, z: 2}), -11)
check("P1.8 direct", line(F_18, [2*t, 1, 2 - 3*t], 0, 1), -11)

# ---------------- II. Green ----------------
check("P2.1 green", integrate(integrate(2*x*y**3 - x, (y, 0, 2*x)), (x, 0, 1)), Rational(2, 3))
check("P2.1 direct", line([x*y, x**2*y**3, 0], [t, 0, 0], 0, 1) + line([x*y, x**2*y**3, 0], [1, 2*t, 0], 0, 1)
      + line([x*y, x**2*y**3, 0], [1 - t, 2 - 2*t, 0], 0, 1), Rational(2, 3))
check("P2.2", integrate(integrate(1, (y, x**2, sqrt(x))), (x, 0, 1)), Rational(1, 3))
check("P2.3 green", integrate(integrate(-3*r**2*r, (r, 0, 2)), (th, 0, 2*pi)), -24*pi)
check("P2.3 direct", line([y**3, -x**3, 0], [2*cos(t), 2*sin(t), 0], 0, 2*pi), -24*pi)
check("P2.4 direct", sum(line([x*y, x**2 + y, 0], s, 0, 1) for s in
                         ([0, 2*t, 0], [3*t, 2, 0], [3, 2 - 2*t, 0], [3 - 3*t, 0, 0])), -9)
check("P2.4 green", -integrate(integrate(x, (x, 0, 3)), (y, 0, 2)), -9)
check("P2.5 green", integrate(integrate(-3*r**3, (r, 1, 2)), (th, 0, 2*pi)), -Rational(45, 2)*pi)
check("P2.5 direct", line([y**3, -x**3, 0], [2*cos(t), 2*sin(t), 0], 0, 2*pi)
      - line([y**3, -x**3, 0], [cos(t), sin(t), 0], 0, 2*pi), -Rational(45, 2)*pi)
check("P2.6", Rational(1, 2)*line([-y, x, 0], [cos(t)**3, sin(t)**3, 0], 0, 2*pi), 3*pi/8)
check("P2.7 vortex", line([-y/(x**2 + y**2), x/(x**2 + y**2), 0], [cos(t), sin(t), 0], 0, 2*pi), 2*pi)
check("P2.7 Qx-Py", simplify(diff(x/(x**2 + y**2), x) - diff(-y/(x**2 + y**2), y)), 0)

# ---------------- III. Curl & divergence ----------------
F_31 = [x*y*z, 0, -x**2*y]
check("P3.1 curl", curl(F_31), Matrix([-x**2, 3*x*y, -x*z]))
check("P3.1 div", div(F_31), y*z)
F_32 = [exp(x)*sin(y), exp(x)*cos(y), z]
f_32 = exp(x)*sin(y) + z**2/2
check("P3.2 curl", curl(F_32), Matrix([0, 0, 0]))
check("P3.2 grad", grad(f_32) - Matrix(F_32), Matrix([0, 0, 0]))
check("P3.2", f_32.subs({x: 1, y: pi/2, z: 2}) - f_32.subs({x: 0, y: 0, z: 0}), E + 2)
check("P3.3 curl", curl([y, x, x*y]), Matrix([x, -y, 0]))
check("P3.4 div", div([x*sin(y), cos(y), z - x*y]), 1)
c_35 = curl([z**2, x**2, y**2])
check("P3.5 curl", c_35, Matrix([2*y, 2*z, 2*x]))
check("P3.5 at (2,1,2)", c_35.subs({x: 2, y: 1, z: 2}), Matrix([2, 4, 4]))
check("P3.5 |curl|", c_35.subs({x: 2, y: 1, z: 2}).norm(), 6)
check("P3.5 div", div([z**2, x**2, y**2]), 0)
for name, F, dv, cz in [("(a)", [x, y, 0], 2, 0), ("(b)", [-y, x, 0], 0, 2), ("(c)", [0, x, 0], 0, 1)]:
    check(f"P3.6{name} div", div(F), dv)
    check(f"P3.6{name} curl", curl(F), Matrix([0, 0, cz]))

# ---------------- IV. Parametric surfaces ----------------
check("P4.1", integrate(integrate(sqrt(14), (x, 0, 2*y)), (y, 0, 1)), sqrt(14))
check("P4.2", integrate(integrate(r**2*sqrt(2)*r, (r, 0, 1)), (th, 0, 2*pi)), sqrt(2)*pi/2)
check("P4.2 dS factor", simplify(1 + diff(sqrt(x**2 + y**2), x)**2 + diff(sqrt(x**2 + y**2), y)**2), 2)
sph2 = Matrix([2*sin(ph)*cos(th), 2*sin(ph)*sin(th), 2*cos(ph)])
n2 = sph2.diff(ph).cross(sph2.diff(th))
check("P4.3 |n|^2", simplify(n2.dot(n2)), 16*sin(ph)**2)
check("P4.3", integrate(integrate(4*sin(ph), (ph, 0, pi/3)), (th, 0, 2*pi)), 4*pi)
hel = Matrix([u*cos(v), u*sin(v), v])
nh = hel.diff(u).cross(hel.diff(v))
check("P4.4 n", nh, Matrix([sin(v), -cos(v), u]))
check("P4.4", integrate(integrate(sqrt(1 + u**2), (u, 0, 1)), (v, 0, pi)), pi/2*(sqrt(2) + log(1 + sqrt(2))))
check("P4.5", integrate(integrate(x*sqrt(3), (y, 0, 1 - x)), (x, 0, 1)), sqrt(3)/6)
check("P4.6", integrate(integrate(3*cos(ph)*9*sin(ph), (ph, 0, pi/2)), (th, 0, 2*pi)), 27*pi)
check("P4.7", integrate(integrate((4*r**2*cos(th)*sin(th) + 4 - r**2)*r, (r, 0, 2)), (th, 0, 2*pi)), 8*pi)
check("P4.8", flux([z, y, x], [sin(ph)*cos(th), sin(ph)*sin(th), cos(ph)], (ph, 0, pi), (th, 0, 2*pi)),
      Rational(4, 3)*pi)
check("P4.9", 0 + 2*pi + integrate(integrate(v, (u, 0, 2*pi)), (v, 0, 2)), 6*pi)

# ---------------- V. Stokes ----------------
F_51 = [x*y, y*z, z*x]
check("P5.1 curl", curl(F_51), Matrix([-y, -z, -x]))
check("P5.1 stokes", integrate(integrate(-1, (y, 0, 1 - x)), (x, 0, 1)), -Rational(1, 2))
check("P5.1 direct", line(F_51, [1 - t, t, 0], 0, 1) + line(F_51, [0, 1 - t, t], 0, 1)
      + line(F_51, [t, 0, 1 - t], 0, 1), -Rational(1, 2))
F_52 = [y*z, 2*x*z, exp(x*y)]
check("P5.2 curl", curl(F_52), Matrix([x*exp(x*y) - 2*x, y - y*exp(x*y), z]))
check("P5.2 direct", line(F_52, [4*cos(t), -4*sin(t), 5], 0, 2*pi), -80*pi)
F_53 = [y**2, x, z**2]
check("P5.3 curl", curl(F_53), Matrix([0, 0, 1 - 2*y]))
check("P5.3 stokes", integrate(integrate((1 - 2*r*sin(th))*r, (r, 0, 2)), (th, 0, 2*pi)), 4*pi)
check("P5.3 direct", line(F_53, [2*cos(t), 2*sin(t), 3 - 2*cos(t)], 0, 2*pi), 4*pi)
F_54 = [2*y*cos(z), exp(x)*sin(z), x*exp(y)]
check("P5.4 line", line(F_54, [3*cos(t), 3*sin(t), 0], 0, 2*pi), -18*pi)
check("P5.4 disk", integrate(integrate(curl(F_54)[2].subs({z: 0, x: r*cos(th), y: r*sin(th)})*r,
                                       (r, 0, 3)), (th, 0, 2*pi)), -18*pi)
F_55 = [x**2*z**2, y**2*z**2, x*y*z]
check("P5.5 line", line(F_55, [2*cos(t), 2*sin(t), 4], 0, 2*pi), 0)
check("P5.5 curl", curl(F_55), Matrix([x*z - 2*y**2*z, 2*x**2*z - y*z, 0]))

# ---------------- VI. Divergence ----------------
check("P6.1", integrate(div([x*y, y*z, z*x]), (x, 0, 1), (y, 0, 2), (z, 0, 3)), 18)
check("P6.2 div", div([x**3 + y**2, y**3 + z**2, z**3 + x**2]), 3*(x**2 + y**2 + z**2))
check("P6.2", integrate(3*rho**4*sin(ph), (rho, 1, 2), (ph, 0, pi), (th, 0, 2*pi)), Rational(372, 5)*pi)
check("P6.3 div", div([x*y**2, x**2*y, z]), x**2 + y**2 + 1)
check("P6.3", integrate((r**2 + 1)*r, (r, 0, 2), (th, 0, 2*pi), (z, 0, 3)), 36*pi)
check("P6.4 div", div([x, y, z**2]), 2 + 2*z)
check("P6.4", integrate((2 + 2*z)*r, (z, 0, 4 - r**2), (r, 0, 2), (th, 0, 2*pi)), Rational(112, 3)*pi)
check("P6.4 direct", flux([x, y, z**2], [r*cos(th), r*sin(th), 4 - r**2], (r, 0, 2), (th, 0, 2*pi)),
      Rational(112, 3)*pi)
check("P6.5", integrate(div([x**2, y**2, z**2]), (z, 0, 1 - x - y), (y, 0, 1 - x), (x, 0, 1)), Rational(1, 4))
check("P6.6 div", div([2*x, y**3, z**3]), 2 + 3*y**2 + 3*z**2)
check("P6.6", integrate((2 + 3*r**2)*r, (r, 0, 2), (th, 0, 2*pi), (x, 0, 3)), 96*pi)


# =====================================================================
#  GROUP-SLIDE EXAMPLES (worked in Chapters 3-7)
# =====================================================================
# Green
check("G tri", integrate(integrate(y, (y, 0, 1 - x)), (x, 0, 1)), Rational(1, 6))
check("G tri direct", line([x**4, x*y, 0], [t, 0, 0], 0, 1) + line([x**4, x*y, 0], [1 - t, t, 0], 0, 1)
      + line([x**4, x*y, 0], [0, 1 - t, 0], 0, 1), Rational(1, 6))
check("G messy", integrate(integrate(4*r, (r, 0, 3)), (th, 0, 2*pi)), 36*pi)
check("G cw1", -integrate(integrate(2*x - 3, (x, 0, 4)), (y, 0, 3)), -12)
check("G cw1 direct", sum(line([3*y, x**2, 0], s_, 0, 1) for s_ in
                          ([0, 3*t, 0], [4*t, 3, 0], [4, 3 - 3*t, 0], [4 - 4*t, 0, 0])), -12)
check("G cw2", -integrate(integrate(2*x - 5, (x, 0, 4)), (y, 0, 3)), 12)
check("G ex", line([-y**3 + 2*x, x**3 + 5*y, 0], [2*cos(t), 2*sin(t), 0], 0, 2*pi), 24*pi)
# Curl / div
check("CD1 curl", curl([x*z, x*y*z, -y**2]), Matrix([-2*y - x*y, x, y*z]))
check("CD1 div", div([x*z, x*y*z, -y**2]), z + x*z)
check("CD2 curl", curl([x**2*y, -(z**3 - 3*x), 4*y**2]), Matrix([8*y + 3*z**2, 0, 3 - x**2]))
check("CD2 div", div([x**2*y, -(z**3 - 3*x), 4*y**2]), 2*x*y)
# Surfaces
check("S 6.4.2", integrate(integrate(sqrt(1 + 4*r**2)*r, (r, 0, 3)), (th, 0, 2*pi)), pi/6*(37*sqrt(37) - 1))
check("S 6.4.4", integrate(integrate(y*sqrt(2 + 4*y**2), (y, 0, 2)), (x, 0, 1)), 13*sqrt(2)/3)
gS = 2 - 3*y + x**2
check("S prac", integrate(integrate((z + 3*y - x**2).subs(z, gS)*sqrt(1 + diff(gS, x)**2 + diff(gS, y)**2),
                                    (y, -2*x, 0)), (x, 0, 2)), (26*sqrt(26) - 10*sqrt(10))/3)
check("S flux cap", flux([x, y, z], [r*cos(th), r*sin(th), 4 - r**2], (r, 0, 2), (th, 0, 2*pi)), 24*pi)
check("Ex 4.4 inner", integrate(integrand, (x, 0, 1)), 2*y/3 + Rational(41, 6)*y**2 - 2*y**4 + Rational(7, 4))
# Stokes
check("K ellipse", integrate(integrate((1 + 2*r*sin(th))*r, (r, 0, 1)), (th, 0, 2*pi)), pi)
check("K ellipse direct", line([-y**2, x, z**2], [cos(t), sin(t), 2 - sin(t)], 0, 2*pi), pi)
check("K cap", line([x*z, y*z, x*y], [cos(t), sin(t), sqrt(3)], 0, 2*pi), 0)
check("K hemi line", line([-y, x, z**2], [cos(t), sin(t), 0], 0, 2*pi), 2*pi)
check("K hemi curl", curl([-y, x, z**2]), Matrix([0, 0, 2]))
check("K quick", line([-y, x, 0], [2*cos(t), 2*sin(t), 0], 0, 2*pi), 8*pi)
Fr = [x**2, 4*x*y**3, x*y**2]
check("K rect curl", curl(Fr), Matrix([2*x*y, -y**2, 4*y**3]))
check("K rect", integrate(integrate(y**2 + 4*y**3, (y, 0, 1)), (x, 0, 2)), Rational(8, 3))
check("K rect direct", sum(line(Fr, s_, 0, 1) for s_ in
                           ([2*t, 0, 0], [2, t, t], [2 - 2*t, 1, 1], [0, 1 - t, 1 - t])), Rational(8, 3))
check("K extra2", line([y, 2*x - y*z, z**3*x - y], [2*cos(t), sin(t), 1], 0, 2*pi), 2*pi)
check("K extra3", line([z, x, y], [1 - t, t, 0], 0, 1) + line([z, x, y], [0, 1 - t, t], 0, 1)
      + line([z, x, y], [t, 0, 1 - t], 0, 1), Rational(3, 2))
check("K p1", integrate(integrate(9 - 4*x - 6*y, (x, 0, 2 - 2*y)), (y, 0, 1)), Rational(13, 3))
check("K p1 direct", line([z**2, x, y**2], [2 - 2*t, t, 0], 0, 1) + line([z**2, x, y**2], [0, 1 - t, 2*t], 0, 1)
      + line([z**2, x, y**2], [2*t, 0, 2 - 2*t], 0, 1), Rational(13, 3))
check("K p3", line([z**2, 2*x, y], [3*cos(t), 3*sin(t), 9], 0, 2*pi), 18*pi)
check("K p3 surface", integrate(integrate((2 - 2*r*cos(th) - 4*r**3*sin(th))*r, (r, 0, 3)), (th, 0, 2*pi)), 18*pi)
check("K p4", line([2*z, -3*x, 5*y], [2*cos(t), 2*sin(t), 5], 0, 2*pi), -12*pi)
check("Ex 5.1 line (cw)", line([2*y, x*z, x + y], [cos(t), -sin(t), 2 - sin(t)], 0, 2*pi), -pi)
# Divergence
check("V L1 div", div([x*y, y**2 + exp(x*z**2), sin(x*y)]), 3*y)
check("V L1", integrate(3*y, (y, 0, 2 - z), (z, 0, 1 - x**2), (x, -1, 1)), Rational(184, 35))
check("V L2 div", div([x**3 + y*sin(z), 3*x**2*y + z**2, 3*z*(x**2 + y**2)]), 9*x**2 + 3*y**2)
check("V L2", integrate((9*cos(th)**2 + 3*sin(th)**2)*r**3, (z, 0, 4 - r**2), (r, 0, 2), (th, 0, 2*pi)), 64*pi)
check("V L3", integrate(3*rho**4*sin(ph), (rho, 0, 3), (ph, 0, pi), (th, 0, 2*pi)), Rational(2916, 5)*pi)
check("V bonus", integrate(6, (z, 0, 2), (y, 0, 3), (x, 0, 4)), 144)
check("V mq3", integrate(3, (z, 0, 2), (y, 0, 2), (x, 0, 2)), 24)
check("V cone closed", integrate((2 + 2*z)*r, (z, r, 3), (r, 0, 3), (th, 0, 2*pi)), Rational(117, 2)*pi)
check("V cone", Rational(117, 2)*pi - integrate(9*r, (r, 0, 3), (th, 0, 2*pi)), -Rational(45, 2)*pi)
check("V cone direct", -flux([x, y, z**2], [r*cos(th), r*sin(th), r], (r, 0, 3), (th, 0, 2*pi)), -Rational(45, 2)*pi)


# Supplement: extra checks for the full solutions
check("WM6 inner", simplify(integrate(x*y*(4 - x - y), (y, 0, 4 - x)) - x*(4 - x)**3/6), 0)
check("WM8 faces", 1*2*3 + 4*1*3 + 9*1*2, 36)
check("WM8 flux", sum(integrate(integrate(c, a), b) for c, a, b in
      [(1, (y, 0, 2), (z, 0, 3)), (4, (x, 0, 1), (z, 0, 3)), (9, (x, 0, 1), (y, 0, 2))]), 36)


# =====================================================================
#  CHAPTER 9: PREDICTED MULTI-PART PROBLEMS
# =====================================================================
fp1 = x*y**2
check("PE1a grad", grad(fp1) - Matrix([y**2, 2*x*y, 0]), Matrix([0, 0, 0]))
check("PE1b", line([y**2, 2*x*y, 0], [t, t**2, 0], 0, 2), 32)
check("PE1c", line([y**2, 2*x*y, 0], [cos(t), sin(t), 0], 0, 2*pi), 0)
check("PE1d", sline(x + y, [3*t, 4*t, 0], 0, 1), Rational(35, 2))
FP2 = [x*y, x**2, 0]
check("PE2a", sum(line(FP2, s_, 0, 1) for s_ in ([t, 0, 0], [1, t, 0], [1 - t, 1, 0], [0, 1 - t, 0])), Rational(1, 2))
check("PE2b", integrate(x, (x, 0, 1), (y, 0, 1)), Rational(1, 2))
check("PE3a", Rational(1, 2)*line([-y, x, 0], [4*cos(t), 3*sin(t), 0], 0, 2*pi), 12*pi)
check("PE3b", line([x - y, x + y, 0], [4*cos(t), 3*sin(t), 0], 0, 2*pi), 24*pi)
check("PE3c", line([x - y, x + y, 0], [4*cos(t), -3*sin(t), 0], 0, 2*pi), -24*pi)
FP4 = [x*y, y*z, x*z]
check("PE4a curl", curl(FP4), Matrix([-y, -z, -x]))
check("PE4a div", div(FP4), x + y + z)
check("PE4b", curl(FP4).subs({x: 1, y: 2, z: 3}), Matrix([-2, -3, -1]))
check("PE4b norm", curl(FP4).subs({x: 1, y: 2, z: 3}).norm(), sqrt(14))
FP5 = [2*x + y*z, 2*y + x*z, 2*z + x*y]
fp5 = x**2 + y**2 + z**2 + x*y*z
check("PE5a", curl(FP5), Matrix([0, 0, 0]))
check("PE5b", grad(fp5) - Matrix(FP5), Matrix([0, 0, 0]))
check("PE5c", line(FP5, [t, t**2, t**3], 0, 1), 4)
gp6 = 4 - 2*x - 2*y
check("PE6a", integrate(3, (y, 0, 2 - x), (x, 0, 2)), 6)
check("PE6b", integrate(3*gp6, (y, 0, 2 - x), (x, 0, 2)), 8)
check("PE6c", -flux([x, y, z], [x, y, gp6], (y, 0, 2 - x), (x, 0, 2)), 8)  # (y,x) order gives r_y x r_x; negate for upward
cylP = [3*cos(u), 3*sin(u), v]
nP = Matrix(cylP).diff(u).cross(Matrix(cylP).diff(v))
check("PE7a", integrate(sqrt(simplify(nP.dot(nP))), (u, 0, 2*pi), (v, 0, 4)), 24*pi)
check("PE7b", integrate(v*3, (v, 0, 4), (u, 0, 2*pi)), 48*pi)
check("PE7c", flux([x, y, 0], cylP, (u, 0, 2*pi), (v, 0, 4)), 72*pi)
FP8 = [-y**3, x**3, z]
check("PE8a", curl(FP8), Matrix([0, 0, 3*x**2 + 3*y**2]))
check("PE8b", integrate(3*r**3, (r, 0, 1), (th, 0, 2*pi)), Rational(3, 2)*pi)
check("PE8d", line(FP8, [cos(t), sin(t), 1 - cos(t) - sin(t)], 0, 2*pi), Rational(3, 2)*pi)
check("PE8 sin4", integrate(sin(t)**4, (t, 0, 2*pi)), Rational(3, 4)*pi)
FP9 = [2*y, 3*x, z**2]
check("PE9b", line(FP9, [2*cos(t), 2*sin(t), 0], 0, 2*pi), 4*pi)
check("PE9c curl", curl(FP9), Matrix([0, 0, 1]))
check("PE9d", flux(curl(FP9), [r*cos(th), r*sin(th), 4 - r**2], (r, 0, 2), (th, 0, 2*pi)), 4*pi)
FP10 = [x**3, y**3, z]
check("PE10a", integrate((3*r**2 + 1)*r, (r, 0, 2), (th, 0, 2*pi), (z, 0, 3)), 84*pi)
check("PE10b", integrate(3*r, (r, 0, 2), (th, 0, 2*pi)), 12*pi)
check("PE10d", flux(FP10, [2*cos(u), 2*sin(u), v], (u, 0, 2*pi), (v, 0, 3)), 72*pi)
sph2P = [2*sin(ph)*cos(th), 2*sin(ph)*sin(th), 2*cos(ph)]
check("PE11a", integrate(3*rho**2*sin(ph), (rho, 0, 2), (ph, 0, pi), (th, 0, 2*pi)), 32*pi)
check("PE11b", flux([x, y, z], sph2P, (ph, 0, pi), (th, 0, 2*pi)), 32*pi)
check("PE11c", flux([x, y, z], sph2P, (ph, 0, pi/2), (th, 0, 2*pi)), 16*pi)
check("PE11d", integrate(3*rho**2*sin(ph), (rho, 0, 2), (ph, 0, pi/2), (th, 0, 2*pi)), 16*pi)
check("PE12a", line([x, y, z], [cos(t), sin(t), t], 0, 2*pi), 2*pi**2)
check("PE12c", sline(x**2 + y**2 + z**2, [cos(t), sin(t), t], 0, 2*pi), sqrt(2)*(2*pi + 8*pi**3/3))
check("PE12d", integrate(3*rho**2*sin(ph), (rho, 0, 1), (ph, 0, pi), (th, 0, 2*pi)), 4*pi)
# Chapter 8 shortcut formulas
check("WM6 dirichlet", integrate(x*y*(4 - x - y), (y, 0, 4 - x), (x, 0, 4)), Rational(4**5, 120))
check("Ex2.1 centroid", (2*Rational(5, 3) - 2)*Rational(3, 2), 2)


# =====================================================================
#  PHI-FREE METHODS (thin shells, sphere as a graph, outward normal)
# =====================================================================
Rr = symbols('R', positive=True)
check("noPhi WM2 shells", integrate(3*Rr**2*4*pi*Rr**2, (Rr, 0, 2)), Rational(384, 5)*pi)
check("noPhi Level3 shells", integrate(3*Rr**2*4*pi*Rr**2, (Rr, 0, 3)), Rational(2916, 5)*pi)
check("noPhi P6.2 shells", integrate(3*Rr**2*4*pi*Rr**2, (Rr, 1, 2)), Rational(372, 5)*pi)
check("noPhi PE11a shells", integrate(3*4*pi*Rr**2, (Rr, 0, 2)), 32*pi)
check("noPhi PE12d shells", integrate(3*4*pi*Rr**2, (Rr, 0, 1)), 4*pi)
gsph = sqrt(4 - x**2 - y**2)
check("noPhi sphere dS factor", simplify(1 + diff(gsph, x)**2 + diff(gsph, y)**2 - 4/(4 - x**2 - y**2)), 0)
check("noPhi P4.3 graph", integrate(integrate(2*r/sqrt(4 - r**2), (r, 0, sqrt(3))), (th, 0, 2*pi)), 4*pi)
check("noPhi P4.6 graph", integrate(integrate(3*r, (r, 0, 3)), (th, 0, 2*pi)), 27*pi)
check("noPhi P4.8 y^2 part", integrate(integrate((sin(ph)*sin(th))**2*sin(ph), (ph, 0, pi)), (th, 0, 2*pi)),
      Rational(4, 3)*pi)
check("noPhi P4.8 xz part", integrate(integrate(2*sin(ph)*cos(th)*cos(ph)*sin(ph), (ph, 0, pi)), (th, 0, 2*pi)), 0)
check("noPhi PE11b", 2*4*pi*2**2, 32*pi)


# Stokes deck, Practice Problem 2 (parametrized surface) and full-step expansions
RR = Matrix([u*cos(v), u*sin(v), u**2*cos(v)**2])
nRR = RR.diff(u).cross(RR.diff(v))
check("PP2 normal", simplify(nRR - Matrix([-2*u**2*cos(v), 0, u])), Matrix([0, 0, 0]))
cRR = curl([y**2, x*z, x*y]).subs({x: RR[0], y: RR[1], z: RR[2]}, simultaneous=True)
check("PP2 surface", integrate(integrate(simplify(cRR.dot(nRR)), (u, 0, 2)), (v, 0, 2*pi)), 4*pi)
check("PP2 line", line([y**2, x*z, x*y], [2*cos(t), 2*sin(t), 4*cos(t)**2], 0, 2*pi), 4*pi)
check("Level2 theta", integrate(9*cos(th)**2 + 3*sin(th)**2, (th, 0, 2*pi)), 12*pi)
check("PE9 expand", simplify(-8*sin(t)**2 + 12*cos(t)**2 - (2 + 10*cos(2*t))), 0)
check("PE11 half sphere area x2", integrate(integrate(2*2*r/sqrt(4 - r**2), (r, 0, 2)), (th, 0, 2*pi)), 16*pi)

# Official-style full solutions (Chapters 8-9): intermediate steps
zz = symbols('zz', real=True)
check("PE11a cylindrical", integrate(integrate(integrate(3*r, (zz, -sqrt(4 - r**2), sqrt(4 - r**2))), (r, 0, 2)), (th, 0, 2*pi)), 32*pi)
check("PE11a inner", integrate(6*r*sqrt(4 - r**2), (r, 0, 2)), 16)
gup = sqrt(4 - x**2 - y**2)
check("PE11b upper integrand", simplify(x*(x/gup) + y*(y/gup) + gup - 4/gup), 0)
check("PE11b upper", integrate(integrate(4*r/sqrt(4 - r**2), (r, 0, 2)), (th, 0, 2*pi)), 16*pi)
check("PE11d cylindrical", integrate(integrate(integrate(3*r, (zz, 0, sqrt(4 - r**2))), (r, 0, 2)), (th, 0, 2*pi)), 16*pi)
check("PE12d cylindrical", integrate(integrate(integrate(3*r, (zz, -sqrt(1 - r**2), sqrt(1 - r**2))), (r, 0, 1)), (th, 0, 2*pi)), 4*pi)
zt = 1 - cos(t) - sin(t)
check("PE8d expand", simplify(zt*diff(zt, t) - (sin(t) - cos(t) + cos(2*t))), 0)
check("PE8d s4+c4", simplify(sin(t)**4 + cos(t)**4 - (Rational(3, 4) + cos(4*t)/4)), 0)
check("PE8d direct", line([-y**3, x**3, z], [cos(t), sin(t), zt], 0, 2*pi), 3*pi/2)
check("PE10a cylindrical", integrate(integrate(integrate((3*r**2 + 1)*r, (zz, 0, 3)), (r, 0, 2)), (th, 0, 2*pi)), 84*pi)
check("PE10d direct", integrate(integrate(16*(cos(u)**4 + sin(u)**4), (v, 0, 3)), (u, 0, 2*pi)), 72*pi)
check("PE3b direct", line([x - y, x + y, 0], [4*cos(t), 3*sin(t), 0], 0, 2*pi), 24*pi)
check("PE3b integrand", simplify((4*cos(t) - 3*sin(t))*(-4*sin(t)) + (4*cos(t) + 3*sin(t))*3*cos(t) - (12 - 7*sin(t)*cos(t))), 0)
check("PE6b", 3*integrate(integrate(4 - 2*x - 2*y, (y, 0, 2 - x)), (x, 0, 2)), 8)
check("PE2a sides", integrate(1, (t, 0, 1)) + integrate(-(1 - t), (t, 0, 1)), Rational(1, 2))
check("WM5 inner", simplify(integrate(2*x**2*y + 2*y**2*(4 - x**2 - y**2) + x*(4 - x**2 - y**2), (x, 0, 1))
                              - (2*y/3 + Rational(41, 6)*y**2 - 2*y**4 + Rational(7, 4))), 0)
check("WM6 full", sqrt(3)*integrate(integrate(x*y*(4 - x - y), (y, 0, 4 - x)), (x, 0, 4)), 128*sqrt(3)/15)
check("WM8 triple", integrate(2*x + 2*y + 2*z, (x, 0, 1), (y, 0, 2), (z, 0, 3)), 36)

print(f"\n{sum(results)}/{len(results)} checks passed")
