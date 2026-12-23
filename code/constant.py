"""The only non-elementary constant: N = J(1,1,1,1,1) at d = 4, that is -I with

  I = int_{P,Q>1} dP dQ/(PQ-1) int_1^P da int_1^Q db 1/(Q a^2 - 2ab + P b^2)        (Feynman parameters)
    = int_0^1 int_0^1 ln x ln y / [(1-xy)(x+y-2xy)] dx dy
    = int_0^1 ln x/(1-x)^2 [Li2(2-1/x) - Li2(x)] dx
    = pi^2 ln 2 - (3/2) zeta(3)

Every step of the derivation by hand is checked numerically here.

Usage:  python3 constant.py
"""
from mpmath import mp, mpf, quad, log, polylog, pi, zeta, re
mp.dps = 25
exact = pi**2*log(2) - mpf(3)/2*zeta(3)
print("pi^2 ln2 - 3/2 zeta(3)        =", exact)
g = lambda x: re(polylog(2, 2-1/x)) - polylog(2, x)
def f(x):
    return log(x)/(1-x)**2*g(x)
mp.dps = 40
print("integral over one variable     =", mp.nstr(quad(f, [0, mpf(1)/100, mpf(1)/4, mpf(1)/2, mpf(3)/4, 1-mpf(10)**-3, 1-mpf(10)**-8]), 15), "(cut at 1-1e-8)")
mp.dps = 25
gp = lambda x: (-log(x)+2*log(1-x))/x + 2*(log(x)-log(1-x))/(2*x-1)
h = lambda x: log(1-x) + x*log(x)/(1-x)
print("-int g'(x) h(x) dx            =", -quad(lambda x: gp(x)*h(x), [0, mpf(1)/4, mpf(1)/2-mpf(10)**-9]) - quad(lambda x: gp(x)*h(x), [mpf(1)/2+mpf(10)**-9, mpf(3)/4, 1]), "(1e-9 around x = 1/2 removed)")
a, b = log, lambda x: log(1-x)
pieces = {
 "int (2b^2-ab)/x = 3 z3": (quad(lambda x: (2*b(x)**2-a(x)*b(x))/x, [0, .5, 1]), 3*zeta(3)),
 "int (2ab-a^2)/(1-x) = 0": (quad(lambda x: (2*a(x)*b(x)-a(x)**2)/(1-x), [0, .5, 1]), mpf(0)),
 "int 2a(a-b)/(1-x) = 2 z3": (quad(lambda x: 2*a(x)*(a(x)-b(x))/(1-x), [0, .5, 1]), 2*zeta(3)),
 "int 4a(a-b)/(2x-1) = -4 Re Li3(2)": (quad(lambda x: 4*a(x)*(a(x)-b(x))/(2*x-1), [0, .25, mpf(1)/2-mpf(10)**-10]) + quad(lambda x: 4*a(x)*(a(x)-b(x))/(2*x-1), [mpf(1)/2+mpf(10)**-10, .75, 1]), -4*re(polylog(3, 2))),
 "Re Li3(2) = pi^2 ln2/4 + 7 z3/8": (re(polylog(3, 2)), pi**2*log(2)/4+mpf(7)/8*zeta(3)),
}
for n, (u, v) in pieces.items():
    print(f"{n:40s} {mp.nstr(u, 12):>18s} {mp.nstr(v, 12):>18s}")
mp.dps = 15
print("double integral               =", mp.nstr(quad(lambda x, y: log(x)*log(y)/((1-x*y)*(x+y-2*x*y)), [0, .5, 1], [0, .5, 1]), 7))
