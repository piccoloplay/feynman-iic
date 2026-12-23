"""From the FORM output to the finite contributions IIc, IId, IIa, I, IIe and to C2, in closed form.

Usage:  form amplitudes.frm && python3 derive.py
No reference value enters the calculation: comparisons with the literature are confined to section 4 of the output.
"""
import sympy as sp
from ibp import R, ONE, read_form, f1, f2, normalise, reduce_system, weight

ep, lam, ln2, z2, z3, z4, pi = sp.symbols("epsilon Lambda ln2 zeta2 zeta3 zeta4 pi")   # Lambda = ln(lambda^2/m^2)
ORD = 5                                                                             # orders in eps kept

def gamma_norm(*factors):
    """Product of Gamma(n + c*eps)^s with exp(-gamma_E) factors dropped: factors = (n, c, s).
    Returns (rational function of eps, series in eps). gamma_E cancels because every product used is
    divided by the matching power of Gamma(1+eps)."""
    rational, ln = sp.Integer(1), sp.Integer(0)
    for n, c, s in factors:
        x = sp.Integer(c) * ep
        r = sp.Integer(1)
        if n >= 1:
            for j in range(1, n): r *= j + x
        else:
            for j in range(n, 1): r /= j + x
        rational *= r**s
        ln += s * sum(z * (-x)**k / k for k, z in ((2, z2), (3, z3), (4, z4)))          # ln Gamma(1+x) + gamma_E x
    e = sp.expand(sum(sp.expand(ln)**j / sp.factorial(j) for j in range(ORD + 1)))
    return rational, sum(e.coeff(ep, k) * ep**k for k in range(ORD))

def in_eps(r):
    """Rational coefficient in d -> d = 4 - 2 eps."""
    d = 4 - 2 * ep
    v = lambda p: sum(int(c) * d**i for i, c in enumerate(p.coeffs()))
    return sp.cancel(v(r.n) / v(r.d))

def times(coef, master, n):
    """coef(eps) * rational(eps) * series, expanded through eps^n."""
    rational, series = master
    c = sp.series(sp.cancel(coef * rational), ep, 0, n + ORD).removeO()
    e = sp.expand(sp.expand(c) * series)
    return sum(e.coeff(ep, k) * ep**k for k in range(-6, n + 1))

# ---------------------------------------------------------------- one-loop integrals (exact in d), divided by Gamma(1+eps)
def one(a, b):
    """int d^dk/(i pi^(d/2)) 1/((k^2)^a (k^2-2p.k)^b) = (-1)^(a+b) Gamma(a+b-d/2) Gamma(d-2a-b) / (Gamma(b) Gamma(d-a-b))"""
    rational, series = gamma_norm((a + b - 2, 1, 1), (4 - 2 * a - b, -2, 1), (4 - a - b, -2, -1), (1, 1, -1))
    return sp.Integer(-1)**(a + b) / sp.factorial(b - 1) * rational, series

def one_loop(e, n, photon_mass=False):
    tot = 0
    for (a, b, *_), c in e.items():
        if b <= 0:
            continue                                   # massless tadpole
        if photon_mass and (a, b) == (1, 2):           # the only infrared-divergent integral
            assert n == 0
            tot += in_eps(c).subs(ep, 0) * lam / 2     # -int_0^1 x dx/(x^2+lambda^2(1-x)) = (1/2) ln lambda^2 for lambda -> 0
            continue
        tot += times(in_eps(c), one(a, b), n)
    return sp.expand(tot)

sch = read_form("schwinger.txt")
F2_1 = one_loop(f2(sch), 2)                             # one-loop F2, in units alpha/4pi
L_lam = one_loop(f1(sch), 0, photon_mass=True)          # on-shell F1 at q = 0: vertex counterterm
L_dr = one_loop(f1(sch), 1)                             # the same with dimensional infrared (needed for IIa only)
F2_dm = one_loop(f2(read_form("massins.txt")), 2)       # triangle with one mass insertion

def mass_shift(n):
    """On-shell self-energy Sigma(pslash = m): g^a (pslash-lslash+m) g_a = (2-d)(pslash-lslash) + d m.
    With p.l = (D3-D5)/2 and int 1/l^2 = 0:  dm = 2 J(1,1) - (2-d)/2 J(0,1)."""
    d = 4 - 2 * ep
    return sp.expand(times(sp.Integer(2), one(1, 1), n) - times((2 - d) / 2, one(0, 1), n))

# ---------------------------------------------------------------- two loops: reduction and master integrals
rules, substitute = reduce_system(2, 2)
T, T2, S, M3, N = (0,1,0,1,0), (0,1,0,0,1), (1,0,1,1,0), (0,1,0,1,1), (1,1,1,1,1)
def reduction(name):
    r = substitute(normalise(f2(read_form(name))))
    if T2 in r: r[T] = r.get(T, R(0)) + r.pop(T2)       # same integral after a shift: (tadpole)^2
    return r
rN = substitute({N: ONE})
if T2 in rN: rN[T] = rN.get(T, R(0)) + rN.pop(T2)
def with_N(r):
    """Trades the three-mass sunset for N, which is finite and is needed only at d = 4."""
    r = dict(r)
    if M3 not in r: return r
    c = r.pop(M3) / rN[M3]
    for b, x in rN.items():
        if b != M3: r[b] = r.get(b, R(0)) - c * x
    r[N] = c
    return r
m_T = gamma_norm((-1, 1, 2), (1, 1, -2))                                               # Gamma(-1+eps)^2
rat, ser = gamma_norm((0, 1, 1), (1, -1, 2), (2, -2, -1), (-1, 2, 1), (3, -4, 1), (3, -3, -1), (1, 1, -2))
m_S = (-rat, ser)                                                                     # sunset with one massive line
N4 = -(6 * z2 * ln2 - sp.Rational(3, 2) * z3)                                         # constant.py, pi^2 = 6 zeta2
def two_loop(name):
    r = with_N(reduction(name + ".txt"))
    e = 0
    for a, c in r.items():
        ce = in_eps(c)
        if a == N:
            assert sp.denom(ce).subs(ep, 0) != 0, "N would be needed beyond d = 4"
            e += ce.subs(ep, 0) * N4
        else:
            e += times(ce, m_T if a == T else m_S, 0)
    return sp.expand(e), r

def through_zero(e):
    e = sp.expand(e)
    return sum(e.coeff(ep, k) * ep**k for k in range(-6, 1))
def finite(e):
    e = sp.expand(e)
    assert all(sp.simplify(e.coeff(ep, k)) == 0 for k in range(-6, 0)), f"poles do not cancel: {e}"
    return sp.expand(e.coeff(ep, 0).subs(z2, pi**2 / 6))
NUM = {pi: sp.pi, ln2: sp.log(2), z3: sp.zeta(3)}
def show(name, e):
    print(f"{name:34s} {sp.nsimplify(e)}   = {sp.N(e.subs(lam, 0).subs(NUM), 18)}")

def factors(r):
    f = lambda p: (lambda c, l: " ".join(([str(c)] if c != 1 or not l else []) + [f"({q})" + (f"^{e}" if e > 1 else "") for q, e in l]))(*p.factor())
    return (f(r.n) + "  /  " + f(r.d)).replace("x", "d")

if __name__ == "__main__":
    u = sp.Rational(1, 16)                                                            # (alpha/4pi)^2 -> (alpha/pi)^2
    print("Conventions: Feynman gauge, d = 4-2eps, m = 1, on-shell scheme, photon mass lambda, Lambda = ln(lambda^2/m^2)")
    print("One factor Gamma(1+eps) (4 pi mu^2/m^2)^eps per loop is taken out: it drops out of the finite combinations.\n")
    print("1) One loop, units alpha/4pi")
    print("   F2       =", sp.collect(F2_1, ep), "  -> a = alpha/2pi")
    print("   L        =", L_lam, "   (on-shell vertex F1(0): counterterm, Z1 = Z2)")
    print("   dm       =", sp.collect(mass_shift(0), ep), "   (mass counterterm)")
    print("   F2[dm]   =", sp.collect(through_zero(F2_dm), ep), "   (triangle with one mass insertion)")
    print("\n2) Two loops: exact coefficients of the master integrals in F2(0)")
    print("   T = J(0,1,0,1,0) (tadpole squared), S = J(1,0,1,1,0) (one-mass sunset), N = J(1,1,1,1,1) (finite at d = 4)")
    bare = {}
    for name in ("corner", "selfenergy", "ladder", "crossed"):
        bare[name], r = two_loop(name)
        print("  ", name)
        for a in sorted(r, key=weight):
            print("      ", {T: "T", S: "S", N: "N"}[a], ":", factors(r[a]))
        print("       bare F2 =", bare[name])
    IIc = finite(2 * u * (bare["corner"] - through_zero(L_lam * F2_1)))
    IId = finite(2 * u * (bare["selfenergy"] - through_zero(mass_shift(2) * F2_dm) + through_zero(L_lam * F2_1)))
    IIa = finite(u * (bare["ladder"] - through_zero(L_dr * F2_1)))
    I = finite(u * bare["crossed"])
    print("\n3) Renormalised contributions, units (alpha/pi)^2 (the number is the finite part, Lambda removed)")
    show("IIc", IIc); show("IId", IId); show("IIc + IId", sp.expand(IIc + IId))
    show("IIa (ladder)", IIa); show("I (crossed)", I)

    # Vacuum polarisation: direct numerical integral, not a literature value
    import mpmath as mp
    mp.mp.dps = 25
    loop = lambda z: mp.quad(lambda x: 2 * x * (1 - x) * mp.log(1 + x * (1 - x) * z**2 / (1 - z)), [0, 0.5, 1])
    IIe = mp.quad(lambda z: (1 - z) * loop(z), [0, 0.5, 0.9, 0.99, 0.999, 1])
    print(f"{'IIe (polarisation, numerical)':34s} {mp.nstr(IIe, 15)}")

    print("\n4) COMPARISONS: the literature enters only from here on")
    P67 = -sp.Rational(67, 24) + pi**2/18 + pi**2/3*ln2 - z3/2
    P73 = -sp.Rational(7, 3) + pi**2/3*ln2 - z3/2
    KK = -sp.Rational(323, 24) + 31*pi**2/9 - 49*pi**2/6*ln2 + sp.Rational(107, 4)*z3
    print("   IIc - Petermann 1957                    =", sp.simplify(IIc.subs(lam, 0) - P67))
    print("   (IIc + IId) - reference value           =", sp.simplify(IIc + IId - P73))
    print("   Karplus-Kroll 1950 - IIc                =", sp.expand(KK - IIc.subs(lam, 0)), "=", sp.N((KK - IIc.subs(lam, 0)).subs(NUM), 12))
    tot = sp.N((IIc + IId + IIa + I).subs(NUM), 20) + sp.Float(str(IIe), 20)
    C2 = sp.N(sp.Rational(197, 144) + sp.pi**2/12 + sp.Rational(3, 4)*sp.zeta(3) - sp.pi**2/2*sp.log(2), 20)
    print("   C2: sum of the seven graphs             =", sp.N(tot, 15), "  accepted", sp.N(C2, 15))
