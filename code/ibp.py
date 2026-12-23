"""IBP reduction (Laporta algorithm) of the two-loop on-shell integrals that enter F2(0).

Family, with p^2 = m^2 = 1 and measure d^dk/(i pi^(d/2)) for each loop:
    J(a1..a5) = int int 1 / (D1^a1 D2^a2 D3^a3 D4^a4 D5^a5)
    D1 = k^2, D2 = k^2-2p.k, D3 = l^2, D4 = (k+l)^2-2p.(k+l), D5 = l^2-2p.l
Coefficients are exact rational functions of d (no floating point anywhere).
"""
import re
from collections import defaultdict
from functools import lru_cache
from flint import fmpz_poly, fmpz

class R:
    """Rational function of d with integer coefficients, always in lowest terms."""
    __slots__ = ("n", "d")
    def __init__(self, n, d=None, reduced=False):
        n = n if isinstance(n, fmpz_poly) else fmpz_poly([n])
        d = fmpz_poly([1]) if d is None else (d if isinstance(d, fmpz_poly) else fmpz_poly([d]))
        if not reduced:
            g = n.gcd(d)
            if g != 1:
                n //= g; d //= g
            if d[d.degree()] < 0:
                n = -n; d = -d
        self.n, self.d = n, d
    def __add__(a, b):
        return R(a.n * b.d + b.n * a.d, a.d * b.d)
    def __sub__(a, b):
        return R(a.n * b.d - b.n * a.d, a.d * b.d)
    def __mul__(a, b):
        return R(a.n * b.n, a.d * b.d)
    def __truediv__(a, b):
        return R(a.n * b.d, a.d * b.n)
    def __neg__(a):
        return R(-a.n, a.d, True)
    def __bool__(a):
        return a.n != 0
    def __repr__(a):
        return f"({a.n})/({a.d})".replace("x", "d")
    def __call__(a, x):
        v = lambda p: sum(int(c) * x**i for i, c in enumerate(p.coeffs()))
        return v(a.n) / v(a.d)

D = R(fmpz_poly([0, 1]))
ONE = R(1)


# scalar products in terms of the D_i (multiplied by 2): 2k.k, 2l.l, 2k.l, 2p.k, 2p.l, 2p.p
SP2 = {"kk": {1: 2}, "ll": {3: 2}, "kl": {4: 1, 2: -1, 5: -1}, "pk": {1: 1, 2: -1}, "pl": {3: 1, 5: -1}, "pp": {0: 2}}
def sp2(a, b):
    return SP2["".join(x for x in "pkl" if x in (a, b)) if a != b else a + a] if (a, b) not in (("l", "k"), ("k", "l")) else SP2["kl"]

# gradient of D_i/2 with respect to k and l, as a combination of k, l, p
GRAD = {
    "k": {1: {"k": 1}, 2: {"k": 1, "p": -1}, 4: {"k": 1, "l": 1, "p": -1}},
    "l": {3: {"l": 1}, 5: {"l": 1, "p": -1}, 4: {"k": 1, "l": 1, "p": -1}},
}

def is_zero(a):
    """Scaleless sectors, zero in dimensional regularisation."""
    s = {i + 1 for i, x in enumerate(a) if x > 0}
    return not ({2, 5} <= s or {2, 4} <= s or {4, 5} <= s or {1, 3, 4} <= s)

def canonical(a):
    """Representative under the exchange k <-> l (D1<->D3, D2<->D5)."""
    b = (a[2], a[4], a[0], a[3], a[1])
    return min(a, b, key=weight)

@lru_cache(None)
def weight(a):
    pos = [i for i, x in enumerate(a) if x > 0]
    dots = sum(x - 1 for x in a if x > 0)
    num = -sum(x for x in a if x < 0)
    sector = sum(1 << i for i in pos)
    return (len(pos), sector, dots + num, dots, num, a)

def ibp(a):
    """The six IBP identities with seed a, as {indices: coefficient}."""
    for x in "kl":
        for v in "klp":
            eq = defaultdict(lambda: R(0))
            if x == v:
                eq[a] = eq[a] + D
            for i, g in GRAD[x].items():
                if not a[i - 1]:
                    continue
                for w, c in g.items():
                    for j, cj in sp2(v, w).items():
                        b = list(a); b[i - 1] += 1
                        if j:
                            b[j - 1] -= 1
                        eq[tuple(b)] = eq[tuple(b)] + R(-a[i - 1] * c * cj)
            out = defaultdict(lambda: R(0))
            for b, c in eq.items():
                if c and not is_zero(b):
                    b = canonical(b)
                    out[b] = out[b] + c
            out = {b: c for b, c in out.items() if c}
            if out:
                yield out

def seeds(dots_max, num_max):
    from itertools import product
    found = []
    for s in range(1, 32):
        pos = [i for i in range(5) if s >> i & 1]
        neg = [i for i in range(5) if not s >> i & 1]
        if is_zero(tuple(1 if i in pos else 0 for i in range(5))):
            continue
        for pt in product(range(dots_max + 1), repeat=len(pos)):
            if sum(pt) > dots_max: continue
            for nm in product(range(num_max + 1), repeat=len(neg)):
                if sum(nm) > num_max: continue
                a = [0] * 5
                for i, x in zip(pos, pt): a[i] = 1 + x
                for i, x in zip(neg, nm): a[i] = -x
                found.append(tuple(a))
    found.sort(key=weight)
    return found

def reduce_system(dots_max, num_max):
    """Gaussian elimination: each row expresses its heaviest integral through lighter ones."""
    rules = {}
    def substitute(eq):
        while True:
            da = [b for b in eq if b in rules]
            if not da:
                return eq
            b = max(da, key=weight)
            c = eq.pop(b)
            for b2, c2 in rules[b].items():
                n = eq.get(b2)
                n = c * c2 if n is None else n + c * c2
                if n: eq[b2] = n
                else: eq.pop(b2, None)
    for n, a in enumerate(seeds(dots_max, num_max)):
        for eq in ibp(a):
            eq = substitute(eq)
            if eq:
                t = max(eq, key=weight)
                c = eq.pop(t)
                rules[t] = {b: -(x / c) for b, x in eq.items()}
    return rules, substitute

def read_form(name):
    """Reads G and V written by amplitudes.frm, as {indices: coefficient in d}."""
    text = open("data/" + name).read()
    out = {}
    for letter in "GV":
        body = re.search(letter + r" =(.*?);", text, re.S).group(1)
        e = {}
        for ind, coef in re.findall(r"J\(([-\d,]+)\)\s*\*\s*\(([^()]*)\)", body):
            p = fmpz_poly([0]); den = 1
            pieces = re.findall(r"([+-]?)\s*([^+\-\s][^+\-]*)", coef.replace(" ", ""))
            terms = []
            for s, t in pieces:
                c, g = 1, 0; dn = 1
                for f in t.split("*"):
                    if f.startswith("d"):
                        g = int(f[2:]) if "^" in f else 1
                    elif "/" in f:
                        u, w = f.split("/"); c, dn = int(u), int(w)
                    else:
                        c = int(f)
                terms.append((-c if s == "-" else c, dn, g))
            r = R(0)
            for c, dn, g in terms:
                r = r + R(fmpz_poly([0] * g + [c]), dn)
            e[tuple(map(int, ind.split(",")))] = r
        out[letter] = e
    return out

def f2(gv):
    """F2(0) = -[ G/(8(d-1)) + (d-1) V/8 ] / (d-2), from the Gordon decomposition."""
    d1 = D - ONE; d2 = D - R(2); eight = R(8)
    e = defaultdict(lambda: R(0))
    for a, c in gv["G"].items(): e[a] = e[a] - c / (eight * d1 * d2)
    for a, c in gv["V"].items(): e[a] = e[a] - c * d1 / (eight * d2)
    return {a: c for a, c in e.items() if c}

def f1(gv):
    return {a: c / R(8) for a, c in gv["V"].items()}

def normalise(e):
    out = {}
    for a, c in e.items():
        if is_zero(a): continue
        a = canonical(a)
        n = out.get(a, R(0)) + c
        if n: out[a] = n
        else: out.pop(a, None)
    return out
