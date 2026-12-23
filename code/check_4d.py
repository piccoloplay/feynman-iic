"""Second route for IIc and IId, independent of derive.py: d = 4, subtracted integrands (IIc in the form of
Karplus-Kroll Eq. 42), numerical integration.

The inner subgraph is already renormalised on shell, so neither dimensional regularisation nor IBP is needed.
The outer loop is rotated to Euclidean space: k^2 = -K^2, p.k = i K cos(t), d^4k/(i pi^2) = (4/pi) K^3 dK sin(t)^2 dt.
The photon mass survives only in Delta0 = u^2 + lambda^2 (1-u). That part is done by hand, Lambda = ln(lambda^2/m^2):
    IIc:  int_0^1 u du 4(1-u-u^2/2)/Delta0 = -2 Lambda - 5   times the one-loop F2 = 2
    IId:  int_0^1 du 4u(1-u^2)/Delta0      = -2 Lambda - 2   times minus the one-loop F2 = 2

Usage:  form four_dim.frm && python3 check_4d.py
"""
import re
from multiprocessing import Pool
import numpy as np

text = open("data/four_dim.txt").read().replace("\n", " ")
text = re.sub(r"(\d)\./(\d)\.", r"\1./\2.", text).replace("pow(", "power(")
power = lambda b, n: b**n
CODE = {n: compile(re.search(n + r" = (.*?);", text).group(1).strip(), n, "eval") for n in ("ONELOOP", "IIC", "IID")}

def tanh_sinh(n, h_max=3.0):
    """Nodes in (0,1) and weights; copes with logarithmic end-point singularities. Returns x, 1-x, w."""
    t = np.linspace(-h_max, h_max, n); h = t[1] - t[0]
    s = np.pi / 2 * np.sinh(t)
    x = 1 / (1 + np.exp(-2 * s)); y = 1 / (1 + np.exp(2 * s))
    return x, y, h * np.pi * np.cosh(t) * x * y

def outer(nK, nT):
    """Outer-loop nodes: K = X/(1-X). The electron denominator k^2-2p.k has a peak of width K/2 around cos t = 0:
    c = cos t = (K/2) sinh(s) spreads it. c in (0,1) is enough: c -> -c gives the complex conjugate (factor 2, real part)."""
    x, y, w = tanh_sinh(nK)
    xs, ys, ws = tanh_sinh(nT)
    for X, Y, W in zip(x, y, w):
        K = X / Y
        S = np.arcsinh(2 / K); s = S * xs
        c = K / 2 * np.sinh(s)
        sine = np.sqrt(np.maximum(1 - c**2, 0))
        yield X, W, K, c, 2 / Y**2 * K**3 * ws * S * K / 2 * np.cosh(s) * sine * 4 / np.pi     # sin^2 t dt = sqrt(1-c^2) dc

def one_loop(nK, nT):
    tot = 0.0
    for X, W, K, c, w in outer(nK, nT):
        kk = -K**2; pk = 1j * K * c
        tot += W * np.sum(w * (eval(CODE["ONELOOP"], {"power": power, "kk": kk, "pk": pk}) / (kk * (kk - 2 * pk)**2)).real)
    return tot

def corner_slices(nK, nT, nu, nv):
    """IIc: for each K, the contribution of every (u, v) node, already summed over the angle."""
    u, um, wu = tanh_sinh(nu); v, vm, wv = tanh_sinh(nv)
    U = u[:, None]; Um = um[:, None]; V = v[None, :]
    x1 = U * V; x1m = Um + U * vm[None, :]                          # 1 - u v without cancellations
    P = wu[:, None] * wv[None, :] * U
    for X, W, K, c, w in outer(nK, nT):
        t = np.zeros((nu, nv))
        for cj, wj in zip(c, w):
            if wj == 0: continue
            kk = -K**2; pk = 1j * K * cj
            Du = 1 + (2 * V * Um * pk - V * x1m * kk) / U            # Delta/u^2
            env = {"power": power, "kk": kk, "pk": pk, "u": U, "x1": x1, "RD": 1 / (Du * U**2), "LG": np.log(Du)}
            t += wj * (P * eval(CODE["IIC"], env) / (kk * (kk - 2 * pk)**2)).real
        yield X, W, t

def selfenergy_slices(nK, nT, nu):
    """IId: for each K, the contribution of every (angle, u) node."""
    u, um, wu = tanh_sinh(nu)
    for X, W, K, c, w in outer(nK, nT):
        kk = -K**2; pk = 1j * K * c[:, None]
        D = kk - 2 * pk                                             # r^2 - 1
        Du = 1 - um * D / u                                         # Delta/u^2, Delta = u^2 - u(1-u) D
        env = {"power": power, "kk": kk, "pk": pk, "u": u, "RD": 1 / (Du * u**2), "LG": np.log(Du), "ID": 1 / D}
        yield X, W, c, w[:, None] * (wu * eval(CODE["IID"], env) / (kk * D**3)).real

def corner(*n): return sum(W * np.sum(t) for X, W, t in corner_slices(*n))
def selfenergy(*n): return sum(W * np.sum(t) for X, W, c, t in selfenergy_slices(*n))

# two mirror graphs, 1/16 from (alpha/4pi)^2 to (alpha/pi)^2, hand-made photon-mass part times the one-loop F2 = 2
finite_IIc = lambda E: 2 / 16 * (E - 5 * 2)
finite_IId = lambda E: 2 / 16 * (E + 2 * 2)

if __name__ == "__main__":
    print("one loop, F2 in units alpha/4pi (Schwinger: 2):", f"{one_loop(101, 81):.12f}")
    print("\nIIc: grid (K, angle, u, v), subtracted integral, finite part; the coefficient of Lambda is 2/16*(-2)*2 = -1/2")
    grids = [(31, 31, 31, 31), (51, 41, 51, 41), (71, 61, 71, 61), (101, 81, 101, 81)]
    with Pool(4) as pool:
        for n, E in zip(grids, pool.starmap(corner, grids)):
            print(f"   {str(n):20s} E = {E:.10f}   IIc = {finite_IIc(E):.10f}")
    print("\nIId: grid (K, angle, u), subtracted integral, finite part; the coefficient of Lambda is 2/16*(+2)*2 = +1/2")
    for n in [(51, 51, 51), (101, 81, 101), (161, 121, 161)]:
        E = selfenergy(*n)
        print(f"   {str(n):20s} E = {E:.10f}   IId = {finite_IId(E):.10f}")
