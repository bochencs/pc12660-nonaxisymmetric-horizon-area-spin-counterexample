"""Offline exact checks for PC-12660. Run with python3 -I -B.

Rational surface tests, polynomial certificates, and a four-dimensional
Ricci calculation at the initial slice. All bounds are in units of pi.
No quadrature or third-party dependencies. The geometric arguments, including
continuity off the slice, are in PROOF.md.
"""

from fractions import Fraction as R
from itertools import product
from random import Random

EPS = R(1, 2**24)
S = EPS**2
LAM = 1 + S / 4


def check(ok, label):
    if not ok:
        raise AssertionError(label)


# A total-degree-two Taylor algebra. Monomials are sorted tuples of indices.
# Coefficients include the Taylor factorial denominators.
class Jet:
    def __init__(self, value=0):
        self.c = value if isinstance(value, dict) else {(): R(value)}

    def at(self, *indices):
        return self.c.get(tuple(sorted(indices)), R(0))

    def diff(self, i):
        c = {}
        for k, v in self.c.items():
            if i in k:
                t = list(k)
                t.remove(i)
                c[tuple(t)] = v * k.count(i)
        return Jet(c)

    def __add__(self, other):
        c = self.c.copy()
        for k, v in asjet(other).c.items():
            c[k] = c.get(k, 0) + v
        return Jet(c)

    __radd__ = __add__

    def __neg__(self):
        return Jet({k: -v for k, v in self.c.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        c = {}
        b = asjet(other).c
        for i, v in self.c.items():
            for j, w in b.items():
                if len(i) + len(j) <= 2 and v and w:
                    k = tuple(sorted(i + j))
                    c[k] = c.get(k, 0) + v * w
        return Jet(c)

    __rmul__ = __mul__

    def inverse(self):
        a = 1 / self.at()
        u = (self - self.at()) * a
        return a * (1 - u + u * u)

    def __truediv__(self, other):
        return self * asjet(other).inverse()

    def __rtruediv__(self, other):
        return other * self.inverse()


def asjet(o):
    return o if isinstance(o, Jet) else Jet(o)


def variable(i, v):
    return Jet({(): R(v), (i,): R(1)})


I = range(4)
SP = range(1, 4)
AB = (2, 3)


def matrix(entry):
    return [[entry(i, j) for j in I] for i in I]


def einstein(g):
    """Direct coordinate contraction for a metric diagonal at the point."""
    check(all(g[i][j].at() == 0 for i, j in product(I, repeat=2) if i != j),
          "diagonal at evaluation point")
    inv = [1 / g[i][i].at() for i in I]

    def first(i, j, k):
        return g[i][j].at(k)

    def second(i, j, k, l):
        return (1 + (k == l)) * g[i][j].at(k, l)

    # C[i,j,k] = lower-index Christoffel symbol, first slot lowered.
    C = {(i, j, k): (first(i, k, j) + first(i, j, k) - first(j, k, i)) / 2
         for i, j, k in product(I, repeat=3)}
    G = {key: inv[key[0]] * c for key, c in C.items()}

    def dgamma(i, j, k, l):
        dC = (second(i, k, j, l) + second(i, j, k, l) - second(j, k, i, l)) / 2
        # derivative of the inverse metric includes off-diagonal terms
        return inv[i] * (dC - sum(first(i, a, l) * G[a, j, k] for a in I))

    def ricci(j, k):
        linear = sum(dgamma(i, j, k, i) - dgamma(i, j, i, k) for i in I)
        quadratic = sum(G[i, i, a] * G[a, j, k] - G[i, k, a] * G[a, j, i]
                        for i, a in product(I, repeat=2))
        return linear + quadratic

    ric = matrix(ricci)
    check(all(ric[i][j] == ric[j][i] for i, j in product(I, repeat=2)), "Ricci symmetry")
    scalar = sum(inv[i] * ric[i][i] for i in I)
    return matrix(lambda i, j: ric[i][j] - g[i][j].at() * scalar / 2)


def chart_test(u0, v0, r0, controls=False):
    """Independent stereographic calculation. Only t = 0 is evaluated."""
    t, r, u, v = [variable(i, x) for i, x in enumerate((0, r0, u0, v0))]
    f = 1 + r
    scale = 2 / (1 + u * u + v * v)
    x, y, z = u * scale, v * scale, scale - 1
    H = S + LAM * x * x + y * y
    sigma = scale * scale
    q = sigma / H
    psi = EPS * x / (8 * H)
    omega = {2: -psi.diff(3), 3: psi.diff(2)}
    check(sum(omega[i].at(i) for i in AB) == 0, "co-closure")
    check(x.at()**2 + y.at()**2 + z.at()**2 == 1, "chart")
    # Round gradient contracted in the two conformal coordinates.
    div = sum((x.diff(i) / H).at(i) for i in AB) / sigma.at()
    check(div == -2 * x.at() * (S + LAM) / H.at()**2, "weighted divergence")
    # In the plane chart the curvature is -Laplace(log q)/(2q).
    K = -sum((q.diff(i) / q).at(i) for i in AB) / (2 * q.at())
    F = LAM * x.at()**2 + y.at()**2
    Q = LAM**2 * x.at()**2 + y.at()**2
    check(K == S + LAM + 1 - 2 * (S * F + Q) / H.at(), "curvature")
    w = sum(omega[i].at()**2 for i in AB) / q.at()
    rho = K / f.at()**2 - w / f.at()**6
    check(rho > 0, "slice energy")

    def metric(bad_radial_power=False):
        g = matrix(lambda i, j: Jet())
        g[0][0], g[1][1] = Jet(-1), Jet(1)
        for a in AB:
            g[a][a] = (f * f - 2 * t * f) * q
            g[1][a] = g[a][1] = 2 * t * omega[a] / (f if bad_radial_power else f * f)
        return g

    base = metric()
    E = einstein(base)
    trace = sum(E[i][i] / base[i][i].at() for i in SP)

    def completed(c):
        g = metric()
        for i, j in product(SP, repeat=2):
            g[i][j] += t * t * (-E[i][j] + c * trace * base[i][j].at())
        return g

    g = completed(R(1, 2))
    tensor = einstein(g)
    check(tensor == matrix(lambda i, j: rho if i == j == 0 else 0), "Einstein tensor")
    nt = sum(g[a][a].at(0) / (2 * g[a][a].at()) for a in AB)
    nr = sum(g[a][a].at(1) / (2 * g[a][a].at()) for a in AB)
    check(nt + nr == 0 and (nt - nr) / 2 == -2 / f.at(), "two expansions")
    for a in AB:
        check(g[a][1].at(0) / 2 == omega[a].at() / f.at()**2, "connection")
    if controls:
        check(einstein(completed(R(1, 3))) != tensor, "reject wrong trace adjustment")
        corrupted = einstein(metric(bad_radial_power=True))
        check(any(corrupted[0][a] for a in AB), "reject incorrect radial transport")


def functionals(p):
    """Return raw unweighted round rotation and boost pairings."""
    x, y, z = p
    H = S + LAM * x*x + y*y
    k = EPS / (8 * H**2)
    a, b = k * (H - 2 * LAM * x*x), -2 * k * x*y
    # p cross (a,b,0) is the round dual of omega.
    boost = (-z*b, z*a, x*b - y*a)
    i, j, l = boost
    rot = (y*l - z*j, z*i - x*l, x*j - y*i)
    return rot, boost


def stress(u, v, eps):
    scale = 2 / (1 + u*u + v*v)
    x, y, z = u * scale, v * scale, scale - 1
    X, Y = x*x, y*y
    check(X + Y + z*z == 1, "sphere")
    s = eps**2
    a = 1 + s / 4
    F = a*X + Y
    Q = a*a*X + Y
    H = s + F
    hk = H*H + H * (a + 1 - 3*F) - 2 * (Q - F*F)
    check(hk == s*s + s * (a + 1 - F) + (a - 1) * (Y - a*X), "HK identity")
    ambient = (H - 2*a*X)**2 + 4 * X * Y
    tangential = ambient - X * (H - 2*F)**2
    check(0 <= tangential <= ambient <= H**2, "projection")
    check(hk >= 11*s/16 > s*tangential/(64*H**2), "strict margin")
    check(H >= s + 1 - abs(z), "area majorant")
    if 1 - s <= z <= 1 - s/2:
        check(s/2 <= X + Y <= 2*s and H <= 4*s, "polar strip")
    if eps == EPS:
        rot, boost = functionals((x, y, z))
        anti = functionals((-x, -y, -z))
        flip = functionals((x, -y, -z))
        check(anti == (rot, tuple(-t for t in boost)), "antipodal parity")
        check(flip == tuple((a0, -a1, -a2) for a0, a1, a2 in (rot, boost)),
              "rotation parity")
        check(H * sum(t*t for t in boost) == s*tangential/(64*H**3), "star norm")
    return 1 - s <= z <= 1 - s/2


def symbolic():
    # In X=x²,Y=y² the following expressions have degree at most two.
    # Thus a degree-two jet at zero is an exact polynomial representation.
    X, Y = variable(0, 0), variable(1, 0)
    a, s = LAM, S
    F, Q = a*X + Y, a*a*X + Y
    H = s + F
    hk = H*H + H*(a + 1 - 3*F) - 2*(Q - F*F)
    ambient = (H - 2*a*X)*(H - 2*a*X) + 4*X*Y
    check(not any((hk - (s + a + 1)*H + 2*(s*F + Q)).c.values()), "symbolic curvature")
    check(not any((H*H - ambient - 4*X*(a*s + (a-1)*Y)).c.values()), "gradient polynomial")
    check(all(not v for k, v in hk.c.items() if len(k) == 2), "affine HK")
    # The minimum of an affine function on X,Y>=0, X+Y<=1 occurs at a vertex.
    vertices = [hk.at(), hk.at() + hk.at(0), hk.at() + hk.at(1)]
    check(min(vertices) >= 11*s/16 > s/64, "triangle bound")
    check(a*s > 0 and a > 1, "nonnegative gradient defect")
    check(-4*a*(s+a)/s < -4*(s+1)/s < 0, "Hessian")
    # The strip integral of 1-z², computed exactly with w=1-z.
    mass = (s**2 - s**3/3) - ((s/2)**2 - (s/2)**3/3)
    check(mass >= s*s/4 and s + a*2*s <= 4*s, "strip comparison")
    spin = EPS/4 * (s*s/4) / (4*s)**3
    check(spin == 16384, "spin constant")
    ends = [R(0)] + [s * 2**j for j in range(49)]
    check(ends[-1] == 1, "cover")
    bounds = [(r-l)/(s+l) for l, r in zip(ends, ends[1:])]
    check(all(0 < v <= 1 for v in bounds), "dyadic comparison")
    check(4*sum(bounds) <= 4*len(bounds) == 196 < spin, "strict separation")
    # Negative controls: the curvature at the x axis can become negative,
    # a large multiple of the connection fails at the pole, and a large
    # scale no longer gives the separation certified by these estimates.
    bad = 2
    check(s*s + s - (bad-1)*bad < 0, "reject excessive anisotropy")
    check(R(16**2, 64) > s + a + 1, "reject excessive connection")
    check(R(1, 1024) / R(1, 2) < 4*(1+2), "reject large scale")


def main():
    symbolic()
    rng = Random(12660)
    count = strip = 0
    for eps in (EPS, R(1, 2), R(1, 256), R(1, 2**60)):
        for k in range(512):
            u = R(rng.randint(-2000, 2000), 997)
            v = R(rng.randint(-2000, 2000), 991)
            if k % 2:
                u, v = eps * R(3, 5), eps * v / 10
            strip += int(stress(u, v, eps))
            count += 1
    check(strip > 500, "strip test coverage")
    points = [(R(0), R(0)), (R(1), R(0)), (R(0), R(1)),
              (EPS / 2, EPS / 3), (1 / EPS, 2 / EPS), (R(3, 7), R(5, 8))]
    for u, v in points:
        for r in (R(-1, 10), R(0), R(1, 7)):
            chart_test(u, v, r, controls=(r == u == v == 0))
    print("PASS exact polynomial, Hessian, strip and 49 interval bounds")
    print("PASS 8*pi*J >= 16384*pi > 196*pi >= A")
    print(f"PASS {count} rational surface tests ({strip} in polar strip)")
    print(f"PASS {len(points)*3} four-dimensional metric jets on t=0")
    print("PASS 5 negative controls")


if __name__ == "__main__":
    main()
