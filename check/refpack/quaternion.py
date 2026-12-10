"""Definite quaternion algebra B = (-1, -3)_Q, maximal order O, and two special orders of 3-power level.

Model:
  E = Z[w] with w^2 = w - 1 (Eisenstein integers), O = E + E*i with i^2 = -1
  and i*z = conj(z)*i for z in E. Basis: (1, w, i, w*i).
  Reduced norm: nrd((a0, a1, b0, b1)) = a0^2 + a0*a1 + a1^2 + b0^2 + b0*b1 + b1^2.
  Trace form trd(x * conj(y)) has Gram A2 + A2 (det 9); O is maximal with 12 units
  and class number 1 (Euclidean for nrd).

Orders:
  R_243 = Z[i] + 9*O       (Q_3(i) unramified; 9*O = P^4, reduced disc 3^5 = 243, m = 9)
  R_729 = Z[x] + 9*pi*O    (pi = 2w - 1, pi^2 = -3; x = (1 - 2w) + (1 + w)*i, x^2 = -6,
                            Q_3(x) = Q_3(sqrt(3)) ramified; 9*pi*O = P^5, disc 3^6 = 729, m = 27)
"""
from fractions import Fraction

from . import lattice as L


def emul(a0, a1, b0, b1):
    return (a0 * b0 - a1 * b1, a0 * b1 + a1 * b0 + a1 * b1)


def econj(a0, a1):
    return (a0 + a1, -a1)


def mul(x, y):
    ac = emul(x[0], x[1], y[0], y[1])
    bd = emul(x[2], x[3], *econj(y[2], y[3]))
    ad = emul(x[0], x[1], y[2], y[3])
    bc = emul(x[2], x[3], *econj(y[0], y[1]))
    return (ac[0] - bd[0], ac[1] - bd[1], ad[0] + bc[0], ad[1] + bc[1])


def conj(x):
    a = econj(x[0], x[1])
    return (a[0], a[1], -x[2], -x[3])


def nrd(x):
    return x[0] ** 2 + x[0] * x[1] + x[1] ** 2 + x[2] ** 2 + x[2] * x[3] + x[3] ** 2


def trd(x):
    return 2 * x[0] + x[1]


def red(x, m):
    return tuple(t % m for t in x)


BASIS = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
TRACE_GRAM = [[trd(mul(x, conj(y))) for y in BASIS] for x in BASIS]
PI = (-1, 2, 0, 0)
X729 = (1, -2, 1, 1)
GLOBAL_UNITS = [
    x
    for x in (
        (a, b, c, d)
        for a in range(-1, 2)
        for b in range(-1, 2)
        for c in range(-1, 2)
        for d in range(-1, 2)
    )
    if nrd(x) == 1
]


def inverse_mod(u, m):
    n = nrd(u) % m
    k = pow(n, -1, m)
    return red(tuple(k * t for t in conj(u)), m)


class Order:
    """An order R containing m*O, defined by additive generators of R / m*O."""

    def __init__(self, name, m, gens):
        self.name = name
        self.m = m
        self.gens = [red(g, m) for g in gens]
        span = {(0, 0, 0, 0)}
        frontier = [(0, 0, 0, 0)]
        while frontier:
            new = []
            for s in frontier:
                for g in self.gens:
                    t = red(tuple(a + b for a, b in zip(s, g)), m)
                    if t not in span:
                        span.add(t)
                        new.append(t)
            frontier = new
        self.elements = span
        assert all(red(mul(a, b), m) in span for a in self.gens for b in self.gens), "not closed under multiplication"
        assert (1, 0, 0, 0) in span
        self.units = [r for r in span if nrd(r) % 3]

    def ideal_key(self, u):
        m = self.m
        return L.hnf_rows(
            [red(mul(u, g), m) for g in self.gens]
            + [tuple(m * int(i == k) for k in range(4)) for i in range(4)],
            4,
        )

    def connecting(self, u, v):
        """Canonical row HNF of L = O cap u R_3 v^{-1}."""
        m = self.m
        vi = inverse_mod(v, m)
        gens = [red(mul(mul(u, g), vi), m) for g in self.gens]
        return L.hnf_rows(gens + [tuple(m * int(i == k) for k in range(4)) for i in range(4)], 4)


def gram_of_rows(rows):
    b = L.transpose([list(r) for r in rows])
    return L.congr(b, TRACE_GRAM)


def order243():
    return Order("Z[i] + 9O (level 243, unramified)", 9, [(1, 0, 0, 0), (0, 0, 1, 0)])


def order729():
    g9pi = [mul((9 * PI[0], 9 * PI[1], 0, 0), e) for e in BASIS]
    return Order("Z[x] + 9*pi*O, x^2 = -6 (level 729, ramified +3)", 27, [(1, 0, 0, 0), X729] + g9pi)


def unit_group_generators(m):
    cand = [(0, 1, 0, 0), (0, 0, 1, 0), (1, 0, 1, 0), (1, 1, 1, 0), (1, 0, 0, 1), (2, 0, 1, 1)]
    for e in BASIS:
        cand.append(red(tuple(a + b for a, b in zip((1, 0, 0, 0), mul(PI, e))), m))
        cand.append(red(tuple(a + 3 * b for a, b in zip((1, 0, 0, 0), e)), m))
    return [c for c in cand if nrd(c) % 3]


def canonical_class_set(order):
    """Canonical right ideal class representatives u_k for O^x \\ O_3^x / R_3^x.

    Cosets are keyed by canonical HNF of u*R; within each coset the lexicographically
    least tuple mod m is chosen, and classes are ordered by least HNF key in each O^x-orbit.
    """
    m = order.m
    keys = {order.ideal_key((1, 0, 0, 0)): (1, 0, 0, 0)}
    queue = [(1, 0, 0, 0)]
    gens = unit_group_generators(m)
    while queue:
        u = queue.pop()
        for g in gens:
            v = red(mul(g, u), m)
            k = order.ideal_key(v)
            if k not in keys:
                keys[k] = v
                queue.append(v)
            elif v < keys[k]:
                keys[k] = v
    for k, u in list(keys.items()):
        best = u
        for ru in order.units:
            cand = red(mul(u, ru), m)
            if cand < best:
                best = cand
        keys[k] = best
    n_units = (
        sum(
            1
            for a in range(m)
            for b in range(m)
            for c in range(m)
            for d in range(m)
            if (a * a + a * b + b * b + c * c + c * d + d * d) % 3
        )
        if m <= 9
        else 8 * (m**4) // 9
    )
    expected = Fraction(n_units, len(order.units))
    assert expected.denominator == 1 and len(keys) == expected
    reps, stabs, seen = [], [], set()
    for k in sorted(keys):
        if k in seen:
            continue
        orbit_keys = sorted({order.ideal_key(red(mul(e, keys[k]), m)) for e in GLOBAL_UNITS})
        seen.update(orbit_keys)
        reps.append(keys[orbit_keys[0]])
        stabs.append(len(GLOBAL_UNITS) // len(orbit_keys))
    return reps, stabs, len(keys), n_units
