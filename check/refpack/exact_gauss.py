"""Exact cyclotomic and local Gauss-sum arithmetic at powers of 3 (Python stdlib only).

Computes unnormalized Gauss sums G_{3^k}(G) = sum_{x in (Z/3^k)^4} zeta_{3^k}^{x^T G x / 2}
exactly in Z[zeta_{3^k}] = Z[t] / (1 + t^{3^{k-1}} + t^{2*3^{k-1}}) and normalized sums
S_{3^k}(G) = 3^{-4k} G_{3^k}(G) exactly in Q(omega) = Q(sqrt(-3)) where 1 + 2*omega = +i*sqrt(3).

Also provides the legacy floating-point diagnostic for comparison against the archived r4 packet.
"""
import cmath
import math
from collections import Counter
from fractions import Fraction
from itertools import product

from . import genus as GN
from . import lattice as L


def frac_mod(x, m):
    x = Fraction(x)
    return (x.numerator * pow(x.denominator, -1, m)) % m


def cyc_reduce_hist(cnt, k):
    """Reduce sum_{r=0}^{3^k-1} cnt[r] zeta_{3^k}^r modulo Phi_{3^k}(t) = 1 + t^M + t^{2M}."""
    m = 3**k
    big_m = 3 ** (k - 1)
    assert len(cnt) == m
    out = {}
    for j in range(big_m):
        c2 = cnt[j + 2 * big_m]
        v0 = cnt[j] - c2
        v1 = cnt[j + big_m] - c2
        if v0:
            out[j] = v0
        if v1:
            out[j + big_m] = v1
    return out


def cyc_mul(a, b, k):
    """Exact multiplication of sparse elements in Z[zeta_{3^k}] / (1 + t^M + t^{2M})."""
    m = 3**k
    big_m = 3 ** (k - 1)
    two_m = 2 * big_m
    acc = {}
    for i, ai in a.items():
        for j, bj in b.items():
            r = (i + j) % m
            prod = ai * bj
            if r < two_m:
                acc[r] = acc.get(r, 0) + prod
            else:
                q = r - two_m
                acc[q] = acc.get(q, 0) - prod
                acc[q + big_m] = acc.get(q + big_m, 0) - prod
    return {r: v for r, v in acc.items() if v}


def qomega_mul(x, y):
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def qomega_to_complex(x):
    a, b = x
    return complex(float(a) - 0.5 * float(b), 0.5 * math.sqrt(3.0) * float(b))


def qomega_to_cyc_scaled(x, k, scale):
    a = x[0] * scale
    b = x[1] * scale
    assert a.denominator == 1 and b.denominator == 1
    big_m = 3 ** (k - 1)
    out = {}
    if a.numerator:
        out[0] = int(a.numerator)
    if b.numerator:
        out[big_m] = int(b.numerator)
    return out


def qomega_str(x):
    return f"({x[0]}) + ({x[1]})*w"


def gauss_formula_exact(diag_half, k, eps_sign=1):
    """Exact normalized Gauss sum S_{3^k} in Q(omega) for diagonal Z_3-form sum a_i x_i^2."""
    val = (Fraction(1), Fraction(0))
    for a in diag_half:
        e = GN.vp(a, 3)
        h = max(k - e, 0)
        if h % 2 == 0:
            fac = (Fraction(1, 3 ** (h // 2)), Fraction(0))
        else:
            s = eps_sign * GN.legendre(GN.unit_mod_p(a, 3), 3)
            den = 3 ** ((h + 1) // 2)
            fac = (Fraction(s, den), Fraction(2 * s, den))
        val = qomega_mul(val, fac)
    return val


def gauss_1d_exact_cyc(coeff_mod_m, k):
    m = 3**k
    c = coeff_mod_m % m
    cnt = [0] * m
    for y in range(m):
        cnt[(c * y * y) % m] += 1
    return cyc_reduce_hist(cnt, k)


def gauss_4d_brute_exact_cyc(g, k):
    """Unfactored exact 4-variable residue count over (Z/3^k)^4 in Z[zeta_{3^k}]."""
    m = 3**k
    h00, h11, h22, h33 = g[0][0] // 2, g[1][1] // 2, g[2][2] // 2, g[3][3] // 2
    h01, h02, h03 = g[0][1], g[0][2], g[0][3]
    h12, h13, h23 = g[1][2], g[1][3], g[2][3]
    cnt = [0] * m
    d2 = (2 * h33) % m
    rng = range(m)
    for x0 in rng:
        f0 = (h00 * x0 * x0) % m
        l01, l02, l03 = h01 * x0, h02 * x0, h03 * x0
        for x1 in rng:
            f1 = (f0 + (h11 * x1 + l01) * x1) % m
            l12 = l02 + h12 * x1
            l13 = l03 + h13 * x1
            for x2 in rng:
                f = (f1 + (h22 * x2 + l12) * x2) % m
                df = (l13 + h23 * x2 + h33) % m
                for _ in rng:
                    cnt[f] += 1
                    f += df
                    if f >= m:
                        f -= m
                    df += d2
                    if df >= m:
                        df -= m
    return cyc_reduce_hist(cnt, k), sum(cnt)


def gauss_certified_local_cyc(g, u_rat, diag_rat, k):
    """Verify U_mod in GL_4(Z/3^k) diagonalizes f(x) = x^T G x / 2 mod 3^k,
    then evaluate the exact 1D product in Z[zeta_{3^k}]."""
    m = 3**k
    u_mod = [[frac_mod(x, m) for x in row] for row in u_rat]
    det_u_mod3 = L.det(u_mod) % 3
    assert det_u_mod3 != 0
    d_mod = [frac_mod(d / 2, m) for d in diag_rat]
    m_mat = L.congr(u_mod, g)
    for i in range(4):
        assert m_mat[i][i] % 2 == 0
        assert (m_mat[i][i] // 2) % m == d_mod[i]
        for j in range(4):
            if i != j:
                assert m_mat[i][j] % m == 0
    prod_cyc = {0: 1}
    for dm in d_mod:
        prod_cyc = cyc_mul(prod_cyc, gauss_1d_exact_cyc(dm, k), k)
    return prod_cyc, u_mod, d_mod, det_u_mod3


def universe_distinct_exact(vdet, det_val):
    """Enumerate all admissible rank-4 Z_3-Jordan data for det_val and verify
    pairwise distinctness of exact Q(omega) Gauss-sum sequences."""
    target_unit = GN.legendre(GN.unit_mod_p(Fraction(det_val, 16), 3), 3)
    seqs = {}
    records = []
    for es in product(range(vdet + 1), repeat=4):
        if list(es) != sorted(es) or sum(es) != vdet:
            continue
        blocks = sorted(set(es))
        for signs in product((1, -1), repeat=len(blocks)):
            prod_s = 1
            for s in signs:
                prod_s *= s
            if prod_s != target_unit:
                continue
            diag = []
            for e, s in zip(blocks, signs):
                n = es.count(e)
                diag += [Fraction(3**e)] * (n - 1) + [Fraction(3**e * (1 if s == 1 else 2))]
            seq = tuple(gauss_formula_exact(diag, k) for k in range(1, vdet + 2))
            seqs.setdefault(seq, []).append((es, signs))
            records.append((es, signs, seq))
    sizes = Counter(len(v) for v in seqs.values())
    assert set(sizes) == {1}
    min_k = next(
        k_cut
        for k_cut in range(1, vdet + 2)
        if len({seq[:k_cut] for _, _, seq in records}) == len(records)
    )
    return len(records), min_k


def legacy_gauss_brute_float(g, m):
    n = len(g)
    h = [[g[i][j] // (2 if i == j else 1) for j in range(n)] for i in range(n)]
    tab = [cmath.exp(2j * cmath.pi * r / m) for r in range(m)]
    cnt = [0] * m
    for x in product(range(m), repeat=n):
        f = 0
        for i in range(n):
            xi = x[i]
            if xi:
                f += xi * sum(h[i][j] * x[j] for j in range(i, n))
        cnt[f % m] += 1
    return sum(c * t for c, t in zip(cnt, tab)) / (m**n)


def legacy_gauss_formula_float(diag_half, p, k):
    eps = 1 if p % 4 == 1 else 1j
    out = 1
    for a in diag_half:
        e = GN.vp(a, p)
        h = max(k - e, 0)
        if h % 2:
            out *= p ** (-h / 2) * eps * GN.legendre(GN.unit_mod_p(a, p), p)
        else:
            out *= p ** (-h / 2)
    return out
