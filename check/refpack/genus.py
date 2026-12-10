"""3-adic Jordan diagonalization, Conway-Sloane mass formula, and 5-neighbour tree check.

Conway-Sloane mass formula (Proc. R. Soc. Lond. A 419 (1988), 259-286), specialized to
rank n = 4, even integral lattices of odd square determinant d:
  mass  = std * prod_{p | 2d} (m_p / std_p),
  std   = (1/36) * prod_{p | d} (1 - p^{-2}),
  std_p = 1 / (2 * (1 - p^{-2}))    [since chi_D(p) = 0 for p | d],
  m_2 / std_2 = 1/16,
  m_p   = prod_q M(species(f_q)) * prod_{q < q'} (q'/q)^{n_q n_{q'} / 2}.
"""
from fractions import Fraction
from itertools import product

from . import lattice as L


def vp(x, p):
    x = Fraction(x)
    if x == 0:
        raise ValueError("vp(0) is undefined")
    a, b, v = x.numerator, x.denominator, 0
    while a % p == 0:
        a //= p
        v += 1
    while b % p == 0:
        b //= p
        v -= 1
    return v


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def unit_mod_p(x, p):
    x = Fraction(x) / Fraction(p) ** vp(x, p)
    return (x.numerator * pow(x.denominator, -1, p)) % p


def jordan_with_transform(g, p):
    """Diagonalize symmetric matrix g over Z_p (p odd).

    Returns (symbol_dict, diag_list, U) where U has entries in Z_(p),
    det(U) is a p-adic unit, and U^T g U = diag(diag_list) exactly over Q.
    """
    n = len(g)
    a = [[Fraction(x) for x in r] for r in g]
    u = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    idx = list(range(n))
    diag_map = {}

    while idx:
        v, i, j = min(((vp(a[r][c], p) if a[r][c] else 10**9, r, c) for r in idx for c in idx))
        k = next((r for r in idx if a[r][r] and vp(a[r][r], p) == v), None)
        if k is None:
            s = 1 if (a[i][i] + 2 * a[i][j] + a[j][j] and vp(a[i][i] + 2 * a[i][j] + a[j][j], p) == v) else -1
            for r in range(n):
                u[r][i] += s * u[r][j]
            for c in range(n):
                a[i][c] += s * a[j][c]
            for r in range(n):
                a[r][i] += s * a[r][j]
            k = i
        piv = a[k][k]
        for r in idx:
            if r != k and a[r][k]:
                f = a[r][k] / piv
                assert vp(f, p) >= 0
                for t in range(n):
                    u[t][r] -= f * u[t][k]
                for c in range(n):
                    a[r][c] -= f * a[k][c]
                for c in range(n):
                    a[c][r] -= f * a[c][k]
        diag_map[k] = piv
        idx.remove(k)

    diag = [diag_map[i] for i in range(n)]
    gf = [[Fraction(x) for x in row] for row in g]
    utg = [[sum(u[t][i] * gf[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
    utgu = [[sum(utg[i][t] * u[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(n):
            assert utgu[i][j] == (diag[i] if i == j else 0)

    out = {}
    for d in diag:
        e = vp(d, p)
        out.setdefault(e, [0, 1])
        out[e][0] += 1
        out[e][1] *= legendre(unit_mod_p(d, p), p)
    return {e: out[e] for e in sorted(out)}, diag, u


def jordan(g, p):
    sym, diag, _ = jordan_with_transform(g, p)
    return sym, diag


def _M(species, p):
    p = Fraction(p)
    if species == 0:
        return Fraction(1)
    n = abs(species)
    den = Fraction(2)
    if n % 2:
        for k in range(1, (n - 1) // 2 + 1):
            den *= 1 - p ** (-2 * k)
    else:
        t = n // 2
        for k in range(1, t):
            den *= 1 - p ** (-2 * k)
        den *= 1 - (1 if species > 0 else -1) * p ** (-t)
    return 1 / den


def prime_factors(n):
    out, q = [], 2
    while q * q <= n:
        if n % q == 0:
            out.append(q)
            while n % q == 0:
                n //= q
        q += 1
    if n > 1:
        out.append(n)
    return out


def mass(g):
    d = L.det(g)
    r = int(round(d**0.5))
    assert len(g) == 4 and L.is_even(g) and d % 2 == 1 and r * r == d
    total = Fraction(1, 16)
    symbols = {}
    for p in prime_factors(d):
        sym, _ = jordan(g, p)
        symbols[p] = sym
        m = Fraction(1)
        for _, (n, eps) in sym.items():
            m *= _M(n if n % 2 else (n if eps * legendre((-1) ** (n // 2), p) == 1 else -n), p)
        es = list(sym.items())
        ct = sum(
            (es[b][0] - es[a][0]) * es[a][1][0] * es[b][1][0]
            for a in range(len(es))
            for b in range(a + 1, len(es))
        )
        assert ct % 2 == 0
        std_p = 1 / (2 * (1 - Fraction(p) ** -2))
        total *= m / std_p * Fraction(p) ** (ct // 2)
    std = Fraction(1, 36)
    for p in prime_factors(d):
        std *= 1 - Fraction(p) ** -2
    return std * total, symbols


def check_tree(census):
    cl = census["classes"]
    d0 = L.det(cl[0]["g"])
    for k, c in enumerate(cl):
        s = c["source"]
        if "seed" in s:
            continue
        p, par, n = s["p"], cl[s["parent"]]["g"], s["numerator"]
        assert p % 2 and d0 % p and par is not c["g"]
        assert L.congr(n, par) == [[p * p * x for x in r] for r in c["g"]], k
        assert abs(L.det(n)) == p**4, k
        assert s["parent"] < k or "seed" in cl[s["parent"]]["source"]
    return True


def isotropic_lines_mod_p(g, p):
    gm = [[x % p for x in row] for row in g]
    out = []
    for j in range(4):
        for rest in product(range(p), repeat=3 - j):
            v = (0,) * j + (1,) + rest
            s = 0
            for a in range(4):
                va = v[a]
                if va:
                    s += va * sum(gm[a][b] * v[b] for b in range(4))
            if s % p == 0:
                out.append(v)
    return out


def kneser_neighbour(g, v, p):
    """Exact pure-stdlib Kneser p-neighbour along isotropic line v (p odd, p nmid det g)."""
    w = [sum(g[i][j] * v[j] for j in range(4)) for i in range(4)]
    wp = [x % p for x in w]
    j = next(i for i in range(4) if wp[i] != 0)
    inv_wj = pow(wp[j], -1, p)
    k_cols = [[p if i == j else 0 for i in range(4)]]
    for i in range(4):
        if i != j:
            col = [0, 0, 0, 0]
            col[i] = 1
            col[j] = (-wp[i] * inv_wj) % p
            k_cols.append(col)
    q2v = sum(v[i] * w[i] for i in range(4))
    assert q2v % (2 * p) == 0
    c = (-(q2v // (2 * p)) * inv_wj) % p
    vp_vec = list(v)
    vp_vec[j] += p * c
    assert L.inner(g, vp_vec, vp_vec) % (2 * p * p) == 0
    a_mat = L.hnf_cols([[p * x for x in col] for col in k_cols] + [vp_vec], 4)
    assert abs(L.det(a_mat)) == p**4
    raw = L.congr(a_mat, g)
    p2 = p * p
    gp = [[x // p2 for x in row] for row in raw]
    assert all(raw[r][s] % p2 == 0 for r in range(4) for s in range(4))
    assert L.is_even(gp) and L.det(gp) == L.det(g)
    h_red, u_lll = L.lll(gp)
    num = L.matmul(a_mat, u_lll)
    assert L.congr(num, g) == [[p2 * x for x in row] for row in h_red]
    assert abs(L.det(num)) == p**4
    return h_red, num
