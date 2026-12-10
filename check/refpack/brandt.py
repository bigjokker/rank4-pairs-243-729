"""Connecting-ideal lattices, degree-two Brandt operator, and exact linear certificates."""
from collections import Counter
from fractions import Fraction
from math import lcm

from . import lattice as L
from . import quaternion as Q

THETA_KEY = 30


def classify(order):
    reps, stabs, ncos, nunits = Q.canonical_class_set(order)
    h = len(reps)
    classes, buckets, slot = [], {}, {}
    conj_checked = 0
    for i in range(h):
        for j in range(i + 1):
            rows = order.connecting(reps[i], reps[j])
            back = order.connecting(reps[j], reps[i])
            assert L.hnf_rows([Q.conj(r) for r in rows], 4) == back
            conj_checked += 1
            g = Q.gram_of_rows(rows)
            assert L.content(g) == 1 and L.is_even(g)
            gr, _ = L.lll(g)
            th = tuple(L.theta(gr, THETA_KEY, reduced=True))
            key = (L.det(gr), th)
            found = None
            for c in buckets.get(key, []):
                if L.maps(classes[c]["g"], gr, first_only=True):
                    found = c
                    break
            if found is None:
                found = len(classes)
                classes.append(dict(g=gr, theta=th))
                buckets.setdefault(key, []).append(found)
            slot[(i, j)] = slot[(j, i)] = found
    w = [classes[slot[(k, k)]]["theta"][1] for k in range(h)]
    assert w == stabs, (w, stabs)
    return dict(
        reps=reps,
        stabs=stabs,
        cosets=ncos,
        units_mod=nunits,
        h=h,
        classes=classes,
        slot=slot,
        w=w,
        conj_checked=conj_checked,
    )


def hecke(data, ell):
    h, slot, cl, w = data["h"], data["slot"], data["classes"], data["w"]
    assert ell <= THETA_KEY
    t = [[Fraction(cl[slot[(i, k)]]["theta"][ell], w[k]) for k in range(h)] for i in range(h)]
    assert all(sum(r) == ell + 1 for r in t)
    assert all(t[i][k] * w[k] == t[k][i] * w[i] for i in range(h) for k in range(h))
    return t


def relation(data, t, i, j):
    h, slot = data["h"], data["slot"]
    d = Counter()
    for k in range(h):
        d[slot[(k, j)]] += t[i][k]
        d[slot[(i, k)]] -= t[j][k]
    return {c: v for c, v in d.items() if v}


def evaluate_combination(data, t, coeffs):
    acc = Counter()
    for key, c in coeffs.items():
        i, j = map(int, key.split("/"))
        for cls, v in relation(data, t, i, j).items():
            acc[cls] += c * v
    return {cls: v for cls, v in acc.items() if v}


def _solve_mod_p(vectors, target, p):
    basis = []
    for key, v in vectors:
        vec = {c: (x.numerator * pow(x.denominator, -1, p)) % p for c, x in v.items()}
        combo = {key: 1}
        for piv, bv, bc in basis:
            f = vec.get(piv, 0)
            if f:
                for c, x in bv.items():
                    vec[c] = (vec.get(c, 0) - f * x) % p
                for c, x in bc.items():
                    combo[c] = (combo.get(c, 0) - f * x) % p
                vec = {c: x for c, x in vec.items() if x}
        if vec:
            piv = min(vec)
            inv = pow(vec[piv], -1, p)
            basis.append(
                (piv, {c: x * inv % p for c, x in vec.items()}, {c: x * inv % p for c, x in combo.items()})
            )
    tv = {c: x % p for c, x in target.items()}
    tc = {}
    for piv, bv, bc in basis:
        f = tv.get(piv, 0)
        if f:
            for c, x in bv.items():
                tv[c] = (tv.get(c, 0) - f * x) % p
            for c, x in bc.items():
                tc[c] = (tc.get(c, 0) + f * x) % p
            tv = {c: x for c, x in tv.items() if x}
    return len(basis), (sorted(c for c, x in tc.items() if x) if not tv else None)


def _solve_exact(columns, target):
    rows = sorted(set(target) | {r for col in columns for r in col})
    n = len(columns)
    a = [[Fraction(col.get(r, 0)) for col in columns] + [Fraction(target.get(r, 0))] for r in rows]
    piv_cols, r0 = [], 0
    for c in range(n):
        p = next((r for r in range(r0, len(a)) if a[r][c] != 0), None)
        if p is None:
            continue
        a[r0], a[p] = a[p], a[r0]
        inv = 1 / a[r0][c]
        a[r0] = [x * inv for x in a[r0]]
        for r in range(len(a)):
            if r != r0 and a[r][c]:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[r0])]
        piv_cols.append(c)
        r0 += 1
    if any(a[r][n] for r in range(r0, len(a))):
        return None
    sol = [Fraction(0)] * n
    for r, c in enumerate(piv_cols):
        sol[c] = a[r][n]
    return sol


def certificate(data, t, a, b, primes=(2147483647, 1000000007)):
    """Find integers c_hub and K > 0 with sum c_hub D_2(hub) = K (e_a - e_b), verified exactly."""
    h = data["h"]
    hubs = [(i, j) for i in range(h) for j in range(i + 1, h)]
    vecs = [(hub, relation(data, t, *hub)) for hub in hubs]
    target = {a: Fraction(1), b: Fraction(-1)}
    ranks, support = [], None
    for p in primes:
        rk, sup = _solve_mod_p(vecs, target, p)
        ranks.append(rk)
        if sup is not None and support is None:
            support = sup
    assert support is not None
    cols = [dict(vecs[hubs.index(hb)][1]) for hb in support]
    sol = _solve_exact(cols, target)
    assert sol is not None
    k = lcm(*(x.denominator for x in sol))
    coeff = {hb: int(x * k) for hb, x in zip(support, sol) if x}
    coeffs_str = {f"{hb[0]}/{hb[1]}": c for hb, c in sorted(coeff.items())}
    assert evaluate_combination(data, t, coeffs_str) == {a: k, b: -k}
    return dict(
        multiplier=k,
        hubs=len(coeff),
        coefficients=coeffs_str,
        rank_mod_p=ranks,
        total_hubs=len(hubs),
    )
