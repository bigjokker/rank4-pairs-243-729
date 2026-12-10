"""Covering spectra of flat tori R^n / Z^n with metric Gram G.

Follows de Smit, Gornet and Sutton, J. Differential Geom. 86 (2010), Example 4.7 (p. 515)
and Example 8.1 (pp. 531-532):
  CovSpec(T) = (1/2) Jump(Fil),  Fil_delta = <l : |l| < delta>,  |l|^2 = l^T G l.
"""
from fractions import Fraction

from . import lattice as L


def jumps(g):
    """Return list of (squared_jump_length, rank_after, index_in_full_lattice_or_None)."""
    gr, _ = L.lll(g)
    top = max(gr[i][i] for i in range(len(gr)))
    sv = L.vectors(gr, top)
    n = len(g)
    cur = ()
    out = []
    for norm in sorted(sv):
        new = L.hnf_rows(list(cur) + sv[norm], n)
        if new != cur:
            rank = len(new)
            index = abs(L.det([list(r) for r in new])) if rank == n else None
            out.append((norm, rank, index))
            cur = new
    assert len(cur) == n and abs(L.det([list(r) for r in cur])) == 1
    return out


# Published controls from de Smit, Gornet and Sutton (2010), Example 8.1 (p. 531).
CHARACTERS = [[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]]
H_GENS = [(0, 1, 1, 1), (1, 0, -1, 1)]
H2_GENS = [(1, 1, 1, 0), (1, 0, -1, 1)]
DGS_TABLE = [
    ((1, 4, 10, 13), [3, 5, 6, 7], [3, 5, 7]),
    ((2, 8, 14, 20), [5, 9, 10, 13], [5, 9, 12, 13]),
    ((1, 7, 13, 19), [4, 8, 10], [4, 8, 10]),
]


def dgs_controls():
    rows = []
    for w, exp_t, exp_t2 in DGS_TABLE:
        g3 = [
            [sum(w[k] * CHARACTERS[k][a] * CHARACTERS[k][b] for k in range(4)) for b in range(4)]
            for a in range(4)
        ]
        got = []
        for gens in (H_GENS, H2_GENS):
            basis = L.hnf_rows([tuple(3 * int(i == j) for j in range(4)) for i in range(4)] + gens, 4)
            b = L.transpose([list(r) for r in basis])
            gm = L.congr(b, g3)
            js = jumps(gm)
            got.append(([Fraction(n, 12) for n, _, _ in js], [rk for _, rk, _ in js]))
        ok = got[0][0] == exp_t and got[1][0] == exp_t2
        rows.append(
            dict(
                weights=list(w),
                covspec_squared=[[str(x) for x in got[0][0]], [str(x) for x in got[1][0]]],
                ranks_after=[got[0][1], got[1][1]],
                published=[exp_t, exp_t2],
                agree=ok,
                equal_sets=(got[0][0] == got[1][0]),
            )
        )
    return rows
