"""Exact-arithmetic verifier for the two isolated rank-four theta pairs at levels 243 and 729.

Usage:
    python -I -B check/verify.py [--out DIR] [--damaged]

Requirements: Python 3.9 or later, standard library only.
Sections:
  A  Literal pairs, modulo-9 Gassmann-Sunada orbit proof, Sturm corroboration,
     hand-verifiable short-vector rank witness, nonisometry, O(L) = {+-I},
     least relative index 3 (3 placements), and local isolation (rank 19 of 20).
  B  Second equality proof via quaternion orders in B_{3,oo}, connecting lattices,
     T_2, explicit GL_4(Z) matches, and exact degree-two Brandt certificates.
  C  Genus census (65 and 81 classes), 5-neighbour tree, recomputed |O(L)|,
     Conway-Sloane mass formula, and Sturm-bound uniqueness of the pair.
  D  Exact cyclotomic (Z[zeta_{3^k}]) and Q(omega) Gauss sums for k = 1..7,
     unfactored 4D counts for k = 1..3, exact 98/155 universe separation,
     normalization controls, legacy float comparison, and four wrong-sign controls.
  E  Covering spectra of the four flat tori and published Example 8.1 controls of
     de Smit, Gornet and Sutton (2010).
  F  Hull-free enumeration of all relative-index-3 isospectral neighbours (2 + 3 = 5).
  G  Comparison with de Smit-Gornet-Sutton Example 8.1 / Remark 8.2, non-order check
     (r(1) = 0), and Luo-Zhou Table 3 counts at level (3^5, 1).
"""
import argparse
import hashlib
import json
import platform
import re
import sys
import time
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
EXPECTED_PATH = HERE / "expected" / "RESULTS_DIGEST.json"
MANIFEST_PATH = HERE / "MANIFEST_SHA256.txt"

REQUIRED_FILES = {
    "verify.py",
    "regenerate_data.py",
    "refpack/__init__.py",
    "refpack/lattice.py",
    "refpack/quaternion.py",
    "refpack/brandt.py",
    "refpack/genus.py",
    "refpack/exact_gauss.py",
    "refpack/covering.py",
    "data/TWO_PAIRS.json",
    "data/GENUS_CENSUS.json",
    "data/BRANDT_CERTIFICATES.json",
}

RESULTS = {}
LOG = []


def check_manifest():
    """Verify SHA-256 of every required file under check/ before importing math modules."""
    try:
        lines = MANIFEST_PATH.read_text(encoding="ascii").splitlines()
        entries = {}
        for lineno, line in enumerate(lines, 1):
            m = re.fullmatch(r"([0-9a-f]{64})  (.+)", line)
            if not m:
                raise ValueError(f"invalid checksum line {lineno}")
            digest, name = m.groups()
            if name in entries:
                raise ValueError(f"duplicate checksum entry for {name}")
            entries[name] = digest
        if set(entries) != REQUIRED_FILES:
            raise ValueError(
                f"manifest mismatch: missing={sorted(REQUIRED_FILES - set(entries))}, "
                f"unexpected={sorted(set(entries) - REQUIRED_FILES)}"
            )
        for name, expected in sorted(entries.items()):
            got = hashlib.sha256((HERE / name).read_bytes()).hexdigest()
            if got != expected:
                raise ValueError(f"checksum mismatch for {name}")
    except (OSError, ValueError) as exc:
        raise SystemExit(f"FAIL manifest integrity: {exc}")
    print(f"Manifest integrity verified for all {len(entries)} required check files.", flush=True)
    for name in sorted(n for n in entries if n.startswith("data/")):
        check(True, f"data file {name} matches MANIFEST_SHA256.txt")


def check(cond, label):
    if not cond:
        print("FAIL", label, flush=True)
        raise SystemExit("check failed: " + label)
    LOG.append(label)
    print("ok  ", label, flush=True)


def load(name):
    return json.loads((DATA / name).read_bytes())


def sturm(level):
    return level * 4 // 3 // 6


# --------------------------------------------------------------------------- A
def section_a(damaged=False):
    out = []
    pairs = load("TWO_PAIRS.json")
    if damaged:
        # Deliberately corrupt A_0[0][0] from 10 to 12 in memory to test detection
        pairs[0]["grams"][0][0][0] += 2
        print("DAMAGED CONTROL: mutated level-243 first member G[0][0] by +2 in memory.", flush=True)

    witness_spec = {
        243: ([10, 16, 18], [2, 3]),
        729: ([24, 28, 34], [3, 2]),
    }

    for r in pairs:
        lev = r["level"]
        tag = f"level {lev}"
        A, (G0, G1) = r["ambient"], r["grams"]
        rec = dict(level=lev, grams=[G0, G1])
        for G in (G0, G1):
            check(
                L.is_positive_definite(G) and L.is_even(G) and L.content(G) == 1,
                tag + ": member Gram positive definite, even, primitive",
            )
            check(
                L.det(G) == r["det"] and L.level(G) == lev,
                tag + f": determinant {r['det']}, level {lev}",
            )
        check(int(round(r["det"] ** 0.5)) ** 2 == r["det"], tag + ": square determinant, trivial character")

        # Orbit-balance proof mod 9
        gens = r["generators"]
        check(
            all(L.congr(g, A) == A and abs(L.det(g)) == 1 for g in gens),
            tag + ": point-group generators are integral isometries of ambient Gram",
        )
        group = {tuple(map(tuple, L.identity(4)))}
        frontier = list(group)
        while frontier:
            new = []
            for x in frontier:
                for g in gens:
                    y = tuple(map(tuple, L.matmul(g, [list(t) for t in x])))
                    if y not in group:
                        group.add(y)
                        new.append(y)
            frontier = new
        rec["group_order"] = len(group)

        residues = []
        for b, G in zip(r["bases"], (G0, G1)):
            check(L.congr(b, A) == G, tag + ": member basis B satisfies B^T A B = native Gram")
            check(
                abs(L.det(b)) == 81
                and all(x.denominator == 1 for row in L.inverse(b) for x in [9 * y for y in row]),
                tag + ": member has index 81 in ambient and contains 9 * ambient",
            )
            res = {tuple(c % 9 for c in L.apply(b, v)) for v in product(range(9), repeat=4)}
            check(len(res) == 81, tag + ": residue subgroup has order 81")
            residues.append(res)

        inter = residues[0] & residues[1]
        check(len(inter) == 27, tag + ": residue subgroups meet in 27 elements (relative index 3)")
        types = []
        for res in residues:
            elt_orders = Counter(9 if any(x % 3 for x in v) else (3 if any(v) else 1) for v in res)
            types.append(dict(sorted(elt_orders.items())))
        check(
            types[0] == types[1] == {1: 1, 3: 8, 9: 72},
            tag + ": both residue subgroups are free of rank 2 over Z/9 (type (9,9))",
        )

        remaining = set(product(range(9), repeat=4))
        orbits = met = 0
        while remaining:
            v = remaining.pop()
            orb = {v}
            queue = [v]
            for x in queue:
                for g in gens:
                    y = tuple(t % 9 for t in L.apply(g, x))
                    if y not in orb:
                        orb.add(y)
                        queue.append(y)
            remaining -= orb
            a_cnt, b_cnt = len(orb & residues[0]), len(orb & residues[1])
            if a_cnt != b_cnt:
                check(False, tag + f": unbalanced orbit containing {sorted(orb)[0]}")
            orbits += 1
            met += bool(a_cnt)
        check(
            orbits > 0,
            tag + f": all {orbits} orbits of Gamma (order {len(group)}) on (Z/9)^4 meet both members equally",
        )
        rec.update(orbits=orbits, orbits_meeting_members=met, residue_types=types)

        # Theta corroboration through 2 * Sturm
        g0r, _ = L.lll(G0)
        g1r, _ = L.lll(G1)
        sb = sturm(lev)
        t0, t1 = L.theta(g0r, 2 * sb, True), L.theta(g1r, 2 * sb, True)
        check(
            t0 == t1,
            tag + f": theta coefficients agree through half-norm {2 * sb} (twice Sturm bound {sb})",
        )
        rec["theta_prefix"] = t0[:41]

        # Hand-verifiable short-vector rank witness for nonisometry
        wnorms, exp_ranks = witness_spec[lev]
        w_ranks = []
        for G in (G0, G1):
            sv_w = L.vectors(G, max(wnorms))
            assert all(len(sv_w.get(wn, [])) == 2 for wn in wnorms)
            vecs = [sv_w[wn][0] for wn in wnorms]
            w_ranks.append(L.rank_over_q(vecs))
        check(
            w_ranks == exp_ranks and w_ranks[0] != w_ranks[1],
            tag + f": short-vector rank witness at squared lengths {wnorms} gives ranks {w_ranks} (nonisometric)",
        )
        rec["short_vector_witness"] = {"squared_lengths": wnorms, "ranks": w_ranks}

        # Complete nonisometry, Aut, least relative index, 3 placements
        check(not L.maps(g0r, g1r, first_only=True), tag + ": members are not isometric (complete search)")
        auts = [L.aut_order(G0), L.aut_order(G1)]
        check(auts == [2, 2], tag + ": both full orthogonal groups are {+I, -I}")
        check(
            not L.maps(G0, G1, 4) and not L.maps(G1, G0, 4),
            tag + ": no integral N with N^T G0 N = 4 G1 or reverse (no relative index 2)",
        )
        m3 = L.maps(G0, G1, 9)
        rank1 = [n for n in m3 if L.rank_mod(n, 3) == 1]
        canon = sorted(
            {
                tuple(
                    map(
                        tuple,
                        n if next(x for row in n for x in row if x) > 0 else [[-x for x in row] for row in n],
                    )
                )
                for n in rank1
            }
        )
        check(
            len(rank1) == 6 and len(canon) == 3,
            tag + ": exactly 3 relative-index-3 placements up to O(G0) x O(G1) (6 signed maps)",
        )
        check(
            tuple(map(tuple, r["ambient_placement_numerator"])) in {tuple(map(tuple, n)) for n in rank1},
            tag + ": recorded ambient placement numerator is one of the 6 signed maps",
        )
        back = [n for n in L.maps(G1, G0, 9) if L.rank_mod(n, 3) == 1]
        check(len(back) == 6, tag + ": 6 signed relative-index-3 placements in reverse direction")
        rec.update(aut=auts, placements=[[list(x) for x in n] for n in canon], other_index9_maps=len(m3) - len(rank1))

        # Local isolation with independent real metrics
        coords = [(i, j) for i in range(4) for j in range(i, 4)]
        piv, last, n = {}, None, 0
        sv0, sv1 = L.vectors(G0, 4 * sb), L.vectors(G1, 4 * sb)
        while len(piv) < 19 and n < 2 * sb:
            n += 1
            row = [
                Fraction(sum(v[i] * v[j] for v in sv0.get(2 * n, [])) * (1 if i == j else 2)) for i, j in coords
            ] + [
                Fraction(-sum(v[i] * v[j] for v in sv1.get(2 * n, [])) * (1 if i == j else 2)) for i, j in coords
            ]
            scale = [G0[i][j] for i, j in coords] + [G1[i][j] for i, j in coords]
            assert sum(a * b for a, b in zip(row, scale)) == 0
            for k in sorted(piv):
                if row[k]:
                    f = row[k]
                    row = [a - f * b for a, b in zip(row, piv[k])]
            nz = next((k for k in range(20) if row[k]), None)
            if nz is not None:
                piv[nz] = [a / row[nz] for a in row]
                last = n
        check(
            len(piv) == 19,
            tag + f": joint first-moment rank 19 of 20 reached at half-norm {last}; kernel is common scaling",
        )
        rec.update(moment_rank=len(piv), moment_rank_half_norm=last, sturm=sb)
        out.append(rec)
    RESULTS["A_pairs"] = out


# --------------------------------------------------------------------------- B
def section_b():
    certs_by_lev = {x["level"]: x for x in load("BRANDT_CERTIFICATES.json")}
    pairs_by_lev = {r["level"]: r for r in load("TWO_PAIRS.json")}
    out = []
    for order, lev, exp in (
        (Q.order243(), 243, (14, 65, Fraction(27, 4), 10)),
        (Q.order729(), 729, (54, 153, Fraction(27), 6)),
    ):
        tag = f"Brandt {lev}"
        check(
            Q.TRACE_GRAM == [[2, 1, 0, 0], [1, 2, 0, 0], [0, 0, 2, 1], [0, 0, 1, 2]] and len(Q.GLOBAL_UNITS) == 12,
            tag + ": O = Z[w] + Z[w] i has trace Gram A2+A2 (det 9) and 12 units",
        )
        t = time.time()
        d = BR.classify(order)
        mass = sum(Fraction(1, s) for s in d["w"])
        check(
            len(d["reps"]) == exp[0] and mass == exp[2] and Fraction(d["cosets"], 12) == mass,
            tag + f": {order.name} has {exp[0]} ideal classes; sum 1/w = {mass} = {d['cosets']}/12",
        )
        check(
            len(d["classes"]) == exp[1],
            tag + f": {exp[1]} connecting-lattice isometry classes across {d['conj_checked']} slots (L_ji = conj L_ij)",
        )
        t2 = BR.hecke(d, 2)
        check(
            all(sum(row) == 3 for row in t2)
            and all(t2[i][k] * d["w"][k] == t2[k][i] * d["w"][i] for i in range(d["h"]) for k in range(d["h"])),
            tag + ": T_2 has row sums 3 and exact unit-weighted symmetry",
        )

        # Verify explicit GL_4(Z) maps in BRANDT_CERTIFICATES.json onto the literal pair Grams
        rec_cert = certs_by_lev[lev]
        matched_classes = []
        for pm, g_lit in zip(rec_cert["pair_matches"], pairs_by_lev[lev]["grams"]):
            cls_idx = pm["canonical_class"]
            u_map = pm["U_canon_to_literal"]
            ok_map = abs(L.det(u_map)) == 1 and L.congr(u_map, d["classes"][cls_idx]["g"]) == g_lit
            check(ok_map, tag + f": explicit U in GL_4(Z) maps canonical class {cls_idx} onto literal member {pm['member']}")
            matched_classes.append(cls_idx)
        c0, c1 = matched_classes
        check(c0 != c1, tag + f": literal members map to distinct connecting-lattice classes {matched_classes}")

        # Verify recorded canonical certificate directly on rebuilt T_2
        saved_cert = rec_cert["certificate"]
        val_saved = BR.evaluate_combination(d, t2, saved_cert["coefficients"])
        check(
            val_saved == {c0: saved_cert["multiplier"], c1: -saved_cert["multiplier"]},
            tag
            + f": recorded canonical {saved_cert['hubs']}-hub certificate equals "
            + f"{saved_cert['multiplier']}*(e_{c0} - e_{c1}) exactly",
        )

        # Re-derive certificate from scratch and confirm exact match
        fresh_cert = BR.certificate(d, t2, c0, c1)
        check(
            fresh_cert == saved_cert,
            tag + f": freshly solved certificate reproduces recorded canonical certificate (ranks mod p: {fresh_cert['rank_mod_p']})",
        )

        diag_classes = sorted({d["slot"][(k, k)] for k in range(d["h"])})
        check(
            len(diag_classes) == exp[3],
            tag + f": {len(diag_classes)} isometry classes of left-order norm forms",
        )

        out.append(
            dict(
                level=lev,
                order=order.name,
                classes=len(d["reps"]),
                stabilizers=d["w"],
                mass=str(mass),
                local_cosets=d["cosets"],
                product_classes=len(d["classes"]),
                left_order_classes=len(diag_classes),
                pair_classes=matched_classes,
                certificate=fresh_cert,
                seconds=round(time.time() - t, 2),
            )
        )
    RESULTS["B_brandt"] = out


# --------------------------------------------------------------------------- C
def section_c():
    out = []
    a2a2 = [[2, -1, 0, 0], [-1, 2, 0, 0], [0, 0, 2, -1], [0, 0, -1, 2]]
    check(
        GN.mass(a2a2)[0] == Fraction(1, L.aut_order(a2a2)) == Fraction(1, 288),
        "mass formula control: A2+A2 (one class) has mass 1/288 = 1/|O(A2+A2)|",
    )
    pairs_by_lev = {r["level"]: r for r in load("TWO_PAIRS.json")}
    for c in load("GENUS_CENSUS.json"):
        lev = c["level"]
        tag = f"genus {lev}"
        cl = c["classes"]
        check(
            cl[0]["g"] == pairs_by_lev[lev]["grams"][0] and cl[1]["g"] == pairs_by_lev[lev]["grams"][1],
            tag + ": census seeds 0 and 1 are literally the two pair Gram matrices",
        )
        m0, sym0 = GN.mass(cl[0]["g"])
        m1, sym1 = GN.mass(cl[1]["g"])
        check(
            sym0 == sym1 and L.det(cl[0]["g"]) == L.det(cl[1]["g"]),
            tag + f": both seeds share 3-adic Jordan symbol {sym0[3]} and determinant (same genus)",
        )
        check(
            GN.check_tree(c),
            tag + ": every non-seed class is a verified integral 5-neighbour of an earlier class",
        )
        auts = [L.aut_order(x["g"]) for x in cl]
        check(auts == [x["aut"] for x in cl], tag + f": recomputed |O(L)| matches census for all {len(cl)} classes")
        total = sum(Fraction(1, a) for a in auts)
        check(
            total == m0 == Fraction(c["mass"]),
            tag + f": sum 1/|O(L)| over {len(cl)} classes = {total} = Conway-Sloane mass",
        )
        sb = sturm(lev)
        th = {}
        for k, x in enumerate(cl):
            gr, _ = L.lll(x["g"])
            th.setdefault(tuple(L.theta(gr, sb, True)), []).append(k)
        reps = [v for v in th.values() if len(v) > 1]
        check(reps == [[0, 1]], tag + f": through Sturm bound {sb} the only repeated theta series is [0, 1]")
        check(not L.isometric(cl[0]["g"], cl[1]["g"]), tag + ": classes 0 and 1 are nonisometric")
        out.append(
            dict(
                level=lev,
                classes=len(cl),
                mass=str(total),
                symbol_at_3={str(e): v for e, v in sym0[3].items()},
                sturm=sb,
                repeated=reps,
            )
        )
    RESULTS["C_genus"] = out


# --------------------------------------------------------------------------- D
def section_d():
    """Exact cyclotomic Z[zeta_{3^k}] and Q(omega) Gauss-sum checks + controls."""
    out = dict(normalization=[], levels=[], universe=[], legacy_diagnostic=[], wrong_sign_controls=[])

    # 1. Normalization controls
    norm_cases = [
        (
            "2*I_4",
            [[2, 0, 0, 0], [0, 2, 0, 0], [0, 0, 2, 0], [0, 0, 0, 2]],
            {1: (Fraction(1, 9), Fraction(0)), 2: (Fraction(1, 81), Fraction(0))},
        ),
        (
            "diag(2,2,2,4)",
            [[2, 0, 0, 0], [0, 2, 0, 0], [0, 0, 2, 0], [0, 0, 0, 4]],
            {1: (Fraction(-1, 9), Fraction(0)), 2: (Fraction(1, 81), Fraction(0))},
        ),
        (
            "diag(2,6,6,6)",
            [[2, 0, 0, 0], [0, 6, 0, 0], [0, 0, 6, 0], [0, 0, 0, 6]],
            {1: (Fraction(1, 3), Fraction(2, 3)), 2: (Fraction(-1, 27), Fraction(-2, 27))},
        ),
    ]
    for label, g_ctrl, expected_map in norm_cases:
        _, diag, u_rat = GN.jordan_with_transform(g_ctrl, 3)
        half = [d / 2 for d in diag]
        for k, exp_qo in expected_map.items():
            b_cyc, npts = EG.gauss_4d_brute_exact_cyc(g_ctrl, k)
            loc_cyc, _, _, _ = EG.gauss_certified_local_cyc(g_ctrl, u_rat, diag, k)
            f_qo = EG.gauss_formula_exact(half, k)
            f_cyc = EG.qomega_to_cyc_scaled(f_qo, k, 3 ** (4 * k))
            check(
                npts == 3 ** (4 * k) and f_qo == exp_qo and b_cyc == loc_cyc == f_cyc,
                f"Gauss normalization control {label} at k={k}: exact S = {EG.qomega_str(f_qo)}",
            )
            out["normalization"].append({"label": label, "k": k, "S": EG.qomega_str(f_qo)})

    # 2. Both levels, both members, k=1..7 exact local cyclotomic + k=1..3 unfactored 4D + legacy float check
    pairs = load("TWO_PAIRS.json")
    pairs_by_lev = {r["level"]: r for r in pairs}
    for r in pairs:
        lev = r["level"]
        lev_entry = {"level": lev, "members": []}
        max_err_lev = 0.0
        for side, g in enumerate(r["grams"]):
            sym, diag, u_rat = GN.jordan_with_transform(g, 3)
            half = [d / 2 for d in diag]
            seq_str = []
            for k in range(1, 8):
                f_qo = EG.gauss_formula_exact(half, k)
                f_cyc = EG.qomega_to_cyc_scaled(f_qo, k, 3 ** (4 * k))
                loc_cyc, _, _, _ = EG.gauss_certified_local_cyc(g, u_rat, diag, k)
                ok_k = loc_cyc == f_cyc
                if k <= 3:
                    b_cyc, npts = EG.gauss_4d_brute_exact_cyc(g, k)
                    ok_k = ok_k and (npts == 3 ** (4 * k)) and (b_cyc == loc_cyc)
                    # Legacy float comparison
                    b_flt = EG.legacy_gauss_brute_float(g, 3**k)
                    f_flt = EG.legacy_gauss_formula_float(half, 3, k)
                    ex_c = EG.qomega_to_complex(f_qo)
                    err = max(abs(b_flt - f_flt), abs(b_flt - ex_c), abs(f_flt - ex_c))
                    max_err_lev = max(max_err_lev, err)
                seq_str.append(EG.qomega_str(f_qo))
                check(
                    ok_k,
                    f"Gauss exact level {lev} member {side} k={k} (mod {3**k}): "
                    + ("4D brute = " if k <= 3 else "")
                    + f"certified 1D cyclotomic = formula {EG.qomega_str(f_qo)}",
                )
            lev_entry["members"].append(
                {"member": side, "symbol_at_3": {str(e): v for e, v in sym.items()}, "S_k1_to_7": seq_str}
            )
        check(
            lev_entry["members"][0]["S_k1_to_7"] == lev_entry["members"][1]["S_k1_to_7"],
            f"Gauss exact level {lev}: both members share identical S_{{3^k}} sequence for k=1..7",
        )
        check(
            max_err_lev < 1e-12,
            f"Gauss legacy float diagnostic level {lev} (k=1..3): agrees with exact Q(omega) within 1e-12",
        )
        out["levels"].append(lev_entry)
        out["legacy_diagnostic"].append({"level": lev, "within_1e_12": max_err_lev < 1e-12})

    # 3. Exact universe distinctness in Q(omega)
    for lev, exp_cnt, exp_min_k in ((243, 98, 5), (729, 155, 6)):
        det_val = pairs_by_lev[lev]["det"]
        vdet = GN.vp(det_val, 3)
        cnt, min_k = EG.universe_distinct_exact(vdet, det_val)
        check(
            cnt == exp_cnt and min_k == exp_min_k,
            f"Gauss exact universe level {lev}: all {cnt} admissible Jordan data distinct in Q(omega) (by k<={min_k})",
        )
        out["universe"].append({"level": lev, "count": cnt, "min_separating_k": min_k})

    # 4. Four genuine wrong-sign controls
    g243 = pairs_by_lev[243]["grams"][0]
    _, diag243, _ = GN.jordan_with_transform(g243, 3)
    s_true_243 = EG.gauss_formula_exact([d / 2 for d in diag243], 1)
    s_wrong_243 = EG.gauss_formula_exact([Fraction(1), Fraction(2), Fraction(243), Fraction(486)], 1)
    b243_k1, _ = EG.gauss_4d_brute_exact_cyc(g243, 1)
    check(
        b243_k1 != EG.qomega_to_cyc_scaled(s_wrong_243, 1, 3**4)
        and s_true_243 == (-s_wrong_243[0], -s_wrong_243[1]),
        "Gauss wrong-sign control 1: level 243 flipped symbol 1^{-2} 243^{-2} rejected at k=1",
    )

    g729 = pairs_by_lev[729]["grams"][0]
    _, diag729, u729 = GN.jordan_with_transform(g729, 3)
    half729 = [d / 2 for d in diag729]
    s_true_729 = EG.gauss_formula_exact(half729, 1)
    # Eisenstein triple genus: G ~ diag(2, 6, 486, 1458) -> half = (1, 3, 243, 729)
    s_wrong_eis = EG.gauss_formula_exact([Fraction(1), Fraction(3), Fraction(243), Fraction(729)], 1)
    b729_k1, _ = EG.gauss_4d_brute_exact_cyc(g729, 1)
    check(
        b729_k1 != EG.qomega_to_cyc_scaled(s_wrong_eis, 1, 3**4)
        and s_true_729 == (-s_wrong_eis[0], -s_wrong_eis[1]),
        "Gauss wrong-sign control 2: level 729 wrong genus 1^{-1} 3^{-1} 243^{-1} 729^{-1} rejected at k=1",
    )

    # High-exponent-only sign flip at level 729: G ~ diag(4, 6, 972, 1458) -> half = (2, 3, 486, 729)
    wrong_high_half = [Fraction(2), Fraction(3), Fraction(486), Fraction(729)]
    agrees_1_to_5 = all(EG.gauss_formula_exact(half729, k) == EG.gauss_formula_exact(wrong_high_half, k) for k in range(1, 6))
    s_t6 = EG.gauss_formula_exact(half729, 6)
    s_w6 = EG.gauss_formula_exact(wrong_high_half, 6)
    loc729_k6, _, _, _ = EG.gauss_certified_local_cyc(g729, u729, diag729, 6)
    check(
        agrees_1_to_5 and loc729_k6 != EG.qomega_to_cyc_scaled(s_w6, 6, 3**24) and s_t6 == (-s_w6[0], -s_w6[1]),
        "Gauss wrong-sign control 3: level 729 high-exponent flip 1^{+1} 3^{-1} 243^{+1} 729^{-1} agrees k<=5, rejected at k=6",
    )

    # Wrong Gauss phase convention eps_3 = -i
    s_wrong_eps = EG.gauss_formula_exact(half729, 1, eps_sign=-1)
    check(
        b729_k1 != EG.qomega_to_cyc_scaled(s_wrong_eps, 1, 3**4) and s_true_729 == (-s_wrong_eps[0], -s_wrong_eps[1]),
        "Gauss wrong-sign control 4: wrong phase convention eps_3 = -i rejected at level 729, k=1",
    )

    out["wrong_sign_controls"] = [
        {"id": 1, "first_k": 1, "rejected": True},
        {"id": 2, "first_k": 1, "rejected": True},
        {"id": 3, "agrees_through_k": 5, "first_k": 6, "rejected": True},
        {"id": 4, "first_k": 1, "rejected": True},
    ]
    RESULTS["D_gauss_exact"] = out


# --------------------------------------------------------------------------- E
def section_e():
    out = dict(native=[], published_controls=CV.dgs_controls())
    for row in out["published_controls"]:
        check(
            row["agree"],
            f"covering-spectrum control (DGS Example 8.1, weights {row['weights']}): published values reproduced",
        )
    expected = {243: ([10, 16, 20, 28], [10, 16, 18, 28]), 729: ([24, 28, 34, 36], [24, 28, 36])}
    for r in load("TWO_PAIRS.json"):
        lev = r["level"]
        js = [CV.jumps(g) for g in r["grams"]]
        sq = [[n for n, _, _ in j] for j in js]
        check(
            sq == list(expected[lev]) and sq[0] != sq[1],
            f"level {lev}: squared jump lengths {sq[0]} vs {sq[1]} (distinct covering spectra)",
        )
        out["native"].append(dict(level=lev, jumps=[[list(x) for x in j] for j in js]))
    RESULTS["E_covering"] = out


# --------------------------------------------------------------------------- F
def section_f():
    out = []
    for r in load("TWO_PAIRS.json"):
        lev = r["level"]
        grams = r["grams"]
        for s, G in enumerate(grams):
            counts = []
            for H in (grams[s], grams[1 - s]):
                ns = [n for n in L.maps(G, H, 9) if L.rank_mod(n, 3) == 1]
                lats = {L.hnf_rows([tuple(col) for col in zip(*n)], 4) for n in ns}
                assert len(ns) == len(lats) * L.aut_order(H)
                counts.append(len(lats))
            check(
                counts == [2, 3],
                f"level {lev} member {s}: all relative-index-3 isospectral neighbours: 2 self + 3 mate (hull-free)",
            )
            out.append(dict(level=lev, member=s, self_neighbours=counts[0], mate_neighbours=counts[1]))
    RESULTS["F_neighbours"] = out


# --------------------------------------------------------------------------- G
def invariant_form_dimension(gens):
    n = len(gens[0])
    coords = [(i, j) for i in range(n) for j in range(i, n)]
    rows = []
    for g in gens:
        for a in range(n):
            for b in range(a, n):
                row = []
                for i, j in coords:
                    v = g[i][a] * g[j][b] + (g[j][a] * g[i][b] if i != j else 0)
                    row.append(Fraction(v - (1 if (i, j) == (a, b) else 0)))
                rows.append(row)
    return len(coords) - L.rank_over_q(rows)


def residues_of(gens_rows, m):
    span = {(0, 0, 0, 0)}
    frontier = [(0, 0, 0, 0)]
    while frontier:
        new = []
        for s in frontier:
            for g in gens_rows:
                t = tuple((a + b) % m for a, b in zip(s, g))
                if t not in span:
                    span.add(t)
                    new.append(t)
        frontier = new
    return span


def orbit_balance(perm_gens, subgroups, m):
    remaining = set(product(range(m), repeat=4))
    while remaining:
        v = remaining.pop()
        orb = {v}
        queue = [v]
        for x in queue:
            for g in perm_gens:
                y = tuple(t % m for t in L.apply(g, x))
                if y not in orb:
                    orb.add(y)
                    queue.append(y)
        remaining -= orb
        if len({len(orb & s) for s in subgroups}) != 1:
            return False
    return True


def section_g():
    out = {}
    mult = {"s": [1, 0, 3, 2], "t": [2, 3, 0, 1], "r": [3, 2, 1, 0]}
    perms = [[[int(p[k] == i) for k in range(4)] for i in range(4)] for p in mult.values()]
    hs = []
    for gens in (CV.H_GENS, CV.H2_GENS):
        res9 = residues_of([tuple(3 * int(i == j) for j in range(4)) for i in range(4)] + gens, 9)
        orders = Counter(9 if any(x % 3 for x in v) else (3 if any(v) else 1) for v in res9)
        hs.append((res9, dict(sorted(orders.items()))))
    check(
        all(len(r) == 729 and o == {1: 1, 3: 80, 9: 648} for r, o in hs),
        "DGS Example 8.1: H, H' contain 3A; H/9A, H'/9A have order 729 and type (9,9,3,3)",
    )
    res3 = [{tuple(x % 3 for x in v) for v in r} for r, _ in hs]
    check(
        len(res3[0]) == len(res3[1]) == 9
        and orbit_balance(perms, res3, 3)
        and orbit_balance(perms, [r for r, _ in hs], 9),
        "DGS Example 8.1: H/3A, H'/3A are balanced planes mod 3 and (pulled back) mod 9",
    )
    check(len(hs[0][0] & hs[1][0]) == 243, "DGS Example 8.1: H/9A and H'/9A meet in 243 elements")
    dgs_dim = invariant_form_dimension(perms)
    check(dgs_dim == 4, "DGS Example 8.1: V4-invariant metrics form a 4-dimensional family")

    ours = []
    for r in load("TWO_PAIRS.json"):
        lev = r["level"]
        dim = invariant_form_dimension(r["generators"])
        contains3 = [
            all(x.denominator == 1 for row in L.inverse(b) for x in [3 * y for y in row]) for b in r["bases"]
        ]
        check(
            dim == 1 and contains3 == [False, False],
            f"level {lev}: point-group invariant metrics form a 1-dimensional family; neither member contains 3*ambient",
        )
        r1 = [L.theta(L.lll(g)[0], 1, True)[1] for g in r["grams"]]
        check(r1 == [0, 0], f"level {lev}: r(1) = 0 for both members (neither is the norm form of an order)")
        ours.append(dict(level=lev, invariant_metric_dimension=dim, member_contains_3_ambient=contains3))

    d = BR.classify(Q.order243())
    diag = sorted({d["slot"][(k, k)] for k in range(d["h"])})
    check(
        d["h"] == 14 and len(diag) == 10,
        "Z[i]+9O: 14 ideal classes and 10 left-order norm-form classes (Luo-Zhou Table 3: h=14, T=10)",
    )
    out.update(
        dgs=dict(order_mod9=729, type_mod9="(9,9,3,3)", intersection_mod9=243, invariant_metric_dimension=dgs_dim),
        ours=ours,
        left_order_classes_243=len(diag),
    )
    RESULTS["G_comparison"] = out


def strip_timing(x):
    if isinstance(x, dict):
        return {
            k: strip_timing(v)
            for k, v in x.items()
            if not (isinstance(k, str) and ("seconds" in k or k == "python"))
        }
    if isinstance(x, list):
        return [strip_timing(v) for v in x]
    return x


def main():
    global L, Q, BR, GN, EG, CV
    if not __debug__:
        raise SystemExit("run without -O: exact internal checks use assert statements")
    ap = argparse.ArgumentParser(description="Verify the two isolated rank-four theta pairs at levels 243 and 729.")
    ap.add_argument("--out", default=str(HERE / "results"), help="Output directory for RESULTS.json")
    ap.add_argument("--damaged", action="store_true", help="Run negative control with a deliberately damaged Gram matrix")
    ap.add_argument("--skip-expected", action="store_true", help=argparse.SUPPRESS)
    args = ap.parse_args()

    t0 = time.time()
    check_manifest()
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(HERE))
    from refpack import brandt as BR
    from refpack import covering as CV
    from refpack import exact_gauss as EG
    from refpack import genus as GN
    from refpack import lattice as L
    from refpack import quaternion as Q

    if args.damaged:
        section_a(damaged=True)
        raise SystemExit("FAIL damaged control unexpectedly passed!")

    timing = {}
    for name, fn in (
        ("A", section_a),
        ("B", section_b),
        ("C", section_c),
        ("D", section_d),
        ("E", section_e),
        ("F", section_f),
        ("G", section_g),
    ):
        t = time.time()
        fn()
        timing[name] = round(time.time() - t, 2)

    RESULTS["checks_passed"] = len(LOG)
    RESULTS["section_seconds"] = timing
    RESULTS["total_seconds"] = round(time.time() - t0, 2)
    RESULTS["python"] = platform.python_version()
    RESULTS["digest_without_timing"] = hashlib.sha256(
        json.dumps(strip_timing(RESULTS), sort_keys=True, default=str).encode("utf-8")
    ).hexdigest()

    if not args.skip_expected:
        exp = json.loads(EXPECTED_PATH.read_text(encoding="utf-8"))
        if RESULTS["checks_passed"] != exp["checks_passed"] or RESULTS["digest_without_timing"] != exp["digest_without_timing"]:
            raise SystemExit(
                f"FAIL reference count/digest mismatch: got ({RESULTS['checks_passed']}, {RESULTS['digest_without_timing']}), "
                f"expected ({exp['checks_passed']}, {exp['digest_without_timing']})"
            )

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "RESULTS.json").write_bytes((json.dumps(RESULTS, indent=1, default=str) + "\n").encode("utf-8"))
    print(f"ALL {len(LOG)} CHECKS PASSED in {time.time() - t0:.1f} s; results in {out_dir / 'RESULTS.json'}")
    print("results digest (timing keys removed):", RESULTS["digest_without_timing"])


if __name__ == "__main__":
    main()
