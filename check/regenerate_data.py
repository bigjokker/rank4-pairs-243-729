"""Regenerate canonical Brandt certificates and 5-neighbour genus censuses from scratch.

Usage:
    python -I -B check/regenerate_data.py --out DIR

Requirements: Python 3.9 or later, standard library only.
Rebuilds GENUS_CENSUS.json and BRANDT_CERTIFICATES.json purely from TWO_PAIRS.json
and the explicit quaternion-order definitions R_243 = Z[i] + 9*O and
R_729 = Z[x] + 9*pi*O, then verifies exact equivalence with the stored data/.
"""
import argparse
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE))

from refpack import brandt as BR
from refpack import genus as GN
from refpack import lattice as L
from refpack import quaternion as Q


def regenerate_brandt(pairs_by_lev):
    certs = []
    for order, lev in ((Q.order243(), 243), (Q.order729(), 729)):
        d = BR.classify(order)
        t2 = BR.hecke(d, 2)
        pair_matches = []
        for side, g_lit in enumerate(pairs_by_lev[lev]["grams"]):
            hits = []
            for idx, c in enumerate(d["classes"]):
                u = L.find_isometry(c["g"], g_lit)
                if u is not None:
                    hits.append((idx, u))
            assert len(hits) == 1
            pair_matches.append({"member": side, "canonical_class": hits[0][0], "U_canon_to_literal": hits[0][1]})
        c0, c1 = pair_matches[0]["canonical_class"], pair_matches[1]["canonical_class"]
        cert = BR.certificate(d, t2, c0, c1)
        certs.append({"level": lev, "order_name": order.name, "pair_matches": pair_matches, "certificate": cert})
    return certs


def regenerate_genus(pairs):
    genera = []
    for pair_rec in pairs:
        lev = pair_rec["level"]
        sb = lev * 4 // 3 // 6
        target_mass, sym0 = GN.mass(pair_rec["grams"][0])
        classes = []
        buckets = defaultdict(list)
        mass = Fraction(0)
        for side, g_lit in enumerate(pair_rec["grams"]):
            th_key = tuple(L.theta(g_lit, 24, reduced=False))
            aut = L.aut_order(g_lit)
            buckets[th_key].append(side)
            classes.append({"g": g_lit, "aut": aut, "source": {"seed": side}})
            mass += Fraction(1, aut)
        parent_idx = 0
        while mass < target_mass:
            g_par = classes[parent_idx]["g"]
            for v in GN.isotropic_lines_mod_p(g_par, 5):
                h_red, num = GN.kneser_neighbour(g_par, v, 5)
                th_key = tuple(L.theta(h_red, 24, reduced=True))
                if any(L.maps(classes[idx]["g"], h_red, first_only=True) for idx in buckets[th_key]):
                    continue
                aut = L.aut_order(h_red)
                idx = len(classes)
                buckets[th_key].append(idx)
                classes.append(
                    {"g": h_red, "aut": aut, "source": {"parent": parent_idx, "p": 5, "v": list(v), "numerator": num}}
                )
                mass += Fraction(1, aut)
                if mass == target_mass:
                    break
            parent_idx += 1
        assert mass == target_mass
        genera.append(
            {
                "level": lev,
                "primes": [5],
                "mass": str(mass),
                "target": str(target_mass),
                "bound": sb,
                "symbol_at_3": {str(e): v for e, v in sym0[3].items()},
                "classes": classes,
                "ties": [[0, 1]],
            }
        )
    return genera


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True, help="Directory to write regenerated JSON files")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    pairs = json.loads((HERE / "data" / "TWO_PAIRS.json").read_text(encoding="utf-8"))
    pairs_by_lev = {r["level"]: r for r in pairs}
    certs = regenerate_brandt(pairs_by_lev)
    genera = regenerate_genus(pairs)
    (out / "BRANDT_CERTIFICATES.json").write_bytes((json.dumps(certs, indent=2) + "\n").encode("utf-8"))
    (out / "GENUS_CENSUS.json").write_bytes((json.dumps(genera, separators=(",", ":")) + "\n").encode("utf-8"))
    # Compare byte-for-byte with stored data/ if present
    stored_b = (HERE / "data" / "BRANDT_CERTIFICATES.json").read_bytes()
    stored_g = (HERE / "data" / "GENUS_CENSUS.json").read_bytes()
    assert (out / "BRANDT_CERTIFICATES.json").read_bytes() == stored_b
    assert (out / "GENUS_CENSUS.json").read_bytes() == stored_g
    print("REGENERATED DATA MATCHES check/data/ BYTE FOR BYTE.")


if __name__ == "__main__":
    main()
