# Two isolated rank-four theta pairs at levels 243 and 729

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25068530.svg)](https://doi.org/10.5281/zenodo.25068530)

Preprint and exact-arithmetic verifier, edition of 10 December 2026. Author: **bigjokker**.

**Read the paper:** [paper/main.pdf](paper/main.pdf) (17 pages; LaTeX source [paper/main.tex](paper/main.tex)).
For a skeptic's walk through conventions, proofs, and certificates, see [READER_GUIDE.md](READER_GUIDE.md).

## The result in plain language

We study two explicit pairs of positive definite even primitive quaternary lattices:

**Level 243 = 3^5, determinant 59,049 = 3^10 (smallest example):**

    A0 = [[10, 4, -1, 3], [4, 16, -7, 0], [-1, -7, 20, 7], [3, 0, 7, 28]]
    A1 = [[10, 3, 3, -1], [3, 16, -3, -6], [3, -3, 18, 6], [-1, -6, 6, 28]]

**Level 729 = 3^6, determinant 531,441 = 3^12:**

    B0 = [[24, -6, -6, -9], [-6, 28, 13, 6], [-6, 13, 34, -3], [-9, 6, -3, 36]]
    B1 = [[24, -9, 9, 0], [-9, 28, -12, 6], [9, -12, 36, 9], [0, 6, 9, 36]]

Both pairs have equal theta series (equivalently, their dual flat 4-tori are Laplace-isospectral), are nonisometric, and satisfy the following theorem (Theorem 1.2 of the paper):

1. **Two independent all-degree proofs of theta equality:** an elementary modulo-9 Gassmann-Sunada translation-orbit balance inside a rigid ambient lattice, and an exact degree-two Brandt commutator identity for special orders of discriminant 243 and 729 in the definite quaternion algebra ramified at 3 and infinity.
2. **Exact multiplicity two among all positive definite Euclidean lattices:** no assumption of integrality, genus, or position. Normalized quadratic Gauss sums are evaluated exactly in cyclotomic arithmetic `Z[zeta_{3^k}]` and `Q(sqrt(-3))` through modulus `3^7 = 2187` to recover the 3-adic Jordan symbol (`1^{+2} 243^{+2}` and `1^{+1} 3^{-1} 243^{-1} 729^{+1}` for `G`), after which verified Kneser 5-neighbour genus trees and the Conway-Sloane mass formula (`65` classes of mass `729/32`; `81` classes of mass `243/8`) show that no third lattice has the same theta series.
3. **Nonisometry, automorphisms, and covering spectra:** nonisometry is visible by hand from the first three nonzero shells, proved by complete exact search, and confirmed by distinct covering spectra (`4 CovSpec^2` jumps `{10, 16, 20, 28}` vs `{10, 16, 18, 28}` at level 243, and `{24, 28, 34, 36}` vs `{24, 28, 36}` at level 729). Every member has full orthogonal group `{+-I}`.
4. **Least relative index three:** there is no relative-index-2 placement in either direction, exactly 3 placements (6 signed) at relative index 3, and exactly 5 relative-index-3 isospectral neighbours from any member (2 isometric to itself and 3 to its mate).
5. **Local isolation up to common scaling:** every nearby pair of arbitrary independent real positive definite metrics with equal theta series is a common positive scalar multiple of the pair (cutoffs `m = 31` and `m = 56`, exact rank 19 of 20). Neither pair belongs to any non-scaling continuous isospectral family such as Conway and Sloane's 4-parameter construction.

## Quick check of the smallest example

For `(A0, A1)`, the leading theta series is

    theta(q) = 1 + 2 q^5 + 2 q^8 + 2 q^9 + 2 q^10 + 2 q^11 + 2 q^13 + 4 q^14 + ...

Because `r(5) = r(8) = r(9) = 2`, each lattice has a unique line `+-v` at each of the squared lengths `10, 16, 18`. In `A0`, these three lines are `e1`, `e2`, and `e1 - e2` (since `Q_{A0}(e1 - e2) = 10 - 8 + 16 = 18`), which have rank 2. In `A1`, they are the basis vectors `e1, e2, e3`, which have rank 3. Hence `A0` and `A1` cannot be isometric.

In PARI/GP (optional), four lines check the determinant, nonisometry, and theta agreement through twice the weight-2 Sturm bound (`2 * 54 = 108`):

```gp
A0 = [10,4,-1,3; 4,16,-7,0; -1,-7,20,7; 3,0,7,28];
A1 = [10,3,3,-1; 3,16,-3,-6; 3,-3,18,6; -1,-6,6,28];
[matdet(A0), matdet(A1), qfisom(A0,A1)]     \\ [59049, 59049, 0]
qfrep(A0, 108, 1) == qfrep(A1, 108, 1)      \\ 1
```

## Run the exact verifier

Every program under `check/` requires only **Python 3.9 or later and its standard library** (no third-party packages; run without `-O` so internal assertions remain active).

```bash
sha256sum -c SHA256SUMS.txt
python3 -I -B check/verify.py --out results
```

On Windows, use `python` in place of `python3`.

What `check/verify.py` does:

- Validates all 12 required source and data files under `check/` against `check/MANIFEST_SHA256.txt` before importing any mathematical module.
- Executes all **148 exact checks** across Sections A-G (orbit balance, canonical Brandt reconstruction and exact degree-two certificates, genus census and Conway-Sloane mass, exact cyclotomic and `Q(sqrt(-3))` Gauss sums for `k = 1..7` with four wrong-sign controls, covering spectra with published controls, hull-free relative-index-3 neighbour search, and ambient/order comparisons).
- Compares the check count (`148`) and timing-stripped mathematical digest against `check/expected/RESULTS_DIGEST.json`:

      cfd2ba12ea8dd9949b86bd7515bb8a846123244855c8ba6b70a74499b1a058a8

In our reference run on one core (CPython 3.11.9, Windows x64), the full 148-check suite finished in **8.5 s** (peak working set **23 MiB**; peak commit **16 MiB**).

### Negative controls and full data regeneration

Two damaged-input controls verify that tampered data is rejected immediately:

1. **In-memory Gram damage control (must exit nonzero with `FAIL`):**
   ```bash
   python3 -I -B check/verify.py --damaged
   ```
   This mutates `A0[0][0]` from `10` to `12` in memory and triggers an immediate determinant/invariant failure in Section A.
2. **On-disk tampering control:** modifying any byte of `check/data/TWO_PAIRS.json` (or any other file listed in `check/MANIFEST_SHA256.txt`) causes `check/verify.py` to exit with code 1 and `FAIL manifest integrity: checksum mismatch` before any mathematical module loads.

To rebuild `check/data/BRANDT_CERTIFICATES.json` and `check/data/GENUS_CENSUS.json` purely from `check/data/TWO_PAIRS.json` and the explicit quaternion-order definitions (`R_243 = Z[i] + 9 O` and `R_729 = Z[x] + 9 pi O`), run:

```bash
python3 -I -B check/regenerate_data.py --out regenerated
```

This regenerates both files from scratch in pure stdlib Python (~9 s on one core) and confirms byte-for-byte agreement with `check/data/`.

## Relationship to the earlier referee snapshot

This public edition supersedes an earlier local referee snapshot (`rank4-243-729-referee-r4.zip`, SHA-256 `df64c0857a4093433f819028d05dcc2f6d14c7437b3ad1fb4226db69cacf7f6e`, retained in private archival evidence). The archived snapshot ran **110 checks** (timing-stripped digest `592e3ea5b17cbd0e36c11df482c67cdef06866b83c48353babfa575271b7ce39`) and used floating-point Gauss-sum evaluation (`1e-9` tolerance) plus precomputed quaternion tables from earlier internal project runs. This edition replaces the floating-point diagnostic with exact cyclotomic arithmetic, regenerates all Brandt and genus data canonically in pure Python, documents full provenance in [PROVENANCE.md](PROVENANCE.md), and adds the typeset manuscript and reader guide. All archived inputs and new canonical inputs are proved isomorphic with explicit bijections.

## Scope, status, credit, and attribution

- **Scope.** This edition covers strictly the two isolated pairs at levels 243 and 729. Eleven additional isolated rank-four pairs discovered in later work (levels 333-873) belong to a separate, later independently refereed edition.
- **AI assistance.** The research, proofs, programs, and manuscript were produced with substantial assistance from AI systems acting as researchers, programmers, and internal verifiers; Section 10 of the paper describes their roles.
- **Review status.** The proofs and computations have been verified internally by exact stdlib Python software and independently cross-checked in SageMath 10.9 and PARI/GP 2.17.3. **No independent human mathematical review has been completed yet.**
- **Companion work.** Earlier preprints by the same author treat a multiplicity-three Eisenstein family ([doi:10.5281/zenodo.23853936](https://doi.org/10.5281/zenodo.23853936)), the classification of index-two pairs ([doi:10.5281/zenodo.24702442](https://doi.org/10.5281/zenodo.24702442)), and a two-parameter multiplicity-two family of relative index three ([doi:10.5281/zenodo.24722247](https://doi.org/10.5281/zenodo.24722247)). Section 9 of the paper explains why neither pair here is similar to any member of those families or of the cited literature examples.
- **No priority claim.** Section 9 separates the two pairs from the published four-dimensional examples we could identify; this does not exclude that either pair appeared elsewhere. References and corrections are welcome.
- **Licence.** Code under `check/` is offered under the [MIT License](LICENSES/MIT.txt). The manuscript, its LaTeX source, documentation, and project-generated JSON data are offered under [CC BY 4.0](LICENSES/CC-BY-4.0.txt). See [LICENSE.md](LICENSE.md), [THIRD_PARTY.md](THIRD_PARTY.md), and [CITATION.cff](CITATION.cff).
- **Cite as.** bigjokker (2026). *Two isolated rank-four theta pairs at levels 243 and 729*. Preprint, edition of 10 December 2026. Zenodo. [doi:10.5281/zenodo.25068531](https://doi.org/10.5281/zenodo.25068531) (this edition); all versions: [10.5281/zenodo.25068530](https://doi.org/10.5281/zenodo.25068530). [Citation metadata](CITATION.cff)
- **Contact.** wwwtim222@proton.me. Questions, corrections and literature references are welcome, by email or as a [GitHub issue](https://github.com/bigjokker/rank4-pairs-243-729/issues).

## Files

| Path | Content |
| --- | --- |
| [paper/main.pdf](paper/main.pdf), [paper/main.tex](paper/main.tex) | Typeset manuscript (17 pages) and LaTeX source |
| [READER_GUIDE.md](READER_GUIDE.md) | Honest outside-reader guide mapping paper claims to proofs and checks |
| `check/verify.py` | Single stdlib CLI verifier (148 exact checks + `--damaged` control) |
| `check/regenerate_data.py` | Standalone stdlib regenerator for `GENUS_CENSUS.json` and `BRANDT_CERTIFICATES.json` |
| `check/refpack/` | Exact modules (`lattice.py`, `quaternion.py`, `brandt.py`, `genus.py`, `exact_gauss.py`, `covering.py`) |
| `check/data/` | `TWO_PAIRS.json`, `GENUS_CENSUS.json`, `BRANDT_CERTIFICATES.json` |
| `check/MANIFEST_SHA256.txt`, `check/expected/RESULTS_DIGEST.json` | Preflight manifest and expected mathematical digest |
| [PROVENANCE.md](PROVENANCE.md) | Provenance trace of earlier internal tables and canonical regeneration correspondence |
| [THIRD_PARTY.md](THIRD_PARTY.md) | Inventory of embedded PDF fonts, licences, citations, and external tools |
| [CHANGES.md](CHANGES.md) | Changes from the archived local referee snapshot to this public edition |
| [LICENSE.md](LICENSE.md), `LICENSES/`, [CITATION.cff](CITATION.cff) | Dual licence terms, legal texts, and citation metadata |
| `SHA256SUMS.txt` | SHA-256 hash of every other file in this edition |

To rebuild the PDF from `paper/main.tex`, run `tectonic main.tex` in a copy of `paper/`. With Tectonic 0.17.0 and `SOURCE_DATE_EPOCH=1796860800`, our build reproduced `paper/main.pdf` byte for byte.
