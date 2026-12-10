# Reader's Guide

This guide is written for an outside mathematician who wants to inspect the paper and verifier skeptically, check where each claim is proved by hand versus by computation, and verify the conventions without trusting any black box.

## 1. Reading order for a quick audit (15 minutes)

1. **Check the smallest pair by hand (Section 1.2 of [paper/main.pdf](paper/main.pdf)).**
   Verify directly from `A0` and `A1` that `Q_{A0}(e1 - e2) = 18` while `Q_{A1}(e1), Q_{A1}(e2), Q_{A1}(e3) = 10, 16, 18`. Once you believe `r(5) = r(8) = r(9) = 2`, nonisometry is a two-line linear-algebra proof (rank 2 vs rank 3). The same check works for `(B0, B1)` at squared lengths `24, 28, 34` (rank 3 vs rank 2).
2. **Check the first all-degree equality proof (Section 2).**
   Lemma 2.1 is purely elementary: `P0` and `P1` have the same determinant, preserve an ambient Gram matrix `A` (`P_i^T A P_i = G_i`), and satisfy `A` invariant under a finite group `Gamma <= O(A)` whose action on `(Z/9Z)^4` has the same number of elements of `9 P_0^{-1} Z^4` and `9 P_1^{-1} Z^4` in every orbit. Because every point in an orbit has the same `A`-length on every coset modulo `9 Z^4`, the theta series agree in every degree with no modular-forms theory needed.
3. **Run the verifier and its negative controls:**
   ```bash
   sha256sum -c SHA256SUMS.txt
   python3 -I -B check/verify.py --out results
   python3 -I -B check/verify.py --damaged
   ```
   The first command checks file integrity; the second runs all 148 exact checks in ~8.5 s and verifies the digest `cfd2ba12ea8dd9949b86bd7515bb8a846123244855c8ba6b70a74499b1a058a8`; the third mutates `A0[0][0]` by `+2` in memory and must exit nonzero with `FAIL`.
4. **Optionally cross-check in PARI/GP** using the four-line snippet in Section 1.2 of the paper.

## 2. Conventions to watch carefully

Every known pitfall in comparing quadratic-form papers comes down to five conventions. All five are locked uniformly across `paper/main.tex` and `check/verify.py`:

- **Gram matrix vs. quadratic form:** `Q_G(x) = x^T G x` is the squared length (even integers on `Z^4`), and `f_G(x) = (1/2) x^T G x` is the integer-valued half-norm. Thus `theta_G(q) = sum_{x in Z^4} q^{f_G(x)}`, so `r_G(n)` counts vectors of squared length `2n`.
- **Column action for isometries and sublattices:** `U in GL_4(Z)` maps `(Z^4, G)` to `(Z^4, H)` when `U^T G U = H`. A sublattice `M = P Z^4` has Gram `P^T G P`.
- **Full orthogonal group:** `O(L) = {U in GL_4(Z) : U^T G U = G}` includes reflections (`det U = -1`). All four lattices have `O(L) = {+-I}` of order `2`. Genus masses use `sum 1/|O(L)|` (so `mass = 729/32` at level 243 and `243/8` at level 729; in the `SO` convention both masses double).
- **3-adic Jordan symbol of `G` vs. `f = G/2` (CRITICAL!):** Dividing an odd-rank 3-adic Jordan block of `G` by `2` multiplies its unit class by `2^{-1} = -1 (mod 3)`, flipping its Legendre symbol!
  - At level 243, both Jordan blocks have even rank `2`, so `G` and `f = G/2` share the same 3-adic symbol `1^{+2} 243^{+2}`.
  - At level 729, all four Jordan blocks have odd rank `1`, so `G` has 3-adic symbol `1^{+1} 3^{-1} 243^{-1} 729^{+1}`, whereas `f = G/2` has symbol `1^{-1} 3^{+1} 243^{+1} 729^{-1}`. In particular, the exact `k = 1` Gauss sum of `f = G/2` is `S_3(f) = -i sqrt(3)/3 = -1/3 - (2/3) omega`, NOT `+i sqrt(3)/3`. Section 5 of the paper and `check/refpack/exact_gauss.py` enforce this distinction explicitly and test wrong-sign symbols as negative controls.
- **Covering spectrum normalization:** Following de Smit, Gornet, and Sutton (2010), `CovSpec(R^4 / L) = (1/2) Jump(Fil(L))` in native Gram units (so `4 CovSpec^2` is the set of integer squared lengths at which the span of short lattice vectors strictly increases in rank or drops in finite index). Section E checks our implementation against the published Example 8.1 lattices `L_0, L_1, L_2` of de Smit-Gornet-Sutton before reporting the four tori here.

## 3. What is proved by hand, what is cited, and what is computed

| Paper claim | Hand proof | Cited classical result | Exact computation in `check/verify.py` |
| --- | --- | --- | --- |
| **Theta equality, Route 1 (Sec. 2)** | Lemma 2.1 (bijection on mod-9 cosets implies all-degree theta equality) | None | Section A: verifies `P_i^T A P_i = G_i`, `Gamma <= O(A)`, and orbit counts across all `120` (level 243) and `217` (level 729) orbits in `(Z/9Z)^4` |
| **Theta equality, Route 2 (Sec. 3)** | Proposition 3.1 (degree-2 Brandt relation + `T_2` symmetry implies all-degree theta equality) | Eichler-Brandt correspondence for definite quaternion orders (Voight; Pizer) | Section B: rebuilds `R_243, R_729` in `B_{3,oo}`, enumerates all `14` and `54` ideal classes, builds `T_2`, verifies explicit `GL_4(Z)` isometries to `A_0, A_1, B_0, B_1`, and checks the 37-hub and 35-hub integer certificates |
| **Nonisometry & `O(L)={+-I}` (Sec. 4)** | Short-vector rank witness (2 vs 3 at `{10,16,18}` and 3 vs 2 at `{24,28,34}`) | Fincke-Pohst / Cholesky bounding of lattice vectors | Section A: confirms `r(n)` values, checks rank witness, runs full exact search for `O(L)` and `Isom(G_0, G_1)` |
| **Covering spectra (Sec. 4.2)** | Elementary definition via short-vector filtration | de Smit-Gornet-Sutton (2010), Theorem 3.1 / Example 8.1 | Section E: verifies published DGS Example 8.1 controls and computes exact HNF filtrations for all four lattices |
| **Exact multiplicity two: Steps 1-3 (Sec. 5)** | Poisson summation + residue counting; exact local Gauss-sum evaluation in `Z[zeta_{3^k}]` and `Q(omega)` | O'Meara (92:2, 93:16) on 2-adic/3-adic Jordan invariants; Conway-Sloane mass formula | Section D: exact certified diagonalization mod `3^k` + 1D cyclotomic product for `k = 1..7`, unfactored 4D residue sum for `k = 1..3`, exact separation of all `98` and `155` admissible 3-adic Jordan symbols, normalization controls, legacy float comparison (`<= 3.1e-16`), and 4 genuine wrong-sign controls |
| **Exact multiplicity two: Steps 4-5 (Sec. 5.5)** | Modular forms of weight 2 on `Gamma_0(N)` with trivial character | Sturm bound (`54` at level 243; `162` at level 729); Conway-Sloane mass (`729/32`, `243/8`) | Section C: verifies 5-neighbour edges (`N^T G N = 25 G'`), pairwise nonisometry of all `65` and `81` classes, recomputes every `|O(L)|`, sums `1/|O(L)|` to exact target mass, and checks `theta(q)` through Sturm bound |
| **Least rel. index 3 & 5 neighbours (Sec. 6)** | Proposition 6.1 (every index-3 neighbour has `3 M <= C` and `rank_{F_3} = 1`) | Elementary lattice-index reduction | Sections A & F: rules out `N^T G_0 N = 4 G_1`, enumerates all 6 signed index-3 placements, and enumerates all `40` F_3-hyperplanes x `3` isotropic lifts without assuming any ambient hull |
| **Local isolation up to scaling (Sec. 7)** | Theorem 7.1 (band separation forces shell-sum identities; full rank 19 of 20 forces `X_i = t G_i`) | None (elementary linear algebra + triangle inequality) | Section A: computes exact rational rank of the `20`-variable shell-sum linear system at cutoffs `m = 31` (level 243) and `m = 56` (level 729), verifying rank `19` with 1D kernel spanned by `(G_0, G_1)` |
| **Prior-work comparisons (Sec. 9)** | Direct invariant comparisons (index, local isolation, `r(1) = 0`, left-order class counts) | DGS (2010) Ex. 8.1 & Rem. 8.2; Luo-Zhou (2025) Table 3; companion preprints | Section G: checks DGS ambient group orders (`144` vs `24, 36`), metric space dimension (`4` vs `1`), `r(1) = 0` (non-order), and left-order counts (`10` at level 243, `6` at level 729) |

## 4. How the exact Gauss-sum proof works (and why `k = 1..7` matters)

In the earlier local referee snapshot, Section D checked normalized Gauss sums `S_{3^k}` with Python `complex` floating-point arithmetic (`1e-9` tolerance). In this edition (`check/refpack/exact_gauss.py`), every step is exact integer arithmetic:

1. **Exact cyclotomic ring `Z[zeta_{3^k}]`:** represented as integer polynomials modulo the `3^k`-th cyclotomic polynomial `Phi_{3^k}(t) = 1 + t^{3^{k-1}} + t^{2 * 3^{k-1}}` (degree `2 * 3^{k-1}`, at most `486` for `k = 7`).
2. **Certified diagonalization modulo `3^k`:** for each Gram matrix `G`, we find an explicit unimodular matrix `U in GL_4(Z/3^k Z)` (verified with `det U mod 3 != 0`) such that `U^T G U = diag(d_1, d_2, d_3, d_4) (mod 2 * 3^k)`, where every `d_i` is even, so `f = G/2` diagonalizes to `diag(d_1/2, ..., d_4/2) (mod 3^k)`.
3. **1D exact product + 4D unfactored cross-check:** for every `k = 1..7`, we evaluate the 1D sum `sum_{x=0}^{3^k-1} zeta_{3^k}^{(d_i/2) x^2}` directly in `Z[zeta_{3^k}]`, multiply the four factors, and verify that the product lies in the quadratic subring `Z[omega]` (where `omega = zeta_3 = (-1 + i sqrt(3))/2`, `i sqrt(3) = 1 + 2 omega`). For `k = 1, 2, 3` (`3^4 = 81`, `9^4 = 6561`, `27^4 = 531441` residues), we also sum `zeta_{3^k}^{f_G(x)}` directly over all `(Z/3^k Z)^4` with no diagonalization and assert exact polynomial equality in `Z[zeta_{3^k}]`.
4. **Why `k = 6` and `k = 7` are genuinely required:** Control 3 in Section D tests the fake level-729 3-adic symbol `1^{+1} 3^{-1} 243^{+1} 729^{-1}` (obtained from the true `G`-symbol by flipping only the signs on the `3^5` and `3^6` blocks). Its normalized Gauss sums agree identically with the true lattice for ALL `k = 1, 2, 3, 4, 5` and diverge ONLY at `k = 6` (`3^6 = 729`)! Enumerating all `98` admissible 3-adic Jordan symbols of determinant `3^{10}` and all `155` of determinant `3^{12}` in exact `Q(omega)` arithmetic proves that the Gauss-sum tuple `(S_3, ..., S_{3^6})` separates every admissible symbol with zero collisions.

## 5. Known limitations and honest status

- **Computer-assisted proof:** The finite checks (orbit counts, Brandt module tables, genus census of 65 and 81 classes, exact cyclotomic Gauss sums, rank-19 isolation matrix, and hull-free index-3 neighbour enumeration) are too large to do comfortably by hand and rely on `check/verify.py` (which is short enough—about 1,500 lines total across `check/`—to read line by line).
- **Independent computer cross-check:** Outside the standard-library Python code, every main invariant (`QuaternionAlgebra(QQ, -1, -3)`, `Genus.mass()`, PARI `qfrep`/`qfisom`/`qfauto`, short-vector rank witnesses, and all 28 `CyclotomicField(3**k)` Gauss sums) was independently verified in SageMath 10.9 and PARI/GP 2.17.3.
- **No human refereeing yet:** No independent human mathematician has refereed the manuscript or audited the code. Independent audit, re-implementation, and mathematical criticism are welcome.
- **Regeneration:** Anyone skeptical of `check/data/GENUS_CENSUS.json` or `check/data/BRANDT_CERTIFICATES.json` can delete or ignore them and regenerate both files from scratch from `check/data/TWO_PAIRS.json` using `python3 -I -B check/regenerate_data.py --out regenerated`.
