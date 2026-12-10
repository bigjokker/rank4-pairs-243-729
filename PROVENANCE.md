# Provenance and Redistribution Review

This document records the provenance audit of the data files that appeared in the earlier local referee snapshot (`rank4-243-729-referee-r4.zip`, SHA-256 `df64c0857a4093433f819028d05dcc2f6d14c7437b3ad1fb4226db69cacf7f6e`) and explains how every mathematical input in this public edition is canonically regenerated from explicit definitions.

## 1. Resolution of the "published tables" wording in the earlier snapshot

The earlier local referee snapshot contained five JSON data files under `certificate/data/`:

| Archived file | Archived SHA-256 | Bytes | Origin verified by audit |
| --- | --- | ---: | --- |
| `TWO_PAIRS.json` | `4e041226bdf7911a7bd0a919e559be48a959d4eacbf5898f1e4bf292c07acb39` | 4,317 | Internal project generation (native Gram pairs, ambient hulls, mod-9 orbit subgroups, placements) |
| `GENUS_CENSUS.json` | `dd9a7f2e2285e3c3ed49bfe4f94ef5c2cda91a48033bfbfa1515f04ba547cc9e` | 24,267 | Internal project generation (Kneser 5-neighbour genus trees, 65 and 81 classes) |
| `TABLE_9_u.json` | `6d973a3422ab1a2bb9fc7df9af0f9ce3dbd9955428d8950857f5d1863212fe72` | 21,077 | Internal project generation (connecting-ideal table for `R_243 = Z[i] + 9 O` in `B_{3,oo}`) |
| `TABLE_27_ram+.json` | `822182acd1ef3911f22d457e265e5307c2f03165ff14cbfceb27fda49f679f48` | 168,233 | Internal project generation (connecting-ideal table for `R_729 = Z[x] + 9 pi O` in `B_{3,oo}`) |
| `LINEAR.json` | `a382fa70b741d57811afa1aa2069db5ad8281f7e1d84935798e9bb38f16bc491` | 1,713 | Internal project generation (integer degree-2 Brandt commutator certificates) |

**Key finding:** None of `TABLE_9_u.json`, `TABLE_27_ram+.json`, or `LINEAR.json` was imported from any external or third-party publication. The word "published" in the earlier local snapshot's prose referred loosely to tables shared internally between earlier working stages of this same project (computed with SageMath/PARI scripts authored within the project). Every single file originated inside the project by `bigjokker` with AI assistance.

Nevertheless, the archived local snapshot (`certificate/`) contained internal working paths, internal round numbers, informal internal labels, and a floating-point Section D Gauss-sum check. For clean public release, the immutable archive `rank4-243-729-referee-r4.zip` remains in private archival evidence, while this public edition ships a clean Git history built exclusively from cleared prose, exact arithmetic, and canonically regenerated pure-Python inputs.

## 2. Canonical pure-Python regeneration

In this edition, the three files in `check/data/` are:

- `check/data/TWO_PAIRS.json`: the two literal Gram pairs `(A0, A1)` and `(B0, B1)`, their ambient lattices `A_243, A_729`, basis placements `P_0, P_1`, ambient stabilizer generators `Gamma_243, Gamma_729`, relative-index-3 placements, and isolation cutoffs `m = 31, 56` (stripped of internal working metadata).
- `check/data/BRANDT_CERTIFICATES.json`: regenerated from scratch by `check/regenerate_data.py` purely from the explicit maximal order `O = Z[w] + Z[w]i` (`w = (1 + j)/2`, `i^2 = -1`, `j^2 = -3`) in `B_{3,oo}` and the explicit special orders `R_243 = Z[i] + 9 O` and `R_729 = Z[x] + 9 pi O` (`x = (i + ij)/2`, `pi = j`). The full connecting-ideal tables (`14 x 14 = 196` slots at level 243; `54 x 54 = 2,916` slots at level 729) are not even stored as large precomputed JSON blobs; `check/verify.py` rebuilds them dynamically in ~4 seconds from `check/refpack/quaternion.py` and `check/refpack/brandt.py`.
- `check/data/GENUS_CENSUS.json`: regenerated from scratch by `check/regenerate_data.py` via deterministic Kneser 5-neighbour BFS starting from `(A0, A1)` and `(B0, B1)`, recording every 5-neighbour edge and verified against the Conway-Sloane mass formula (`729/32` and `243/8`).

Running `python3 -I -B check/regenerate_data.py --out regenerated` reproduces `check/data/BRANDT_CERTIFICATES.json` and `check/data/GENUS_CENSUS.json` byte for byte using only Python's standard library.

## 3. Verified exact correspondence with the archived snapshot

Before publishing this clean edition, we verified exact mathematical isomorphism between the canonically regenerated objects and every single entry of the archived local snapshot (`rank4-243-729-referee-r4.zip`):

- **Level 243 Brandt module (`R_243`, `h = 14`, mass `27/4`):**
  - Canonical ideal enumeration produces `14` right ideal classes, `10` left-order isomorphism classes, and `65` connecting-lattice classes.
  - Canonical connecting classes `39` and `27` match the literal Grams `A0` and `A1` via `U^T G_canon U = G_lit` with `U = diag(-1, -1, 1, -1)` and `U = diag(-1, 1, 1, 1)`.
  - An explicit ideal-class bijection `sigma: {0..13} -> {0..13}` (`[0, 13, 1, 5, 10, 12, 6, 2, 4, 9, 8, 3, 7, 11]`) and connecting-class bijection match all `196 / 196` product slots of archived `TABLE_9_u.json` bijectively by exact `GL_4(Z)` isometry.
  - The archived `LINEAR.json` certificate evaluates identically to a nonzero multiple of `[L_39] - [L_27]` on the canonical table, and the canonical 37-hub certificate (`multiplier 18`) evaluates identically to a nonzero multiple of the archived pair on `TABLE_9_u.json`.
- **Level 729 Brandt module (`R_729`, `h = 54`, mass `27`):**
  - Canonical ideal enumeration produces `54` right ideal classes, `6` left-order isomorphism classes, and `153` connecting-lattice classes.
  - Canonical connecting classes `16` and `113` match the literal Grams `B0` and `B1` via `U = diag(-1, -1, 1, -1)` and `U = -I_4`.
  - An explicit ideal-class bijection `sigma: {0..53} -> {0..53}` and connecting-class bijection match all `2,916 / 2,916` product slots of archived `TABLE_27_ram+.json` bijectively by exact `GL_4(Z)` isometry.
  - Both the archived `LINEAR.json` certificate and the canonical 35-hub certificate (`multiplier 12`) verify in both directions on both tables.
- **Genus censuses (`65` and `81` classes):**
  - Every canonical class in `check/data/GENUS_CENSUS.json` maps bijectively by explicit `GL_4(Z)` isometry to a unique class in the archived `GENUS_CENSUS.json`, preserving automorphism orders and the unique Sturm-bound theta tie `{0, 1}` at both levels.

## 4. Mathematical attribution

No external software or data is redistributed in this edition. All mathematical theorems, definitions, and published benchmark values used in proofs or comparisons are cited explicitly in the paper and [THIRD_PARTY.md](THIRD_PARTY.md):

- **Conway and Sloane (1988, 1992):** the 4-dimensional mass formula (`Proc. Roy. Soc. London Ser. A 419`) and the 4-parameter isospectral family (`IMRN 1992`).
- **O'Meara (1973):** 2-adic and 3-adic Jordan invariants and classification of local quadratic lattices (Theorems 92:2 and 93:16).
- **Sunada (1985) and Bérard (1992, 1993):** transplantation and finite-group isospectrality.
- **Pizer (1976, 1980), Hijikata-Pizer-Shemanske (1989), Shiota (1991), Hashimoto (2006), Voight (2021), and Luo-Zhou (2025):** quaternion orders, Brandt matrices, and type-number counts (including Table 3 of Luo-Zhou at level `(3^5, 1)`).
- **de Smit, Gornet, and Sutton (2010):** covering spectra of flat tori and Example 8.1 / Remark 8.2 (the three lattices `L_0, L_1, L_2` used as published controls in Section E and compared in Section G).
- **Schiemann (1990), Earnest-Nipp (1991), Nipp tables, Gordon-Kappeler (1995), Nilsson-Rowlett-Rydell (2023), and Astorsdotter-Hultin-Karlsson (2024):** historical context on rank-4 theta pairs and flat tori.
