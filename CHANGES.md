# Changes

An internal manuscript referee clarified the side of multiplication for locally principal subideals, the squared units of the third covering-spectrum control and the ambient Euclidean metric convention.

## Public two-pair edition (10 December 2026)

Supersedes the earlier local referee snapshot (`rank4-243-729-referee-r4.zip`, SHA-256 `df64c0857a4093433f819028d05dcc2f6d14c7437b3ad1fb4226db69cacf7f6e`, retained in private archival evidence) with a cleared, self-contained publication tree:

- **Typeset manuscript and reader guide:** added `paper/main.tex` and `paper/main.pdf` (17 pages, reproducible build with Tectonic 0.17.0 and `SOURCE_DATE_EPOCH=1796860800`), `READER_GUIDE.md`, `PROVENANCE.md`, `THIRD_PARTY.md`, `CITATION.cff`, and full top-level `SHA256SUMS.txt`.
- **Exact cyclotomic Gauss-sum proof (Section D):** replaced the archived floating-point Gauss-sum diagnostic (`1e-9` tolerance) with exact integer arithmetic in `Z[zeta_{3^k}]` and `Q(sqrt(-3))` (`check/refpack/exact_gauss.py`) for all `k = 1..7`, including certified `GL_4(Z/3^k Z)` diagonalization, unfactored 4D residue sums for `k = 1..3`, exact universe separation of all 98 and 155 admissible 3-adic Jordan symbols, three normalization controls, agreement with the legacy float diagnostic (`<= 3.1e-16`), and four genuine wrong-sign negative controls.
- **Canonical pure-Python regeneration:** replaced precomputed internal connecting-ideal JSON tables (`TABLE_9_u.json`, `TABLE_27_ram+.json`, `LINEAR.json`) with live canonical Brandt reconstruction from explicit quaternion-order definitions (`check/refpack/quaternion.py`, `check/refpack/brandt.py`) and added `check/regenerate_data.py`, which regenerates `check/data/BRANDT_CERTIFICATES.json` and `check/data/GENUS_CENSUS.json` byte for byte from `check/data/TWO_PAIRS.json`. Verified bijective `GL_4(Z)` correspondence with every entry of the archived snapshot ([PROVENANCE.md](PROVENANCE.md)).
- **Hand-verifiable short-vector rank witness and negative controls:** added the short-vector rank obstruction (`{10, 16, 18}` rank 2 vs 3 at level 243; `{24, 28, 34}` rank 3 vs 2 at level 729) to both the paper and `check/verify.py`, added the `--damaged` negative-control flag, and expanded the exact check suite from 110 checks (legacy digest `592e3ea5b17cbd0e36c11df482c67cdef06866b83c48353babfa575271b7ce39`) to **148 exact checks** (new digest `cfd2ba12ea8dd9949b86bd7515bb8a846123244855c8ba6b70a74499b1a058a8`, runtime ~8.5 s on one core).
- **Clean public history and licensing:** removed all internal working paths and informal internal references, resolved provenance of all five archived data files, and finalized dual MIT / CC BY 4.0 licensing in [LICENSE.md](LICENSE.md).

## Earlier local referee snapshot (`rank4-243-729-referee-r4.zip`)

- Private archival reference snapshot containing `certificate/` (16 files, 110 checks, legacy timing-stripped digest `592e3ea5b17cbd0e36c11df482c67cdef06866b83c48353babfa575271b7ce39`). Retained byte-for-byte in private evidence and in the local preparation repository; excluded from the clean public history.
