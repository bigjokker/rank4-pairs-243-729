# Third-party material

This archive contains **no third-party source code and no third-party data files**. Every program under `check/` and every JSON input or recorded digest in this edition was written or generated within this project by `bigjokker` with AI assistance (see Section 10 of the paper and [PROVENANCE.md](PROVENANCE.md)).

## Included

| Material | Where | Owner and licence |
| --- | --- | --- |
| Embedded font subsets: Latin Modern (`LMRoman`, `LMRomanCaps`, `LMMono`) | `paper/main.pdf` | GUST e-foundry; GUST Font License |
| Embedded font subsets: Computer Modern and AMS Type 1 fonts (`CMR`, `CMBX`, `CMMI`, `CMSY`, `CMEX`, `CMSS`, `MSAM`, `MSBM`) | `paper/main.pdf` | American Mathematical Society; SIL Open Font License 1.1 |
| Licence texts | `LICENSES/MIT.txt`, `LICENSES/CC-BY-4.0.txt` | MIT License template; Creative Commons Attribution 4.0 International legal code, reproduced unmodified |
| Cited published invariants and control parameters | `paper/main.tex`, `paper/main.pdf`, `check/refpack/covering.py`, `check/verify.py` | Each is explicitly attributed in the text and bibliography: e.g., the three rank-4 benchmark matrices of de Smit, Gornet, and Sutton (2010, Example 8.1) and the type-number counts of Luo and Zhou (2025, Table 3) |

## Needed or optional, not included

| Software | Used for | Licence |
| --- | --- | --- |
| Python 3.9+ and its standard library | Running `check/verify.py` and `check/regenerate_data.py` | Python Software Foundation License |
| Tectonic 0.17.0 (or another LaTeX engine) and the LaTeX classes/packages named in `paper/main.tex` (`amsart`, `geometry`, `amsmath`, `amssymb`, `amsthm`, `mathtools`, `booktabs`, `array`, `longtable`, `enumitem`, `hyperref`) | Rebuilding `paper/main.pdf` | MIT (Tectonic); LaTeX Project Public License (LaTeX classes and packages) |
| PARI/GP 2.17.3 (optional; not required by `check/`) | Running the four-line independent corroboration of `(A0, A1)` in Section 1.2 of the paper | GNU GPL |
| SageMath 10.9 (optional; not required by `check/`) | Used during internal preparation for independent cross-checks (`QuaternionAlgebra`, `Genus.mass()`, `CyclotomicField`, PARI bindings) | GNU GPL |

All cited mathematical works are listed in the bibliography of `paper/main.tex` and `paper/main.pdf`; none of them is reproduced in this archive.
