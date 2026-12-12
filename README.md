# Sharp asymptotics and stability for the maximum number of matching coalescent histories

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25130018.svg)](https://doi.org/10.5281/zenodo.25130018)

Archived at Zenodo: [10.5281/zenodo.25130018](https://doi.org/10.5281/zenodo.25130018) always resolves to the latest
version.
- **Version 1.0.1** adds this DOI to the paper; the code is unchanged.
- **Version 1.0.0** is [10.5281/zenodo.25130019](https://doi.org/10.5281/zenodo.25130019).

A *matching coalescent history* places each merger of a gene tree on a branch of a species tree with the same
topology: on the branch just above the corresponding split, or on an earlier ancestral branch. Rosenberg
([J. Comput. Biol. 14 (2007)](https://doi.org/10.1089/cmb.2006.0109)) gave the recursion for counting them, and
the largest count over rooted binary trees with n leaves, M(n), is OEIS
[A306422](https://oeis.org/A306422). Caterpillars give Catalan growth and Disanto and Rosenberg's lodgepoles
double-factorial growth; they asked whether other families grow faster.

This repository holds the paper [`paper/matching-histories.pdf`](paper/matching-histories.pdf) and the programs
behind its finite computations. The results:

- **Theorem 1 (maximum).** log M(n) = n log n − n log log n − (1 + c) n + n log log n / log n + O(n / log n), where
  c = Σ_{j≥1} 2^{−j} log(2^j − 1) = 0.945755…, the heap constant of Gonnet and Munro. So
  M(n)^{1/n} log n / n → e^{−1−c} = 0.142879…
- **The extremal shape.** A chain of about n / log n single-leaf attachments above a growing, nearly balanced
  subtree attains the bound, and grows faster than the lodgepole family.
- **Theorem 2 (stability).** Every tree within o(n) of the maximum on the log scale has height ~ n / log n, and all
  but a vanishing fraction of its internal vertices lie at depth at least (1 − ε) times the height.
- **Transfer systems.** Through the bijection of Fargo, Hazel and Platt, the same maximum and stability hold for
  transfer systems on binary tree posets.
- **Exact maxima through 40 leaves** (Table 1), checked against every tree shape through 16 leaves and by direct
  enumeration of branch assignments through 10.

The asymptotic theorems are proved in the paper and do not depend on the computations.

## Run it

Python 3.9 or later, standard library only, with assertions enabled (do not use `-O`).

```
python3 matching_histories.py                                      # profile search; maxima through 24 leaves
python3 audit_matching_histories.py matching_histories.py > out.txt
diff audit.txt out.txt                                             # all shapes ≤ 16, assignments ≤ 10, maxima ≤ 40 (~1 s)
python3 check_proof01.py                                           # auxiliary bounds on small trees (~1 s); output in proof-checks.txt
python3 paper/check_blocks.py                                      # depth accounting of Lemma 5: 58,973 checks (~1 s)
paper/build.sh                                                     # pandoc and tectonic
```

The first 15 lines of `audit.txt` give, for 2 to 16 leaves, the number of shapes, the maximum and the number of
maximizing shapes. The last 39 give, for 2 to 40 leaves, the maximum, the height and one maximizing tree.

## Contents

| Path | What it is |
|---|---|
| `matching_histories.py` | The profile search: for each subtree size it keeps the vectors H(T, m) not dominated coordinatewise, which preserves the maximum. |
| `audit_matching_histories.py`, `audit.txt` | An independent recurrence over every unordered shape through 16 leaves, direct enumeration of branch assignments through 10, and a recount of each witness through 40; its saved output. |
| `check_proof01.py`, `proof-checks.txt` | Finite tests of the auxiliary bounds (Lemmas 3 and 4 and the block partition) on small trees; its output. |
| `paper/` | The paper: Markdown source, generated LaTeX and PDF, the build script and `check_blocks.py`. |

## License and citation

Code: MIT License (see `LICENSE`). The paper in `paper/` is © 2026 Bill Parker. It is included so the archive is
self-contained.

If you use this, please cite the paper and this archive (see `CITATION.cff`).
