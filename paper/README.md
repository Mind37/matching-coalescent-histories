# Sharp asymptotics and stability for the maximum number of matching coalescent histories

The editable source is [matching-histories.md](matching-histories.md). The [PDF](matching-histories.pdf) and
[standalone LaTeX](matching-histories.tex) are generated from it. The figure uses TikZ and is embedded in the source.

## Build

With Pandoc and Tectonic installed, run `sh build.sh` in this folder. This regenerates the LaTeX and PDF. The first
run of Tectonic can require access to its TeX package bundle. The generated LaTeX also compiles directly with
XeLaTeX, with repeated passes to resolve internal references.

## Reproduce the finite checks

Use Python 3.9 or later with assertions enabled. The programs use the standard library. From this folder:

~~~sh
python3 ../audit_matching_histories.py ../matching_histories.py > /tmp/matching-histories-audit.txt
diff ../audit.txt /tmp/matching-histories-audit.txt
python3 check_blocks.py
~~~

The first 15 lines of the audit give the size, number of shapes, maximum and number of maximizing shapes for 2
through 16 leaves. Direct branch assignments are checked through 10. The last 39 lines give size, maximum, height and
one witness for 2 through 40 leaves. Table 1 adds the empty one-leaf history. The audit script calls the pilot with
a target of 40; the pilot run on its own defaults to 24.

The block checker runs `../check_proof01.py`, then adds checks for the depth sums, distinct residual depths and
inequalities preceding (10). Its expected last line is `Additional depth checks passed: 58973`. The checks are
finite diagnostics; the asymptotic proof stands on its own.
