"""Check the depth accounting in the proof on every unordered shape through
15 leaves, for each longest path and several thresholds. Requires the
project's check_proof01.py in the parent directory, or supply its path.
Python 3.9+, assertions enabled. No floating-point comparisons added here.
"""
from pathlib import Path
from math import isqrt
from runpy import run_path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
source = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'check_proof01.py'
api = run_path(str(source))
trees, size, paths, height, partition = (api[x] for x in ('trees','size','paths','height','partition'))
tests = 0
for n in range(1,15):
    for tree in trees(n):
        h = height(tree)
        # Deficits multiplied by h to keep the tests exact.
        total = sum(h-1-len(v) for v in paths(tree))
        for path in paths(tree):
            if len(path)+1 != h:
                continue
            for k in sorted({1,2,isqrt(n),n}):
                seen = set()
                depth_sum = h*(h-1)//2
                for q, block in partition(tree,path,k):
                    b, a = size(block), height(block)
                    gap = sum(h-q-1-len(v) for v in paths(block))
                    depth_sum += gap
                    assert b*(q+2*a-2-h) <= -gap+4*k*b
                    if b < k:
                        assert 1 <= q < h and q not in seen
                        seen.add(q)
                        assert b*(h-q) <= gap + k*b
                        assert (1+b)*(h-q) <= 2*h+b*(h-q)
                assert depth_sum == total
                tests += 1
print("Additional depth checks passed:", tests)
