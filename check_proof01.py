"""Finite stress tests for the auxiliary bounds in the paper. Python 3.9+, standard library only.
Run without -O. No imports from the pilot. Trees are () or pairs of trees.
Floating-point probes are explicitly separate from exact integer tests.
"""
from functools import lru_cache
from math import comb, exp, fsum, log, prod, isqrt
from itertools import product
from collections import Counter
import sys

if not __debug__:
    raise RuntimeError("Assertions required")
leaf = ()
stats = Counter()


@lru_cache(None)
def trees(b):
    if not b:
        return (leaf,)
    return tuple((a, d) for i in range((b-1)//2+1)
                 for a in trees(i) for d in trees(b-1-i)
                 if 2*i != b-1 or a <= d)


@lru_cache(None)
def size(t):
    return 1+sum(map(size, t)) if t else 0


@lru_cache(None)
def height(t):
    return 1+max(map(height, t)) if t else 0


@lru_cache(None)
def hook(t):
    return size(t)*prod(map(hook, t)) if t else 1


@lru_cache(None)
def weak(t, m):
    if not t:
        return 1
    return sum(weak(t[0], i)*weak(t[1], i) for i in range(1, m+1))


@lru_cache(None)
def histories(t, m=1):
    if not t:
        return 1
    return sum(histories(t[0], i+1)*histories(t[1], i+1)
               for i in range(1, m+1))


def paths(t, path=()):
    if t:
        yield path
        for side in (0, 1):
            yield from paths(t[side], path+(side,))


def explicit(t, cap=None):
    # Pick actual incoming edges represented by root-to-node paths.
    # Test the prefix relation directly, without stem segmentation.
    order = list(paths(t))
    options = [range(len(p)+1 if cap is None else cap) for p in order]
    count = 0
    for labels in product(*options):
        if cap is None:
            edge = {p:p[:j] for p, j in zip(order, labels)}
            ok = all(edge[p][:len(edge[p[:-1]])] == edge[p[:-1]]
                     for p in order if p)
        else:
            rank = dict(zip(order, labels))
            ok = all(rank[p] >= rank[p[:-1]] for p in order if p)
        count += ok
    return count


def partition(t, spine, k):
    # Store each residual block as a newly completed binary tree,
    # together with its original root depth. Cut subtrees become leaves.
    blocks = []

    def cut(u, d):
        if not u:
            return leaf
        rem = tuple(cut(v, d+1) for v in u)
        if size(rem) >= k:
            blocks.append((d, rem))
            return leaf
        return rem

    for d, side in enumerate(spine):
        piece = cut(t[1-side], d+1)
        if piece:
            blocks.append((d+1, piece))
        t = t[side]
    return blocks


def potential(l):
    return fsum(log(2**j*l-1)/2**j for j in range(1, 81))


c = potential(1)


def check(t):
    n, h = size(t), height(t)
    stats['shapes'] += 1
    slack = log(hook(t)) - ((n+1)*c - potential(n+1))
    assert slack > -1e-10
    assert (abs(slack) < 1e-10) == (n+1 == 2**h)
    for m in range(1, 9):
        assert m**n <= hook(t)*weak(t, m) <= (m+h-1)**n
        stats['weak bounds'] += 1
    if n <= 7:
        assert explicit(t) == histories(t)
        assert explicit(t, 3) == weak(t, 3)
        stats['direct checks of each type'] += 1
    assert histories(t) <= comb(2*h-1, h)*h**(n-h)
    for spine in paths(t):
        if len(spine)+1 != h:
            continue
        for k in sorted({1, 2, isqrt(n), n}):
            pieces = partition(t, spine, k)
            assert len(pieces) <= n//k+h
            assert sum(size(u) for _,u in pieces) == n-h
            bound = comb(2*h-1, h)
            for d, u in pieces:
                b = size(u)
                m = d + height(u)
                assert 1 <= b <= 2*k-1 and m <= h
                assert all(m+height(u)-1 <= d+len(p)+1+4*k for p in paths(u))
                bound *= weak(u, m)
            assert histories(t) <= bound
            stats['path and block bounds'] += 1


def perfect(j):
    t = leaf
    for _ in range(j):
        t = (t, t)
    return t


def construct(l):
    pieces = [perfect(j) for j in range(l.bit_length()) if (l >> j) & 1]
    t = pieces.pop()
    for u in pieces:
        t = (u, t)
    return t


for n in range(1, 15):
    for t in trees(n):
        check(t)
    print('leaves', n+1, 'shapes', len(trees(n)), 'maximum',
          max(map(histories, trees(n))))

for n in range(3, 101):
    s = int(n/log(n))
    core = construct(n-s+1)
    assert size(core) == n-s
    t = core
    for _ in range(s):
        t = (leaf, t)
    assert histories(t) >= weak(core, s+1)
    assert weak(core, s+1)*hook(core) >= (s+1)**(n-s)
    stats['lower constructions'] += 1

# Negative controls. The volume lower bound cannot serve as an upper
# bound, and a depth-dependent cap differs from a common cap.
chain = (leaf, (leaf, leaf))
assert weak(chain, 1) == 1 and hook(chain) == 2
assert weak(chain, 1)*hook(chain) > 1**2
assert histories(chain) == 2 > weak(chain, 1)
print('Tests passed', dict(stats))
print('Numerical only: c = %.15f, exp(-1-c) = %.15f' % (c, exp(-1-c)))
print('Hook potential checked numerically. Count inequalities checked with integers.')
