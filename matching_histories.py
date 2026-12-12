"""Exact pilot for matching coalescent histories of rooted binary trees.

One lineage per species, gene and species trees identical. H(T,m) counts
histories with the stem edge split into m segments. If the root event
uses segment i (counted from the bottom), each child can use its own
incoming edge plus the first i stem segments. Hence
H(T,m) = sum over i=1..m of H(left,i+1)*H(right,i+1).
A leaf has one empty history. A subtree with n leaves can be at depth
at most N-n, so only m=1,...,N-n+1 is needed. Products and prefix sums
preserve componentwise order. Discarding dominated profiles preserves
the maximum, but need not preserve every tied tree. Output one witness.
See Rosenberg (2007) and Disanto & Rosenberg, arXiv:1503.03560.
"""
from itertools import accumulate

def maxima(N):
    fronts={1:[((1,)*N,'x')]}
    for n in range(2,N+1):
        candidates={}
        for i in range(1,n//2+1):
            for a,s in fronts[i]:
                for b,t in fronts[n-i]:
                    v=tuple(accumulate(a[j+1]*b[j+1] for j in range(N-n+1)))
                    candidates[v]=f'({s},{t})'
        kept=[]
        for v in sorted(candidates,reverse=True):
            if not any(all(x>=y for x,y in zip(u,v)) for u,_ in kept):
                kept.append((v,candidates[v]))
        fronts[n]=kept
        yield n,kept[0][0][0],kept[0][1]

if __name__=='__main__':
    for n,count,tree in maxima(24):
        print(n,count,tree)
