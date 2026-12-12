"""Usage: python3 audit_matching_histories.py /path/to/matching_histories.py
Checks all unordered tree shapes through 16 and direct branch assignments
through 10. Then reports the profile maxima through 40. Requires Python 3.9+.
"""
import sys,runpy,ast
if not __debug__: raise RuntimeError("Enable assertions")
from functools import lru_cache
maxima=runpy.run_path(sys.argv[1])['maxima']
from math import prod
@lru_cache(None)
def shapes(n):
 if n==1:return ((),)
 return tuple((a,b) for i in range(1,n//2+1) for a in shapes(i) for b in shapes(n-i) if 2*i<n or a<=b)
def direct(t):
 depths=[];parents=[]
 def visit(v,d,p):
  if not v:return
  i=len(depths);depths.append(d);parents.append(p)
  for c in v:visit(c,d+1,i)
 visit(t,0,-1)
 def walk(x):
  i=len(x)
  if i==len(depths):return 1
  return sum(walk(x+[j]) for j in range(x[parents[i]] if i else 0,depths[i]+1))
 return walk([])
@lru_cache(None)
def val(t,m):
 return 1 if not t else sum(prod(val(c,i+1) for c in t) for i in range(1,m+1))
for n,v,t in maxima(16):
 a=[val(s,1) for s in shapes(n)]
 if n<=10: assert a==[direct(s) for s in shapes(n)]
 assert max(a)==v
 print(n,len(a),v,a.count(v))

def height(t):
 return 1+max(map(height,t)) if t else 0
for n,v,t in maxima(40):
 tree=ast.literal_eval(t.replace('x','()'))
 assert val(tree,1)==v
 print(n,v,height(tree),t)
