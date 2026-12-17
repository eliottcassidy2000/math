# Mixed-fault terminal audit: the 69-row frontier through distance six

Keep the [69 marked survivor rows and Fermat-base-2 rejection masks](https://github.com/eliottcassidy2000/math/blob/43d8f1f24ca8b7565401fca48fba008cb27f0405/research/gilbreath-five-three-free-tail-cores-through-1e16.md) fixed. For a row with seed n, an offset counts only if it is wanted on the marked core and 2^(n+d−1) is not 1 modulo n+d. An address can be installed in the fixed bank even if not wanted on another core, but then cannot supply a rejection on that core. No sieve, core registration or fold-first-hit hypothesis changes.

| Arbitrary wrong bits / flagged erasures | Required true failures per row | Full Pareto frontier (addresses, last offset) |
|---|---:|---|
| 1 / 1 | 4 | (12, 512) |
| 2 / 0 | 5 | (15, 572), (16, 516) |
| 2 / 1 | 6 | (19, 752), (20, 750) |

For clarity, the two-lie budget uncovers a real tradeoff: paying for one more address moves the final read from 572 to 516. At four required failures, no tradeoff remains: an optimal-size bank already attains the absolute earliest last offset. At six, the extra address moves only from 752 to 750.

For t unknown wrong reports and s known erasures, two truth vectors at distance d remain distinguishable for all fault locations exactly when d>2t+s. The all-pass vector is zero, so a bank must hit each published failure mask at least 2t+s+1 times. The smallest possible endpoint with unlimited reads is the maximum across rows of their (2t+s+1)th failure. At distances 4, 5, 6 these endpoint floors are 512, 516, 750. The bank attaining a floor and the exclusion of an intermediate budget are separate tests.

## Exact replay

Take `A` from the pinned 69-row source, namely its `OLD.concat(audit(U,R).map(x=>x[2]))`. No initial sieve rerun is needed for this conditional result. With this A placed above the Python below, the checks reproduce every feasible bank and infeasible size/endpoint combination needed for the table.

```python
from functools import lru_cache
cases=[(4,11,2000,0),(4,12,511,0),(4,12,512,1),
       (5,14,2000,0),(5,15,571,0),(5,15,572,1),(5,16,515,0),(5,16,516,1),
       (6,18,2000,0),(6,19,751,0),(6,19,752,1),(6,20,749,0),(6,20,750,1)]
# A is the 69-row array prescribed in the source.
D=sorted(set(sum(A,[]))); I={v:i for i,v in enumerate(D)}
R=[sum(1<<I[v] for v in row) for row in A]
def solve(k,budget,cap):
 @lru_cache(None)
 def go(on,free,b):
  live=[]
  for r in R:
   need=k-(on&r).bit_count()
   if need<=0: continue
   q=r&free; n=q.bit_count()
   if need>n or need>b: return None
   if need==n: return go(on|q,free^q,b-need)
   live.append((q,need))
  if not live: return on
  for order in [live,list(reversed(live))]:
   occupied=cost=0
   for q,need in order:
    if not (occupied&q): occupied|=q; cost+=need
   if cost>b: return None
  from math import comb
  q,h=min(live,key=lambda a:comb(a[0].bit_count(),a[1]))
  def choose(q,n,on1,free1):
   if n==0: return go(on1,free1,b-h)
   while q.bit_count()>=n:
    x=q&-q;q^=x;free1^=x
    z=choose(q,n-1,on1|x,free1)
    if z is not None: return z
   return None
  return choose(q,h,on,free)
 z=go(0,sum(1<<j for j,d in enumerate(D) if d<=cap),budget)
 return None if z is None else [d for j,d in enumerate(D) if z>>j&1]
for k,b,m,want in cases:
 ans=solve(k,b,m)
 assert (ans is not None)==bool(want)
 if ans is not None:
  assert len(ans)<=b and max(ans)<=m and all(len(set(ans)&set(row))>=k for row in A)
 print(k,b,m,ans)
```

The branch chooses an unsatisfied row and enumerates the first h eligible addresses the final bank selects in it. Candidates skipped before those first h cannot be used later in that branch. The only extra lower bound adds demands of rows with disjoint available sets. These are safe even when two different branch paths produce the same bank. The exact search was independently replayed in Python and C++; the underlying sieve survivor lists were inherited. This prices a fixed terminal audit against a hypothetical all-pass vector, not the time of a Gilbreath fold violation or a new prime occurrence bound.
