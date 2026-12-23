# Adaptive Fano root reconstruction must read child-sensitive bits

23 Dec 2026. A concrete separation between information *about the target* and information *needed to certify the target*. Extends [adaptive Fano fault ladder 3,6,9](https://github.com/eliottcassidy2000/math/commit/7f7731f1d2a8584bffafb90efed825a185ccb13e).

In the one-face Fano repair, fix deletion 013, Q={0,1,3,6}, L={2,4,5}. The eight root stars each have four states. Nine physical pair coordinates (edges internal to Q or internal to L) are invariant within every star; twelve cross edges Q x L are child-sensitive. The target is only the eight-root label, not the child.

The stable root projections on the nine internal edges (lex pair order) are masks
    367,144,379,132,491,20,500,11.
Their pair distance histogram is 2:6,4:6,5:6,7:6,9:4. In particular a stable-only observer cannot correct even one lie, regardless of its adaptive strategy; a pair of target states at distance2 has intersecting radius-one response sets. The fine mutable bits that look irrelevant in the noiseless projection are essential exactly when certifying a corrupted read.

**Theorem.** Among optimal-depth adaptive no-reread procedures for identifying the root, the minimum worst-case count of mutable-coordinate reads is
    0 lies, depth3: 0 (obvious stable parity projection);
    1 lie, depth6: exactly 2 mutable reads;
    2 lies, depth9: exactly 5 mutable reads.
Thus optimal fault correction requires child-sensitive reads, even though the returned answer never discloses the child.

The simple pair-distance lower gives at least 2e-1 mutable reads: choose root states at stable distance2, and if a decision path uses at most k mutable coordinates, the total number of queried differences is <=2+k. If <=2e an adversary can balance its disagreements with both states throughout (at each differing query, charge the state with fewer used lies), yielding a common transcript. The exact decision recurrence below improves that necessary count from 1 to2 and from3 to5 at the sphere-optimal depths.

## Exact budgeted decision recursion

Keep the fine candidate sets A_i by exact consumed lies as in the previous proof, and append an integer mutable budget k. For each unread raw coordinate j, charge cost1 iff it crosses Q,L. Only test j if cost<=k. In both answer successors subtract that cost. The terminal condition still depends on root identity only. Use the same safe volume prune: for each root separately use a candidate with least spent lies, then sum its remaining answer-ball volume.

Exact hosted replay at depth6: mutable budgets 0,1 fail and 2 works. At depth9: budgets 0..4 fail and 5 works. The hardest failed search (depth9, mutable budget3) visited 184,006 nonterminal memo states in the volume-pruned search; at budget5 a successful certificate needed only 6,641. Thus the impossibility is a global read-budget phenomenon rather than a missing explicit construction.

```python
from itertools import combinations
from functools import lru_cache
from math import comb
E=list(combinations(range(7),2)); I={e:i for i,e in enumerate(E)}
Q={0,1,3,6}; L={2,4,5}
roots=[(1356005,0),(865415,1),(422541,3),(408880,6)]
S=[]
for x,a in roots:
    for y in (x,x^((1<<21)-1)):
        S.append([y]+[y^(1<<I[tuple(sorted((a,b)))]) for b in (2,4,5)])
V=sum(S,[]); mask=[sum((x>>j&1)<<i for i,x in enumerate(V)) for j in range(21)]
cost=[int(bool(set(e)&Q and set(e)&L)) for e in E]
FULL=(1<<32)-1; root=[15<<(4*i) for i in range(8)]
def prove(e,h0,k0):
    def score(A,h):
        s=r=0
        for m in root:
            for i,a in enumerate(A):
                if a&m:
                    r+=1
                    s+=sum(comb(h,j) for j in range(min(h,e-i)+1))
                    break
        return s,r
    @lru_cache(None)
    def win(A,used,h,k):
        s,r=score(A,h)
        if r<=1:return True
        if h==0 or s>1<<h:return False
        opts=[]
        for j,m in enumerate(mask):
            if used>>j&1 or cost[j]>k:continue
            succ=[]; valid=True; z=0
            for q in (0,1):
                M=m if q else FULL^m
                B=tuple((a&M)|(A[i-1]&~M if i else 0) for i,a in enumerate(A))
                v,_=score(B,h-1)
                if v>1<<(h-1):valid=False;break
                succ.append(B);z=max(z,v)
            if valid:opts.append((z,cost[j],j,succ))
        for _,c,j,(A0,A1) in sorted(opts):
            if win(A0,used|1<<j,h-1,k-c) and win(A1,used|1<<j,h-1,k-c):return True
        return False
    return win((FULL,)+(0,)*e,0,h0,k0)
assert not prove(1,6,1) and prove(1,6,2)
assert not prove(2,9,4) and prove(2,9,5)
```

These are exact resource-constrained results on the named Fano repair observer. The stable projection is sufficient for target identity but not sufficient for robust target certification. The child coordinates act as conditional repair information: retain a fine distinction only on branches where it is required, without upgrading the output to a full selector. This gives a literal finite model for the user's abstract verification/construction coupling.
