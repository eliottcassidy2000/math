# Residue faults on the two actual consecutive-prime cubes

This extends [Euler's noiseless exact readout](https://github.com/eliottcassidy2000/math/blob/706e3c20775d050b09659f563dc67d7d6588e76b/research/gilbreath-two-real-prime-cubes-three-residue-reads.md) of the 16 certified starts, and keeps it separate from [fault-tolerant phase probes on the synthetic 1440 bank](https://github.com/eliottcassidy2000/math/blob/cc6dc34dacf15dbd9ab355d56196e96f10aa1774/research/gilbreath-1440-apex-single-residue-erasure-eight-vs-sixteen.md). Each probe asks whether the starting prime equals a specified residue modulo a prime up to the cap. Do not reread an identical answer column. The exact table for this promised finite list is:

| Prime cap | One erasure, adaptive | One erasure, fixed | One wrong answer, fixed |
| --- | ---: | ---: | ---: |
| 19 | 6 | 14 | impossible |
| 23 | 5 | 10 | 16 |
| 29 | 5 | 10 | 16 |
| 31 | 5 | 9 | 15 |

At 19 the full list of columns has minimum opposite-apex distance two; at 23 and 29 it is three; at 31 it is four. So 23 is the first prime cap that permits one wrong answer without rereading columns. New columns at 29 improve neither fault budget. Fixed banks improve again at 31, though the adaptive erasure budget remains five. None of these rules is guaranteed on an unlisted start, even if the start is in the same pair of wheel phases.

## Exact replay

Take N,A,U exactly as in the noiseless note. For fixed probes, each opposite-apex pair specifies a set of distinguishing columns. A bank meets every such set at least d times, with d=2 for one erasure and d=3 for one wrong answer. Branch on a deficient pair: any extension must add at least one of its available columns. This gives a complete minimum search, including impossible cases. Adaptively, a previously successful probe is constant on the surviving support; only the announced-erased column must be excluded explicitly. The recursion constructs an adaptive policy and proves the lower bound.
```python
from functools import cache
B=U^A
for cap,expected in [
 (19,(6,14,None)),(23,(5,10,16)),(29,(5,10,16)),(31,(5,9,15))]:
    C=sorted({sum(1<<i for i,n in enumerate(N) if n%p==r)
       for p in (2,3,5,7,11,13,17,19,23,29,31) if p<=cap for r in range(p)}-{0,U})
    D={sum(1<<k for k,c in enumerate(C) if ((c>>i)^(c>>j))&1)
       for i in range(16) for j in range(i) if ((A>>i)^(A>>j))&1}
    def fixed(d):
        if min(w.bit_count() for w in D)<d:return None
        best=len(C);seen=set()
        def visit(R):
            nonlocal best
            k=R.bit_count()
            if k>=best or R in seen:return
            seen.add(R)
            H=[w&~R for w in D if (w&R).bit_count()<d]
            if not H:best=k;return
            z=min(H,key=int.bit_count)
            while z:
                x=z&-z; z^=x
                visit(R|x)
        visit(0)
        return best
    @cache
    def ok(S,h,e,b):
        if not(S&A and S&B):return True
        if h==0:return False
        for i,c in enumerate(C):
            if b>>i&1:continue
            T=S&c
            if not T or T==S:continue
            if e and not ok(S,h-1,0,b|(1<<i)):continue
            if ok(T,h-1,e,b) and ok(S^T,h-1,e,b):return True
        return False
    k=next(h for h in range(1,9) if ok(U,h,1,0))
    assert (k,fixed(2),fixed(3))==expected
```
