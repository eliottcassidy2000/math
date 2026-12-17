# The inverse affine frontier: minimum area at an exact Mondrian gap

The [marked-area frontier](https://github.com/eliottcassidy2000/math/blob/3dd232bb893c9023e99db6f252c5bb3a2e96f1ca/research/mondrian-bezout-frontier-prescribed-prime-valuations.md) fixes a budget and minimizes relative mismatch. Here fix a signed difference exactly and minimize area. For a primitive W×H template, use W=gU, H=gV, gcd(U,V)=1. A normalized signed gap is d=Ua−Vb.

**Eventual exact law.** For d>0 and no valuation marks, let b0 be the unique element of [1,U] with Vb0≡−d mod U. With the collision test suspended, the minimum area is exactly WH/U·(b0*d+V*b0²): a=(d+Vb)/U is increasing in b. For negative d interchange axes. This formula holds even with the collision test for all but finitely many d; it is linear on each residue class. Indeed, at a forbidden slope a/b=r, we have d=b0(Ur−V) at the unconstrained minimizer, and b0 takes only finitely many values. With finitely many exact valuation marks, put K=product over marked p of p^(1+max(alpha_p,beta_p)). For positive d the admissible residues of b, and their minimum, are periodic in d modulo UK, since adding UK to d adds K to a. The least positive admissible b is at most UK: subtracting UK from a larger b preserves all marks and the integrality of a, which is positive when d,b>0. Thus the same argument gives an eventual linear quasipolynomial also with marks (on the feasible residue classes). No claim about globally different templates.

**Sharp unmarked collision census for the 24-tile template.** Use the [pinned coordinate list](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv), whose primitive frame has W=16128, H=6600, g=24, A=4435200, U=672, V=275. Positive d has exactly 7200 exceptions to the least-area formula, last at d=2446400. Negative d has exactly 5240, last in magnitude 2928256. “Exception” means the smallest arithmetic scale is geometrically invalid because a square tile or rotated duplicate is present. All exceptions have a strict realization farther along the same progression.

The most persistent positive exception is unique: d=61600 loses four consecutive scales. The first has a square tile (19), the next has rotated pairs (17,23) and (20,22), the third and fourth have pairs (20,23) and (8,23), respectively. The first strict solution is (1375,3136). On the negative side at most three successive scales fail, attained exactly at |d|=49280,160160,172480. The two last exceptions in magnitude come from square tiles: tile 1 on the positive side and tile 3 on the negative side.

**Complete finite replay.** Every blocked first scale is obtained by choosing the smaller multiplier from its entire residue interval, then solving the collision equation a*w_i*w_j=b*A (including i=j) for the other multiplier. Thus the following is exhaustive without a truncation sweep over gap values.

```python
from collections import Counter
from itertools import combinations_with_replacement
w = [768,1280,14080,1408,12672,1584,11088,1848,7700,1540,5775,1925,4200,1575,1920,6720,1680,3465,2688,1792,2240,5040,5376,8960]
U,V,A = 672,275,4435200
P = {x*y for x,y in combinations_with_replacement(w,2)}
for s in (1,-1):
    rows = {}
    for z in P:
        for b0 in range(1,(U if s>0 else V)+1):
            n,q = (b0*A,z) if s>0 else (b0*z,A)
            if n%q:
                continue
            a,b = (n//q,b0) if s>0 else (b0,n//q)
            d = s*(U*a-V*b)
            if d>0:
                assert d not in rows or rows[d]==(a,b)
                rows[d] = a,b
    tally = Counter()
    hardest = []
    for d,(a,b) in sorted(rows.items()):
        t = 0
        while (b*A)%a==0 and (b*A)//a in P:
            t += 1
            a += V
            b += U
        tally[t] += 1
        hardest.append((t,d))
    if s>0:
        assert (len(rows),max(rows),dict(tally)) == (7200,2446400,{1:7116,2:79,3:4,4:1})
        assert [d for t,d in hardest if t==4] == [61600]
    else:
        assert (len(rows),max(rows),dict(tally)) == (5240,2928256,{1:5158,2:79,3:3})
        assert [d for t,d in hardest if t==3] == [49280,160160,172480]
```
