# Period 37: the cost of an unlabelled Frobenius frame

The [two perfect quadrilateral bag gauges](https://github.com/eliottcassidy2000/math/blob/f8b687fee1c2a6eb9227db07d3303b773c71391e/research/heraclitus-period37-quadrilateral-sheet-gauge-location.md) are exchanged by Frobenius. Here the instrument reads **one** of them, the same for all four edges, but does not tell the decoder which. Colors and color names are trusted. This is neither a local sheet slip nor the [ternary two-frame measurement](https://github.com/eliottcassidy2000/math/blob/72a61804f39c7948487c02493c5d5d730c1a40e3/research/gilbreath-period37-frobenius-unordered-ternary-frame.md). It is the finite analogue of forgetting descent data while retaining a local frame.

Among the 486 two-candidate color bags, the quotient distances are 0 for **72**, 1 for **144**, and 2 for **270**. Each distance is the minimum over the four ways of choosing the frame in the two candidate worlds. The two same-frame distance spectra are both `(0,90,333,54,9)` for distances 0 through 4. The two cross-frame spectra, with the candidate enumeration below, are `(32,62,285,82,25)` and `(40,64,273,80,29)`. The 72 collisions have 36 distinct vertex-symmetric-difference masks. All preserve cycle lift type. Having the frame label as a trusted bit would remove those clean collisions; having just the lift type would not.

| Allowed fault on the signs or membership reads | Required distance | Minimum fixed membership reads | Number of minimizing banks |
|---|---:|---:|---:|
| None | 1 | 6 | 18 |
| One flagged erasure | 2 | 11 | 72 |
| One wrong bit | 3 | 15 | 18 |
| One wrong bit and one flagged erasure | 4 | 18 | 1 |

The clean and one-wrong optimal banks each form one Frobenius orbit; the one-erasure banks form four orbits of length 18. The only Frobenius-invariant fixed subset of named vertices that repairs the ambiguity is the full set: multiplication by 2 on antipodal indices is an 18-cycle. A clean *adaptive* membership read needs only one vertex, chosen after seeing which two locations remain.

Pooled binary membership measurements give another distinction. **Two** fixed XORs suffice for clean recovery: pool vertices `{1,2,4}` and `{5,8,16}`. One XOR cannot suffice. In the mask numbering with vertex v at bit v−1, the seven collision masks `16406,225,12305,66818,69704,9228,16800` XOR to zero. A single linear measurement would have to send each mask to 1, which contradicts their odd relation. This obstruction is for a fixed *linear* query of vertex membership, not a trusted phase label or an adaptive query.

## Derivation and replay

For the two candidates let A[c], B[c] be color c's endpoint mask and native sign. In frames u and v, the two reported signs disagree exactly when
`A[c].sign XOR B[c].sign XOR parity(A[c].mask & u) XOR parity(B[c].mask & v) = 1`.
Take the minimum Hamming distance over (u,v) in the square of the two-frame orbit. Membership tests add the same distance in every frame pair, namely the number of selected vertices in the symmetric difference. Hence a bank succeeds exactly when the sum is at least 2e+h+1 for every candidate pair (e erroneous and h flagged-erased binary reports). If the distance is smaller, take a closest pair of allowed reports, erase up to h differing positions and split the rest of the disagreements between two error patterns. The decoder needs only the location, not the frame.

Append to the [original field, coloring and quadrilateral enumeration](https://github.com/eliottcassidy2000/math/blob/2d37a9cdbb32239a81bd40692a43c0efab63d7e8/research/heraclitus-period37-quadrilateral-sheet-gauge-location.md), after filling unordered D and before its same-type filter:

```python
from collections import Counter
G=(70844,105457)
cross=[]
R=[]
for F in D.values():
    if len(F)==1: continue
    (v,A,p),(w,B,q)=F
    assert set(A)==set(B) and len(A)==4
    ds=[sum(x^y^((a&i).bit_count()%2)^((b&j).bit_count()%2)
            for (a,x),(b,y) in [(A[c],B[c]) for c in A])
        for i,j in [(G[0],G[0]),(G[1],G[1]),(G[0],G[1]),(G[1],G[0])]]
    d=min(ds)
    if d==0: assert p==q
    cross.append(ds)
    R.append((d,mask(v)^mask(w)))
assert [Counter(col) for col in zip(*cross)] == [
    {1:90,2:333,3:54,4:9},{1:90,2:333,3:54,4:9},
    {0:32,1:62,2:285,3:82,4:25},{0:40,1:64,2:273,3:80,4:29}]
assert Counter(d for d,m in R)=={0:72,1:144,2:270}
Z={m for d,m in R if d==0}
assert len(Z)==36
J=[16406,225,12305,66818,69704,9228,16800]
from functools import reduce
from operator import xor
assert set(J)<=Z and reduce(xor,J)==0
assert all(any((m&b).bit_count()%2 for b in (11,32912)) for m in Z)
def fro(b):
    return sum(1<<(min(2*v,37-2*v)-1) for v in range(1,19)
               if b&(1<<(v-1)))
for D0,k,n,orbits in [(1,6,18,[18]),(2,11,72,[18]*4),
                        (3,15,18,[18]),(4,18,1,[1])]:
    demand={(m,D0-d) for d,m in R if d<D0}
    for w in range(k+1):
        W={b for I in combinations(range(1,19),w) for b in [mask(I)]
              if all((b&m).bit_count()>=i for m,i in demand)}
        if W: break
    assert (w,len(W))==(k,n)
    seen=[]
    while W:
        a=next(iter(W)); b=a; t=0
        while True:
            W.remove(b); t+=1; b=fro(b)
            if b==a: break
        seen.append(t)
    assert sorted(seen)==orbits
```

The census uses the original 146,880 signed quadrilaterals. For a transfer back to Gilbreath, a local residue clock may record information invariant under the frame action, but neither adding the frame bit nor recovering the full auxiliary location reconstructs actual consecutive prime gaps or proves the rooted ceiling.
