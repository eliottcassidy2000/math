# A sharp two-pin, one-carry Gilbreath witness at span 42

At four half-gaps, fix the span, all ordered prime-address residues mod 16, the complete half-gap triangle mod 8, and **two of the three interior relative addresses exactly**. The apex can still change by **8**, the smallest possible nonzero change. A single reversed comparison causes it. The least span under this one-reversal condition is **42**, even if only one interior address is required to be fixed.

Two actual consecutive-prime windows, in increasing order, are

    152041  152063  152077  152081  152083
    190537  190543  190573  190577  190579

The relative addresses are (0,22,36,40,42) and (0,6,36,40,42), so positions 2 and 3 are pinned and only position 1 moves. Both starts are 9 mod 16. The half-gap triangles are

       11  7  2  1         3  15  2  1
          4  5  1            12 13  1
             1 4                  1 12
               3                     11

With right-minus-left sign convention, the first comparison alone changes sign: −4 becomes +12. Its common output is 4 mod 8, so it is exactly the half-residue carry described in the [Rule 90 gate lemma](https://github.com/eliottcassidy2000/math/blob/79108dcbc0ac1a06c621083663aa819fad57cc76/research/gilbreath-rule90-half-residue-gate-carry.md). Its Pascal coefficient at the apex is 1. The odd-smaller signs therefore miss this change. The fixed-sign cancellation and its divisibility bound from the [fixed-span read analysis](https://github.com/eliottcassidy2000/math/blob/779d0434ed9596bf0d411fdc7f779c1a11b26990/research/gilbreath-fixed-span-rule90-sharp-next-bit-read-budget.md) do not apply after admitting this one reversed gate. Pinning all three interior relative addresses would of course pin every half-gap.

## Minimal span, with exact replay

Put S=span/2. All five odd prime positions have relative addresses (0,2a,2b,2c,2S) with 0<a<b<c<S. Group these triples by their residues mod 8 and the complete triangle mod 8. Test pairs with at least one common interior address, apex difference 8, and exactly one reversed sign (including zeros in the sign chart). At S=4,...,15 there are no such pairs even over positive integer half-gaps. At S=16,...,20 there are respectively 2,4,10,10,12 pairs; each fails the admissibility test mod 3 in at least one window. The only odd-prime windows starting at or below 3 start at 3, with span 10. Thus the mod-3 veto excludes all shorter prime windows. At S=21 two pairs survive the mod-3 and mod-5 tests, and the two displayed windows realize one of them. Trial division of every integer in each closed interval verifies consecutivity.

```python
from math import isqrt
from itertools import combinations
from collections import defaultdict

def data(g):
    rows, signs = list(g), []
    while len(g)>1:
        diff = [y-x for x,y in zip(g,g[1:])]
        signs += [(x>0)-(x<0) for x in diff]
        g = [abs(x) for x in diff]
        rows += g
    return rows,signs

def count(S):
    groups=defaultdict(list)
    pairs=live3=live5=0
    for a,b,c in combinations(range(1,S),3):
        A=(0,2*a,2*b,2*c,2*S)
        rows,sg=data([a,b-a,c-b,S-c])
        key=tuple(x%8 for x in (a,b,c,*rows))
        for B,R,sign in groups[key]:
            j=[j for j in range(6) if sg[j]!=sign[j]]
            if (not any(A[i]==B[i] for i in (1,2,3))
                or abs(rows[-1]-R[-1])!=8 or len(j)!=1
                or sg[j[0]]*sign[j[0]]!=-1 or rows[4+j[0]]%8!=4):
                continue
            pairs+=1
            if all(len({x%3 for x in W})<3 for W in (A,B)):
                live3+=1
                live5+=all(len({x%5 for x in W})<5 for W in (A,B))
        groups[key].append((A,rows,sg))
    return pairs,live3,live5

assert all(count(S)==(0,0,0) for S in range(4,16))
assert [count(S) for S in range(16,22)] == [
    (2,0,0),(4,0,0),(10,0,0),(10,0,0),(12,0,0),(20,2,2)]
def prime(x):
    return x>=2 and all(x%p for p in range(2,isqrt(x)+1))
windows=[]
for a,b in [(152041,152083),(190537,190579)]:
    windows.append([x for x in range(a,b+1) if prime(x)])
assert windows==[[152041,152063,152077,152081,152083],
                 [190537,190543,190573,190577,190579]]
```

This solves the marked interior-window test, not the prime-2 wall. In particular it gives no evidence of an apex other than 1 on the leading wall.
