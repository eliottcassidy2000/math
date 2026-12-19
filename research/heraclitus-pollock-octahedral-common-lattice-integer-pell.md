# A genuinely integral common-lattice octahedral Pollock family

The [reserved-triple FCC family](https://github.com/eliottcassidy2000/math/blob/d311dc041e27bc05f63276c9fa127399558a13f4/research/nemenyi-pollock-octahedral-nonpaired-five-cube-pell.md) realizes targets 5m³ with seven distinct positive octahedral summands, reserving m−1,m,m+1 and taking the four remaining indices as m+(±A±B±C)/2 with an even number of minus signs. The [common FCC/BCC local gate](https://github.com/eliottcassidy2000/math/blob/1ba9f7903634afc7f13d5c7182ef5af95a9e582a/research/hardy-pollock-pinned-cubes-ternary-register-no-vieta.md#the-octahedral-counterpart-freezes-at-2-rather-than-3) is not by itself an integer representation. Here are infinitely many actual positive distinct solutions in the **common lattice**, where A,B,C are all even, and the smallest root under these conditions is **m=160**. No arbitrary-target claim follows.

## Exact family

The pinned equation is 6m(A²+B²+C²)+6ABC=m(m²−19). Take
```
m=8K, (A,B,C)=(U+30,U−30,K).
```
The equation reduces to 232K²−51U²=40576. Start from (K,U)=(20,32), and apply
```
(K,U) ↦ (4351K+2040U, 9280K+4351U).
```
That map comes from 4351²−(232·51)40²=1 and preserves the norm. K and U remain even, so all three coordinates stay in the common lattice. It gives seven indices
```
17K/2+U, 15K/2+30, 15K/2−30, 17K/2−U, 8K−1, 8K, 8K+1.
```
The first sorted set is (120,138,159,160,161,180,202); the sum of their octahedral values is 20,480,000=5·160³. Once K>62, the positive branch has 1.6K<U<3K from the norm and K>62, so the four flexible indices and three anchors are in strict order:
```
17K/2+U > 8K+1 > 8K > 8K−1 > 15K/2+30 > 15K/2−30 > 17K/2−U > 0.
```
The first step already has K=152300; all later K increase. Since the old invariant v₂(ABC)=v₂(m)−1 also holds for this branch, none of the coordinate Vieta moves is integral. This family achieves common-lattice existence by changing the fixed ratio from the previous construction, not by an integral coordinate walk from the previously known point.

## Exact minimum under the chart's conditions

Every common-lattice solution in this pinned chart must have 16|m: the mod-4 index-sum lock forces 4|m, and the displayed equation then gives v₂(ABC)=v₂(m)−1; all-even coordinates imply v₂(ABC)≥3. Also each of A,B,C is the sum of a pair of the four flexible offsets from m. Positivity of each pair's indices bounds that sum below by 2−2m, and the complementary pair bounds it above by 2m−2. Signed permutations with an even number of sign changes preserve the multiset of four indices. Accordingly sort the three absolute values as A≥B≥|C|, keep A,B positive, and put the product's sign on C. The zero-product case was excluded by the mod-4 lock.

For fixed A,B, and sign s of C, the equation is a quadratic in |C|. The exact replay exhausts all allowable pairs up to the first success. At m=144 the only canonical integral candidate inside the necessary coordinate cap fails positivity or distinctness; at m=160 the one canonical candidate works. Both the parity restriction and the distinctness check are integral, not local.

```python
from math import isqrt
out=[]
for m in range(16,161,16):
    candidates=set()
    for A in range(2,2*m,2):
        for B in range(2,A+1,2):
            for s in (-1,1):
                a,b,c=6*m,6*s*A*B,6*m*(A*A+B*B)-m*(m*m-19)
                D=b*b-4*a*c
                if D<0: continue
                d=isqrt(D)
                if d*d!=D: continue
                for h in {-d,d}:
                    if (-b+h)%(2*a): continue
                    z=(-b+h)//(2*a)
                    if not 2<=z<=B or z%2: continue
                    C=s*z
                    indices=(m+(A+B+C)//2,m+(A-B-C)//2,
                         m+(-A+B-C)//2,m+(-A-B+C)//2,m-1,m,m+1)
                    if min(indices)>0 and len(set(indices))==7:
                        candidates.add(tuple(sorted(indices)))
    if candidates: out.append((m,candidates))
assert out==[(160,{(120,138,159,160,161,180,202)})]
```

This is a second fixed-ratio Pell family, not a repair for every root passing the local gate. The gate at 16 explains exactly which roots deserve a common-lattice search; the Pell identity supplies a sparse constructive answer.
