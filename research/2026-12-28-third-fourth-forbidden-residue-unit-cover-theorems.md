# Third and fourth forbidden residues: unit numerator cover, exact tiling criteria, and composite tiles

The [doubling-cycle vertex cover law](https://github.com/eliottcassidy2000/each-problem/commit/1652693035ee9a400c1003898004f0a64c5742a3) concerns the unit numerator time bank at odd q, threshold strict >1/14. We extend exactly through both the ±3 and ±4 bands. Exclude any speed divisible by q (which would trivially block the entire bank). Other nonunit speeds are NOT discarded. The result concerns only unit numerator times a/q, not nonunit times or simultaneous coverage across all moduli.

## Multiplicative transfer

Write G=(Z/q)^*/{±1} and invert the unit numerator. For odd q prime to3 and k=floor(q/14) equal 3 or4, a unit speed label r covers just the inverse-numerator labels r,r/2,r/3 (and r/4 if k=4). A cover is equivalently a binary function f:G→{0,1} with
    f(g)+f(2g)+f(3g)≥1   (k=3),
or the analogous sum of four including f(4g) (k=4).
Let J=<2,3> in signed G, and ℓ=ord(2), t=ord(3 mod <2>), 3^t=2^s. Each J-coset has literal twisted grid coordinates g0·2^i3^j, 0≤i<ℓ,0≤j<t. For k=3 a row mask A_j forces the next row A_(j+1) to include every i for which neither i nor i+1 is selected in A_j; for k=4 require the next row to include i when none of i,i+1,i+2 is selected. At the final row use the twist A_t(i)=A_0(i+s). This is a finite min-plus transfer between row masks with vertex selection cost |A_j|, preserving all doubling/tripling contacts. For t=1 it is a cyclic single-row hyperedge register. All components multiply in their generating polynomials and add in optimum sizes.

## Exact all-modulus perfect-cover classification (unit k=3,4)

A perfect cover with |G|/k selected labels exists precisely under the corresponding explicit character test; it then has k choices per J-coset.

Proof. Equality in the sum of all k-term covering inequalities means every local sum equals one. On a coset identified with J, the Fourier transform of this linear equation shows that any nonconstant character in f's support must satisfy
    1+χ(2)+χ(3)=0, k=3;
    1+χ(2)+χ(2)^2+χ(3)=0, k=4.
For k=3, unit complex numbers force χ(2),χ(3) to be the two different primitive cubic roots. Since 2,3 generate J, there are exactly these two conjugate characters if either exists. Thus the binary f factors through the quotient J→Z/3 sending 2↦1,3↦−1, and density1/3 forces exactly one of the three classes selected. If the character does not exist f is constant1/3, impossible.

For k=4 put z=χ(2). Complex modulus gives |1+z+z²|=|1+2cos(arg z)|=1. Thus z=±i with χ(3)=−z, or z=−1 with χ(3)=−1. The two order-four solutions exist precisely when J→Z/4 sending 2↦1,3↦−1 exists. Their square is the remaining order-two solution. Then f factors through the four-class quotient, density1/4 selects exactly one class. If only the order-two character exists, f factors through two classes and cannot have binary density1/4. If none exists f is constant, again impossible. This proves the complete perfect-tiling classification independent of the numerical modulus band.

In the ±3 band, q49 alone among unit cases has a perfect cover (ord(2)=21, 3=2^17 in signed G, 17≡−1 mod3). At q43, |G|=21 is divisible by3 but ord(2)=7, so a cardinality-only perfect-tiling lower bound is not attainable. In the ±4 band q65 is another instructive obstruction: |G|=24 would permit six labels by cardinality, but 2^6=−1 mod65 (order six in G), forbidding the needed order-four character. No prime-to3 odd modulus in that band has a perfect four-tile cover.

## Composite nonunit tiles via the quotient, and exact matching polynomial for q51

If 3|q, a gcd-three residue v=3u with u a unit mod q/3 can hit ±3, even though it cannot hit ±1,±2,±4. Its coverage is exactly the full fiber of signed reduction G(q)→G(q/3) above the corresponding inverse-numerator label u (the same follows by taking ± as equivalent). The unit labels cover doubling pairs (k=3) or triples {g,2g,4g} (k=4). Other nonunit labels cannot hit the forbidden nonzero residues, since q is odd.

At q45 all four reduction fibers have size3; unit labels cover only two. A size4 perfect cover of 12 labels must use all four fibers, unique.

At q51 each nonunit tile has size2. The doubling graph consists of two 8-cycles, each projecting to a 4-cycle on G(17); the reduction fibers are antipodal pairs within these 8-cycles. Thus minimum size8 corresponds to a perfect matching in a disjoint union of two 8-vertex Möbius ladders (cycle plus four antipodal chords). Mark nonunit edges by z. A single ladder has exactly 2+4z²+z⁴ perfect matchings: zero chords means two alternating circular matchings; all four means one; exactly two must be one even and one odd chord, leaving a unique cycle-edge matching for each of the four choices. The whole polynomial is (2+4z²+z⁴)^2. This proves the 49 count and nonunit distribution 4,16,20,8,1 at 0,2,4,6,8 without enumeration.

At q57 in the fourth band, reduction fibers have size2 while unit tiles have size3. Size6 exactly tiles 18 labels with units only. The doubling cycles have lengths9,9; each cycle is tiled by consecutive triples in three ways, giving nine covers.

At q63, reduction fibers are size3, and the three doubling cycles of length6 project bijectively onto the unique length-six doubling cycle of G(21). Thus perfect-cover size6 corresponds to tiling a literal 3×6 periodic strip by horizontal consecutive triples and full vertical column triples. No vertical tiles: 3^3=27 choices. Six vertical tiles: one. Three vertical tiles: their complementary three columns must be consecutive to admit a horizontal triple in each row, giving six placements. Other numbers of vertical tiles impossible by each row's divisibility. Hence exactly34 covers, with nonunit counts polynomial 27+6z³+z⁶.

## Complete exact third and fourth bands

The remaining cases were exhaustively counted by exact set cover (a tiny search with branch-on-uncovered constraints), preserving nonunit tiles. Independent third-band counts match the other short circular transfer; fourth-band counts are new.

|q|signed unit labels|active signed speed labels|min distinct labels|#min masks|nonunit count distribution (count: number of masks)|exact states checked|
|--:|--:|--:|--:|--:|--|--:|
|43|21|21|9|308|0:308|5239|
|45|12|16|4|1|4:1|146|
|47|23|23|9|46|0:46|2591|
|49|21|21|7|3|0:3|610|
|51|16|24|8|49|0:4, 2:16, 4:20, 6:8, 8:1|847|
|53|26|26|11|624|0:624|28827|
|55|20|20|8|5|0:5|1706|
|57|18|27|6|9|0:9|200|
|59|29|29|8|29|0:29|2690|
|61|30|30|9|130|0:130|23944|
|63|18|24|6|34|0:27, 3:6, 6:1|406|
|65|24|24|8|855|0:855|12113|
|67|33|33|10|330|0:330|53500|
|69|22|33|8|143|0:99, 1:22, 2:22|4660|

Representative optimal masks:
* 43: {1,3,5,6,7,8,9,10,13}.
* 45: {3,6,12,21}.
* 47: {1,3,5,6,7,8,9,11,17}.
* 49: {1,6,8,13,15,20,22}.
* 51: {1,6,7,9,10,12,16,18}.
* 53: {1,6,8,9,10,12,13,14,16,19,22}.
* 55: {1,2,9,12,13,21,23,24}.
* 57: {1,7,8,11,20,26}.
* 59: {1,3,7,8,10,11,17,18}.
* 61: {1,3,8,10,13,14,17,18,19}.
* 63: {1,6,12,20,22,24}.
* 65: {1,2,3,4,9,11,14,24}.
* 67: {1,3,7,8,9,10,11,13,21,24}.
* 69: {1,6,7,9,10,13,16,22}.

Unit-only third-band orbit decompositions of min masks, under common multiplication by any signed unit:
* q=43: 2 orbit(s) of size 7, 14 orbit(s) of size 21.
* q=47: 2 orbit(s) of size 23.
* q=49: 1 orbit(s) of size 3.
* q=53: 24 orbit(s) of size 26.
* q=55: 1 orbit(s) of size 5.
Thus e.g. q43 has two seven-orbits and fourteen full21-orbits; q55 exactly one size5-orbit, rather than five unrelated masks.

## Reproducible exact search (unbounded integers)

```python
from math import gcd
def census(q):
    U=[a for a in range(1,(q+1)//2) if gcd(a,q)==1]
    k=q//14
    C=[]
    for v in range(1,(q+1)//2):
        mask=sum(1<<i for i,a in enumerate(U)
                 if min(a*v%q,q-a*v%q)<=k)
        if mask: C.append((v,mask))
    target=(1<<len(U))-1
    by=[[j for j,(v,M) in enumerate(C) if M>>i&1]
        for i in range(len(U))]
    best=len(U)+1; count=0; visited=set(); dist={}
    def rec(covered,S,k):
        nonlocal best,count,dist
        if S in visited: return
        visited.add(S)
        if covered==target:
            if k<best: best=k; count=0; dist={}
            if k==best:
                count+=1
                a=sum(gcd(v,q)>1 for j,(v,M) in enumerate(C) if S>>j&1)
                dist[a]=dist.get(a,0)+1
            return
        if k>=best: return
        missing=target^covered
        maxnew=max((M&missing).bit_count() for _,M in C)
        if k+(missing.bit_count()+maxnew-1)//maxnew>best: return
        i=min((i for i in range(len(U)) if missing>>i&1),
              key=lambda i:len(by[i]))
        for j in by[i]: rec(covered|C[j][1],S|(1<<j),k+1)
    rec(0,0,0)
    return best,count,dist
for q in range(43,70,2): print(q,census(q))
```
The actual fourth-band replay tries the most-new-coverage options first for speed; branch order changes finite checked-state counts, not solutions. Deduplication by mask avoids multiple counting when an optimum covers the chosen missing vertex more than once. The lower bound from maxnew is valid for every completion: remaining edges cover at most that many as-yet-uncovered labels apiece. Every cover supplies at least one candidate for the selected missing label, so the exhaustive branch is complete.

Compare [unit-bank doubling cycles](https://github.com/eliottcassidy2000/each-problem/commit/1652693035ee9a400c1003898004f0a64c5742a3), [multiplicative chart law](https://github.com/eliottcassidy2000/math/commit/9298ab53bacb6d05959cd2982f4de19705315402), and [recursive all-height interval proof](https://github.com/eliottcassidy2000/math/commit/ed51f04db88b4b540a640bdddeaac013505823ec). Retaining nonunit fibers turns a pure cyclic transfer into a genuine strip or matching problem. These exact test banks do not exclude a global LRC counterexample.
