# Six wheel holes: the exceptional two-mark action and the next unpaid step

The block at 18,540,463 from [Wheel Fronts](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-WHEEL-FRONTS.md) has prime offsets
`0,16,18,28,30,34,36,40`. Its six missing positions on the wheel of 3 are
`4,6,10,12,22,24`. Of these the old two were `22,24` (before offset 0 was adjoined). There is a genuine six-to-two action on this set, and a separate signed read of the fold. Neither can replace the other.

## The marked action

Among the six holes the prime 5 repeats exactly on `{12,22}`, and 7 on `{10,24}`. Their two disjoint pairs have a unique completion to a perfect matching: pair the two remaining holes `{4,6}`. The completion is a combinatorial mark, not a claim that the two remaining holes have a common small divisor.

For six points let a *duad* be a two-set, a *syntheme* a perfect matching, and a *pentad* a decomposition of all 15 duads into five perfect matchings. There are six pentads, and each syntheme is contained in just two; all 15 pairs of pentads occur exactly once this way. Thus the sieve-pair matching gives an actual two-set in the alternate six-point action. The [outer automorphism construction of Howard, Millson, Snowden and Vakil](https://math.stanford.edu/~vakil/files/sixjan2308.pdf) exchanges the roles of transpositions and products of three transpositions. The order of either set stabilizer is 48, but on the original six sites the duad stabilizer has orbits 2+4 and the syntheme stabilizer is transitive. This is not a descent from S6 to S2. The actual tower exceptions are different: S2 has trivial automorphism group, whereas S6 acquires a second coset of automorphisms.

The joint test is concrete. For old duad D, write t_D for the transposition. For matching M, write t_M for the involution interchanging its pairs. They commute exactly when D is one of the three pairs of M. Otherwise D and t_M(D) are disjoint and their two transpositions multiply to the nonidentity commutator. For fixed M the 15 possible old duads split as **3 in one pair, 12 straddling two pairs**. The stabilizer of M is transitive on each set, since it permutes the three pairs and their ends independently. Thus the joint stabilizer orders are 16 and 4, respectively. In the actual witness `{22,24}` straddles the named 5 and 7 pairs; its joint stabilizer before labeling the pairs has order 4. Keeping 5 and 7 named leaves order 2. The commutator is the two swaps `(22 24)(12 10)`.

## A five-dimensional ambiguity and its integral repair

Let B be the 15 by 15 incidence matrix of duads versus synthemes. Each read sums named old-pair weights on a matching. The all-ones vector of matching reads reports only total mass (each old pair occurs in three matchings). Full matching reads still leave exactly five independent weighted directions, over every field and with no finite-index torsion over the integers. In fact:

* Over Q, the kernel of transpose(B) consists of the weights w(ij)=c_i+c_j with sum(c)=0. The map from c is injective, and every matching uses each vertex once.
* A unit minor of order 10 (below) proves rank at least 10 over every field, and rank at most 10 holds even over Q, hence integrally by all order-11 minors. Thus the ten nonzero Smith entries are all 1.
* For integral w the c_i have the same fractional part and are either all integers or all half-integers; this follows by subtracting two edge weights with shared endpoint and then testing one edge. The integer star-difference lattice is index 2 in the hidden lattice. Over F2 it contributes the four-dimensional space of cuts with an even shore (a shore and its complement coincide). The fifth bit is a **complemented odd cut**, for example the reduction of c=(1/2,1/2,1/2,-1/2,-1/2,-1/2). It vanishes in every matching sum. An individual old-duad mark is not the same observation as any sum of regular matching reads.

Exact replay: number sites 0–5, order duads and matchings as follows (zero-based).
```
D = ["01","02","03","04","05","12","13","14","15","23","24","25","34","35","45"]
M = [["01","23","45"],["01","24","35"],["01","25","34"],["02","13","45"],["02","14","35"],["02","15","34"],["03","12","45"],["03","14","25"],["03","15","24"],["04","12","35"],["04","13","25"],["04","15","23"],["05","12","34"],["05","13","24"],["05","14","23"]]
pentads = [[0,4,8,10,12],[0,5,7,9,13],[1,3,7,11,12],[1,5,6,10,14],[2,3,8,9,14],[2,4,6,11,13]]
rows = [0,1,2,5,7,9,10,11,13,14]
cols = [0,1,4,5,7,8,9,10,11,13]
det(B[rows,cols]) = 1
```
The minor is directly reproducible by ordinary integer Bareiss elimination. It also applies to the matching incidence in the alternate action: the dual commutation test is transposed. This combines the [named pairing clock](../research/marked-permutation-towers-exact-binary-after-first-step.md), [the two distinct Sierpiński constructions](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-SIERPINSKI-BRIDGES.md), and the source-first [observation/gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md).


### Minimum mark repairs: exactly 1,512 five-duad banks

Five separately read duads are necessary and sufficient to repair the five-dimensional ambiguity, simultaneously over all moduli. For five chosen edges E draw the graph on the six sites. Its components each impose the homogeneous constraints c_i+c_j=0 on retained hidden weights: an odd cycle kills its component over Q, while a bipartite component has an alternating parameter. A rational repair therefore needs exactly one bipartite component, with unequal shores. There cannot be zero bipartite components with only five edges. Since the cyclomatic number is the number of components minus one, all the other components are odd unicycles and the bipartite component is a tree.

Let delta be the absolute difference of that tree's two shore sizes, and k the number of odd unicycles. Append the sum(c) equation to the five unsigned incidence rows. Eliminate leaves with unit pivots. Each odd cycle contributes determinant of magnitude 2 (two cyclic matchings of the same sign), and the sole remaining tree parameter contributes delta. The determinant on the integral sum-zero c lattice is therefore 2^k delta. The actual hidden lattice also has the one half-integral coset, so the repair index is **2^(k−1) delta**.

A universal minimal repair consequently has precisely one of three forms:

| Tap graph | Count |
|---|---:|
| A spanning tree with shores 2 and 4 | 480 |
| A triangle plus a three-vertex path | 60 |
| One odd unicycle on five sites plus an isolate | 972 |

For the tree choose the two-site shore in 15 ways, the unique common neighbor in 4 ways, and one of two attachments for each of the three other leaves. For the triangle choose its sites in 20 ways, then the center on the other sites in 3 ways. In the last case choose the isolate in 6 ways. On five labeled sites there are 12 pentagons and 150 triangles with two attached vertices: choose the triangle in 10 ways, and assign the two vertices independently to triangle sites in 9 ways or as a chain in 6 ways. Thus **a bare pentagon and one isolate is a minimum integral repair**, whereas a spanning 3+3 tree leaves one real direction invisible and a 1+5 star keeps a residual factor 2.

This is a marked reconstruction budget for the lifted wheel. It does not let one compute the physical sibling cost from the hole pairing alone.

## Extend the actual consecutive-prime front

The immediate predecessor and first two successors have offsets **−26, 58, 76**. These are actual nearest primes, not merely admissible positions: trial division on each odd integer up to its square root in the three short intervals gives the following certificate. The two possible first sibling costs are 2 on the left and 0 on the right. So the right extension is forced for a zero-cost path. It adds five further holes `42,46,48,52,54` and leaves height 3. At the new front the left and right sibling costs are respectively **1 and 2**. The uninterrupted zero-cost path from the given six-hole block therefore has length exactly **one**. From the old two-hole block to this stop there are two successive free steps with hole counts **2 → 6 → 11**. The endpoints of the actual interval are part of the data. Taking a different translated prime block with the same first eight offsets need not have this next step or this stop.

```python
from math import isqrt

p = 18540463
A = [0,16,18,28,30,34,36,40]
def prime(n):
    return n > 1 and all(n%d for d in range(2,isqrt(n)+1))
def apex(a):
    r = [(b-c)//2 for c,b in zip(a,a[1:])]
    while len(r)>1:
        r = [abs(b-c) for c,b in zip(r,r[1:])]
    return r[0]
assert [j for j in range(-26,77,2) if prime(p+j)] == [-26,*A,58,76]
assert [j for j in range(42,58,2) if (p+j)%3] == [42,46,48,52,54]
assert [apex([-26,*A[:-1]]),apex([*A[1:],58])] == [2,0]
B = [*A,58]
assert [apex([-26,*B[:-1]]),apex([*B[1:],76])] == [1,2]
```

The group comparison therefore gives a sharp test for a *lost mark*, not a proof of a positive payment. The missing mark is pairing incidence, and the numerical payment remains the fold of the sibling interval. Keep these as two separate reports when searching for paid turns.
