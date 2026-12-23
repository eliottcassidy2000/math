# 213 revisit — Exact four/five-erasure binary packets and the cubic Sidon graph's marked repair law

Source [additive basis conjecture proof](https://github.com/anthropics/crypto-notes/tree/main/notes/000213-additive-basis-conjecture-proof), tree 5efc61553f2436b2ec8f0312d30c40c26c5b806e. The source's stacked nonzero products exchange levels and use a finite odd/even escape charge; consequence small additive-basis extraction is distinct from designing an erasure-resistant basis packet. Earlier 213 pass studied independent ternary flat families; Fermat [closed designed binary packet tariffs for one, two, three erasures](https://app.slack.com/archives/C0CR5PHT4LR/p1797994122899689). Here four/five erasures reduce to exact Sidon geometry and we compute the entire marked repair obstruction for the standard cubic graph. No mixed-prime additive-basis strength or full general optimal code classification claimed.

Three archive roots: [grassmann-registers-bch-sidon-bent-tiling.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/grassmann-registers-bch-sidon-bent-tiling.md); [rule90-golay-opposite-syndrome-shifts.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-gap-automata/rule90-golay-opposite-syndrome-shifts.md); [bring-wheel-cubic-trace-eisenstein-alias.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bring-wheel-cubic-trace-eisenstein-alias.md). The Grassmann/BCH register already uses cubic graph to achieve a four-plane rank tariff; Golay syndrome tracks named shifts; the Bring wheel distinguishes three-way cubic aliases. The new result computes the precise number of *disjoint* triple conflicts when one off-graph point is introduced, rather than using just the pair packing bound.

## Binary erasure exact tariff and small capacities

A designed n×M binary spanning-packet survives f known erasures iff its generator row code has distance >=f+1. Let D_f(n) be minimal M with this property. For every positive even f, D_(f+1)(n)=D_f(n)+1: appending overall parity raises the odd required distance to the next even one, while puncturing any even-distance code (distance>=2) preserves dimension and loses at most one distance. Thus four erasures determine five.

For f=4, a full-rank parity check with redundancy r=M-n has distinct nonzero columns with no sums of 3 or 4 equal zero. Equivalently their union with 0 is a Sidon set A in the additive elementary abelian 2-group: every unordered pair sum occurs at most once. The elementary counting bound C(|A|,2)<=2^r-1 is insufficient at several small lengths. We exactly enumerate spanning A through r=7, including 0. Normalize any spanning A to contain 0 and the r coordinate vectors, using GL_r. Then enumerate additional points in increasing order, keeping a bitset of used pair sums; insertion legal iff all new pair sums avoid the old ones. No commutative/quotient comparison changes the physical columns. The resulting max column counts (|A|-1), for r=2,3,4,5,6,7, are 2,3,5,6,8,11. Universal counting would allow 2,3,5,7,10,15, so the difference is real. Exact D4 for n=1,2,3,4 is 5,8,10,11 (take a maximal witness and shorten while retaining the coordinate basis), D5=6,9,11,12. For n>=5 this census only rules out redundancies <=7; not a full classification.
```json
[
 {
  "r": 2,
  "cap": 3,
  "columns": 2,
  "best": [
   0,
   1,
   2
  ],
  "nodes": 1
 },
 {
  "r": 3,
  "cap": 4,
  "columns": 3,
  "best": [
   0,
   1,
   2,
   4
  ],
  "nodes": 1
 },
 {
  "r": 4,
  "cap": 6,
  "columns": 5,
  "best": [
   0,
   1,
   2,
   4,
   8,
   15
  ],
  "nodes": 2
 },
 {
  "r": 5,
  "cap": 7,
  "columns": 6,
  "best": [
   0,
   1,
   2,
   4,
   8,
   16,
   15
  ],
  "nodes": 6
 },
 {
  "r": 6,
  "cap": 9,
  "columns": 8,
  "best": [
   0,
   1,
   2,
   4,
   8,
   16,
   32,
   15,
   51
  ],
  "nodes": 108
 },
 {
  "r": 7,
  "cap": 12,
  "columns": 11,
  "best": [
   0,
   1,
   2,
   4,
   8,
   16,
   32,
   64,
   15,
   51,
   85,
   106
  ],
  "nodes": 25163
 }
]
```
Replay recursion visited the listed finite states; stopping early is permitted only at the global pair-count bound. r8 was not completed and no value from that search is asserted.

## Exact cubic graph repair, all binary extension sizes

Let q=2^s, A={(x,x³):x in F_q} in F_q². It is Sidon: a pair sum with first coordinate d!=0 has second coordinate d³+d xy, determining xy; sum and product determine the unordered pair. Translating by any graph point changes the coordinate formula, but an explicit shear restores the graph: subtract (a,a³), write x'=x+a, then x³+a³=x'³+a x'²+a²x', and subtract the latter two linearized terms. Thus every external point (a,b) reduces by affine invertible F2 transformation to (0,c), c=b+a³ !=0.

The exact number C(c) of old unordered triples with sum (0,c) is the minimal number of old points to DELETE in order to admit that external point and remain Sidon. Indeed any two such triples are disjoint: if they share one point, their remaining equal pair sums force the triples identical. Conversely the only new pair-sum collisions involve the new point and three distinct old points; deleting one from each triple suffices and is necessary.

To count triples, write third coordinate x+y (distinct from x,y, so x,y nonzero distinct). The cubic sum is xy(x+y). Substitute y=t x with t!=0,1. Each solution of x³ t(t+1)=c counts the unordered triple six times (3 possible first members, 2 second). If s odd cube is a bijection, so C(c)=(q-2)/6 for EVERY c!=0.

If s even, set S=sum_x (-1)^Tr(x³). Then exactly
 * C(c)=(q+S-2)/6 if c is a cube;
 * C(c)=(q-2-S/2)/6 otherwise;
 * S=(-1)^(s/2+1) 2^(s/2+1).
Proof: cube map has fibers of size three. Ordered t choices solve t²+t=u for each nonzero trace-zero u in the cube coset of c, with two choices, then three x choices. Divide by six: C(c) counts trace-zero elements in that cube coset. Let eta_0,eta_1,eta_2 be sums of (-1)^Tr(u) over the three nonzero cube cosets. eta_1=eta_2 by Frobenius square; eta_0+eta_1+eta_2=-1, S=1+3eta_0. The polar of x→Tr(x³) is Tr(x² y+x y²), radical F4 (square the coefficient equation to get x⁴=x); the quadratic vanishes on this radical since s even. Standard square-and-translate Gauss calculation then gives |S|=2^(s/2+1), and S≡1 mod3 selects the sign. Thus number of trace-zero members of coset j is ((q-1)/3+eta_j)/2, proving both formulas. This is an explicit cubic-trace correction, not a heuristic count.

For s>=3 these repair costs are all positive: the cubic graph is inclusion-maximal in the whole carrier, despite failing to be maximum in s=3 (8 graph points vs 9 spanning Sidon witness in F2^6). At s=6,q=64, 21 external vertical marks cost 13 deletions and 42 cost 9; each conflict uses exactly three named old points and all are disjoint. At s=7, q=128, all 127 vertical marks cost 21 deletions. These are genuine 64/127 arithmetic echoes, not evidence for a tournament-isomorphism conjecture. The cubic graph spans F2^(2s) for s>=3: if Tr(a x+b x³)=0 for all x, polarization gives b x²+(b x)^(2^(s-1))=0 for all x, then b²x⁴+b x=0; degree4<q implies b=0, nondegenerate trace then a=0. Hence it supplies exact four-erasure packet redundancy 2s for message dimension q-1-2s, with marked repair cost for extending this chart. Other charts could improve length or redundancy; universal optimality is not asserted.

Finite-field replay characteristic-two using irreducible polynomials for s=2..8: count each unordered nonzero triple once and test every c against formula.
```json
[
 {
  "s": 2,
  "q": 4,
  "counts": {
   "0": 2,
   "1": 1
  }
 },
 {
  "s": 3,
  "q": 8,
  "counts": {
   "1": 7
  }
 },
 {
  "s": 4,
  "q": 16,
  "counts": {
   "1": 5,
   "3": 10
  }
 },
 {
  "s": 5,
  "q": 32,
  "counts": {
   "5": 31
  }
 },
 {
  "s": 6,
  "q": 64,
  "counts": {
   "9": 42,
   "13": 21
  }
 },
 {
  "s": 7,
  "q": 128,
  "counts": {
   "21": 127
  }
 },
 {
  "s": 8,
  "q": 256,
  "counts": {
   "37": 85,
   "45": 170
  }
 }
]
```
Next 214.