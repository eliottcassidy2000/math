# The fivefold Riesel lift has a sharp 5 versus 7 repair, and a 3-versus-4 contact link

Start from the [period-24 Riesel/obstinate clock](littlewood-riesel-period24-prime-power-obstinacy.md), in the prime order `3,5,7,13,17,241` with orders `2,4,3,12,8,24`, and phase tuple `0,1,2,7,7,3` for k=509203. A guard on (p,d,r) means p divides k·2^n−1 whenever n≡r mod d. Rechoose k by CRT after changing the panel. Keep the old phases at all retained primes. A **fivefold repair** uses distinct new primes whose order of 2 divides 120 and is a multiple of 5. No claim is made for unrestricted replacement clocks.

## Exact repair costs

* Delete 7, the three-clock: just exponent 11 mod 24 loses its old cover. On the lift it appears on five distinct sheets n mod 5. A new prime touches just one sheet, so at least **five** are needed. The smallest possible ceiling is **151**. Use 11,31,41,61,151 in sheet order 0,…,4.
* Delete 5, the four-clock: the holes are 1,9,13,21. Only primes of orders 5,10,20 can fill an entire sheet alone: a guard must have gcd(d,24) dividing all differences of those four integers. The only eligible primes are 31,11,41, by factoring the fixed numbers 2^5±1 and 2^10+1. Thus at least two sheets take at least two guards, for a minimum of **seven**. The minimum ceiling at seven guards is **1321**. On sheets 0,1,2 use 11,31,41; on sheet 3 use 151,331; on sheet 4 use 61,1321. The latter pairs both split the holes into {1,13} and {9,21}. Through 1320 exactly three partly covering primes (61,151,331) qualify, so they cannot fill two remaining sheets after the three singleton guards. Without all three singleton guards even seven guards cannot suffice.
* Delete 3, the two-clock: eight holes `0,4,6,10,12,16,18,22`. **No fivefold repair exists: even every eligible prime covers at most 35 of the 40 holes, and 35 is attained.** The complete candidate list by order is 5:{31}, 10:{11}, 15:{151}, 20:{41}, 30:{331}, 40:{61681}, 60:{61,1321}, 120:{4562284561}. For the list, use that any prime of exact order d divides Φ_d(2). For d=5,10,15,20,30,40,60,120 those fixed integers are 31, 3·11, 151, 5·41, 331, 61681, 61·1321, 4562284561; verify the factors by trial division and discard 3,5 whose orders are smaller. In one sheet the respective capacities are 8,8,4,4,4,2,2 each,1, summing to 35. To attain the sum, assign each indicated prime to the CRT position (h mod 24,s mod 5) using:
  * s=0: 11 at h=0; s=1: 31 at h=0; s=2: 41 at h=0.
  * s=3: 151 at h=0 and 331 at h=4 (two disjoint half-sheets).
  * s=4: 61681 at h=0, 61 at h=6, 1321 at h=10, and 4562284561 at h=4. Those cover the disjoint groups {0,16}, {6,18}, {10,22}, {4}.

The proof is a fiber budget, not a count of nominal labels. In particular the same fivefold geometry incurs different costs for the three- and four-clock deletions.

| delete | primes in replay order | phases in same order | positive odd k | progression modulus |
| --- | --- | --- | ---: | ---: |
| 7 | 3,5,13,17,241,11,31,41,61,151 | 0,1,7,7,3,5,1,7,23,14 | 98682727495813 | 205766935189530 |
| 5 | 3,7,13,17,241,11,31,41,151,331,61,1321 | 0,2,7,7,3,5,1,17,13,3,49,9 | 124744264835481853165 | 125960517449980054842 |

For either progression, every positive k has k·2^n−1 composite for every n≥0, since even at n=0 the expression exceeds every guard prime. This is a Riesel covering result, not yet a prime-power obstinacy result for the replacement panels.

```python
from math import isqrt, lcm
def order(p):
    return next(d for d in range(1,p) if pow(2,d,p)==1)
pr = [p for p in range(3,1322,2) if all(p%d for d in range(2,isqrt(p)+1))]
assert [(p,order(p)) for p in pr
        if pow(2,120,p)==1 and order(p)%5==0] == [
        (11,10),(31,5),(41,20),(61,60),(151,15),(331,30),(1321,60)]
for P,R,k in [
    ([3,5,13,17,241,11,31,41,61,151],
     [0,1,7,7,3,5,1,7,23,14],98682727495813),
    ([3,7,13,17,241,11,31,41,151,331,61,1321],
     [0,2,7,7,3,5,1,17,13,3,49,9],124744264835481853165)]:
    D = list(map(order,P))
    assert all(k*pow(2,r,p)%p==1 for p,r in zip(P,R))
    assert lcm(*D)==120 and all(any(n%d==r for d,r in zip(D,R))
                                  for n in range(120))
```

## What carries through geometry

**Torus and observed topology.** The CRT board (n mod 3,n mod 8) is exactly the set of 24 equally spaced samples on the standard (8,3)-torus knot, with angles (8t,3t) at t=2πn/24. The enlarged board (n mod 24,n mod 5) is likewise 120 samples on a (5,24)-torus knot (angles (5t,24t)). This does not identify the knots or give a covering of their complements: the map is on marked clock samples, or on their parametrizing circles. Give any selected named residues the discrete topology and take the initial topology on phases. Opens are unions of fibers modulo their lcm. It is indiscrete with no registers, discrete when the lcm is 120, and forgetting the five-register from the full 24×5 readout leaves 24 indistinguishability classes of size 5. This uses whole residues, not just yes/no guards.

**From a five-cycle to the Petersen graph.** On one five-sheet fiber put the adjacency of read order +1 on one copy and +2 on another; connect equal phases across copies. This is exactly G(5,2), the cubic Petersen graph. The shift `i→i+1` and simultaneous `i→2i` with layer exchange generate an affine group of order 20, the normalizer of a five-cycle in S5; the multiplication-by-2 step has order four, not two. This is a marked symmetry comparison, not an iteration of Aut. In particular it is separate from the [finite 4→48→96→192 wheel normalizer and intrinsic 4→6→6 tower](cauchy-riesel-obstinate-marked-affine-normalizer-tower.md).

**Local planar links, not tile counts.** I read the three linked integer-coordinate files directly. At the center (0,0) of the [126-piece triangular-lattice hexagon](https://github.com/FreemanSlaughter/perfect-mondrian/blob/main/hexagon/side-1996131020083200/hexagon-126.csv), tiles 1,43,91 meet in three sectors, one each of the three parallelogram orientations; the total orientation counts are 42,42,42. The [24-rectangle square](https://github.com/platers/mondrian-problem/blob/main/perfect/solution24.csv) has 35 interior tile-corner positions, each incident to exactly three tiles. The [42-rectangle square](https://github.com/FreemanSlaughter/perfect-mondrian/blob/main/four-way-junction/cross42.csv) has 68 such triples plus exactly one quadruple: 12,13,35,39, in that cyclic order. Positive-length edge contact among those four is C4, with missing pairs (12,35) and (13,39); point contact instead gives K4. Orient C4 by its order. The four ways of completing its diagonals make a single unmarked tournament isomorphism class (rotation acts transitively on the completions), so the triangulation/tiling dictionary must mark the seam or retain the rotation system. A *different* topology on any tournament is the Alexandrov topology of directed reachability. It is indiscrete on every strongly connected tournament, including this one; with all arcs omitted it is discrete. Topology obtained solely from this reachability loses the opposite-pair data. These corner-link calculations distinguish the three-direction triangular/hexagonal lattice, the square four-way junction, and the two-shell Petersen graph without equating their graph degrees.

**Elliptic comparison.** The two crystallographic periods 4 and 6 really do occur as finite local monodromies in complex elliptic families: pull back y²=x³+tx by t=s⁴ and substitute x=s²X,y=s³Y, or pull back y²=x³+t by t=s⁶ and do the same. Each becomes constant; the deck generator multiplies dX/Y by a primitive fourth/sixth root of unity. In the sextic case the singularity y²=x³ at t=0 has link parametrized by x=z²,y=z³, i.e. the (2,3) trefoil. Both periods together distinguish n mod 12, not n mod 24 or n mod 120. There can be no order-five origin-preserving complex elliptic automorphism: on H₁ its primitive fifth root would have minimal polynomial of degree four, whereas H₁ has rank two. A five-phase permutation of labels (or the reduction mod 5 of an integral Dehn twist) is a different mechanism. The [Paley marked-extension elliptic trace](littlewood-paley-elliptic-euler-factor-and-drt-hasse-obstruction.md) is another genuinely different readout: arithmetic Frobenius is not the elliptic-family monodromy and the cyclic sampling by itself has no implication for BSD or the symmetric-power RH.

The useful analogy is what a coarsening forgets: whole congruence sheets, the two opposite pairs at a local junction, or the distinction between abstract automorphisms and a normalizer of a marked realization. These are all detectable with explicit refinements.
