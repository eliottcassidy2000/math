# Exact torsion census for a carousel plus one vertex

The [odd carousel loop and its cone formula](https://github.com/eliottcassidy2000/abstract-structures/blob/76c311e2a3ea062ea21c2fd4866641fde66dd818/research/carousel-cyclic-face-loop-group-and-sharp-three-torsion.md) give a loop generator 3q−c on the old board. It remains to tell which apex orientations wind, and whether a winding link can still have free components.

Put n=2r+1, r≥2. Mark old vertices O if the new vertex beats them, I otherwise. For each unit gap, call it covered if a clockwise interval from an O to an I of length ≤r crosses it. Let U count uncovered gaps. Then the group of the filled cyclic triangles of the enlarged tournament is exactly
```
C3       if U=0;
free F_U if U>0.
```
The two monochromatic words have U=n. For every mixed word, split the circle into consecutive run pairs I^a O^b, a,b≥1. Then
```
U = sum over those pairs of ( 1[a+b≥r] + max(0,a−r) + max(0,b−r) ).
```
In particular a single apex can never leave both three-torsion and free generators in this carousel model.

## Why gaps give the actual link and its period

Work in the lifted integer line. A valid interval [o,i] is an edge of the lifted bipartite cyclic link from O at o to I at i, 1≤i−o≤r. Every integer vertex in that interval belongs to the same component: an O inside can join i, and an I inside can join o, with positive steps no longer than the given interval. Thus if a unit gap is covered, its two endpoints are connected by a lifted path in the link. A link edge cannot cross an uncovered gap. The components are therefore exactly the consecutive segments of the line cut at uncovered gaps. If there are no uncovered gaps, concatenate lifted paths joining all consecutive vertices over one turn; this gives a link loop of winding one. If any gap is uncovered, no winding can occur, and there are exactly U components after reducing modulo n. Applying the source's cone formula gives the group above.

A unit gap is covered iff the nearest O weakly to the left and I strictly to the right are separated by at most r. At the central I-to-O cut of a run pair, the distance is a+b+1. At cuts strictly inside an I-run or an O-run one of the two run contributions is zero. They contribute (a−r)_+ and (b−r)_+ uncovered internal cuts, respectively. The O-to-I cut between run pairs is always covered. This proves the formula including boundary cases.

## Exact all-size count

The number of named apex orientations giving C3 is
```
2^(2r+1) − 2 − (2r+1) r (2^r − r + 1).
```
Call a run pair bad when its total length is at least r. In a mixed word one or two run pairs can be bad, but not three (r≥2). For a specified starting site of a bad pair of length ℓ, choose its internal split in ℓ−1 ways. For r≤ℓ≤n−2, the immediate preceding O and following I are fixed and all other positions are free. Length n−1 is impossible (the remaining bit would have to be both boundary types), and length n contributes n−1 splits. The number of named bad-pair incidences is consequently
```
n[(n−1)+sum_(ℓ=r)^(n−2) (ℓ−1) 2^(n−ℓ−2)] = nr·2^r.
```
When two pairs are bad there are exactly two pairs of lengths r and r+1; their internal split count is (r−1)r. Choosing the start of the uniquely shorter pair gives exactly nr(r−1) such words. Add the two monochromatic colorings and subtract the doubly counted ones. This yields the stated formula, with uniform-apex probability tending to one and exact failure probability [2+nr(2^r−r+1)]/2^n. An exhaustive link replay checked all 43,680 masks across old sizes 5,7,9,11,13,15; it recovered 0,0,42,506,3588,19956 torsion cases and checked all free ranks independently.

## A single named triangle comparison

One does not need to read an entire winding link. The old transitive triple 0→1→2 with shortcut 0→2 compares a two-step route to a length-two arc. Its comparison loop has q=0 and c=1, hence gives −1 in the old loop group and a generator after the torsion quotient. This triple is transitive, so its face was **not** imposed in the full cyclic filling. A nontrivial three-port cyclic permutation can carry the order-three return, and equality of the two named route operators detects it in one comparison. Real additive pressure cannot carry that torsion, and permutation registers on fewer than three names cannot either. This is a marked comparison of two routes with common endpoints, not the reading of an already filled cyclic face; Mac Lane coherence leaves the comparison unchanged.

## Full histogram of the free-rank alternatives

Let N_j count labeled words with U=j. Besides N_0 above, the complete list is
```
N_1 = n(r−1)(2^r−2r)
N_2 = n(2^(r−1)+r(r−1))
N_j = n·2^(r−j+1), 3≤j≤r
N_(r+1) = 2n
N_n = 2
```
and all unlisted entries vanish. To see this, if there are two bad pairs then both total lengths are r and r+1, and neither contains a run of length r+1 or more. They give U=2. If there is a run of length ℓ≥r+1, it is unique, its pair is bad, and there cannot be a second bad pair: the run and its nonempty partner leave ≤r−1 sites. Then U=1+ℓ−r. For ℓ≤n−2 choose its first site and color, fix the two opposite neighboring bits, and freely choose the remaining n−ℓ−2 bits, giving 2n·2^(n−ℓ−2). For ℓ=n−1 the neighbors coincide and give 2n. The total over long runs is n·2^r. All remaining mixed nonwinding cases have just one bad pair, U=1; subtract the double-bad incidences and the long-run cases from the marked-incidence count. The complete histogram agrees with every checked coloring.
