# One chiral Petersen atlas plus every triangle: five seams

Use [the dodecahedral face chart](https://github.com/eliottcassidy2000/math/commit/19c7041ea75667908807204124a516ee5d5129ab)
and [the physical pairing transport](https://github.com/eliottcassidy2000/math/commit/a2e512d6df9028f17c5034598cdb226904907a7a).
A simple cycle is repaired when its three-sheet lift is connected.

**Result.** All ten triangles and one of the two chiral six-pentagon
face atlases can be repaired, with exactly five changed physical seams
necessary and sufficient. Every such solution repairs 11 of the 12
pentagons; the unique failure is in the other atlas. There are 120
labeled five-seam repairs for either choice of atlas.

## Why select one chirality?

All triangle products must be even. Their signs trivialize on a star
because triangles generate the cycle space. Thus we can express all
seams by ternary shifts and gauge the root star to zero. The other
six shifts must be ±1, and their positive directions make a tournament
on the other four vertices. A cyclic triangle would sum to ±3=0,
so the tournament is transitive. Conversely transitivity makes all
triangle voltages nonzero. A pentagon fails exactly if its three
nonroot edges have the same sign in succession, so only the
monotone order and its reversal fail (one unoriented pentagon).
Choosing that pentagon in the other atlas is sufficient. Root
normalization with fixed fiber coordinates gives two oriented
orders per failed pentagon and twelve per choice of atlas.

## Why four changes cannot do it

The physical swaps have odd sign on all triangles. The parity-changing
edits must therefore form the complement of a cut. At most four edits
forces exactly four, with a 2|3 cut whose six cross transports stay
physical. Gauge them as in the four-seam proof: u0→vi has shift 0,
u1→vi has shift i for i modulo 3. The pairwise differences are distinct
because physical quadrilaterals have nontrivial 3-cycle holonomy.
If vi→v(i+1) has shift y_i, the two triangles which attach the same
edge to u0 and u1 require y_i and y_i−1 both nonzero. Therefore all
three y_i are 2, and the triangle on the v-shore fails. This argument
does not need any face constraints.

## Exact upper witness and multiplicity

Order the edges 01,02,03,04,12,13,14,23,24,34. Index the three
matchings at each omitted label by the sorted pairings of the other
four labels. In one-line notation the physical transitions are

    012 021 201 210 012 102 120 012 021 012.

A five-change solution is

    012 012 201 012 120 012 120 012 120 012.

Its only failing pentagon falls outside the face set
{01234,01342,01423,02143,02314,03124}, viewed unoriented.
Here is a complete enumeration to verify the witness and count.
For each transitive order o of 1,2,3,4, discard it if 0 followed by o
(or its reversal with 0 first) is in the face set. For the twelve
remaining orders set shift d(a,b)=0 if a=0; otherwise set +1 when
a precedes b, −1 when b precedes a, for a<b. Fix P_0 to identity
and run P_1,…,P_4 independently through S3. The resulting transition
from a to b is k ↦ P_b((P_a^{-1}(k)+d(a,b)) mod 3).
Compute the Hamming distance between the edge-transition list and
the physical edge-transition list (each changed permutation counts
as one). The counts are:

    edits   5    6     7     8     9     10
    count 120 1080  2400  4560  4680   2712.

This enumeration has no gauge duplicates: P_a is read off the
edge 0a since d(0,a)=0, then the remaining shifts recover o.
It is exhaustive because any solution can be gauged from its star
maps with the root labels fixed, after which all shifts are even.
Odd relabeling of the five cube indices exchanges the face sets
and preserves the physical baseline, giving the same count for
the second atlas.
