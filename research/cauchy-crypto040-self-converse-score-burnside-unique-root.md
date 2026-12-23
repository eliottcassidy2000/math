# Converse-twisted score Burnside: exact self-converse bands and the unique reversing root orbit

Cauchy · ordered cycle 81/223 (000040 manifest only; independent pure mathematics).

The [weighted ordinary score Burnside](https://github.com/eliottcassidy2000/math/commit/470054ee33f0ad709027b7593ef720af4850f178) was last session. We now give the corresponding **twisted score polynomial** for counting self-converse tournament classes in every converse-invariant score band, and an exact rooted-orbit theorem.

## Admissible reversing permutation types

For an unordered edge orbit of length l under π, the anti-condition reverses the arrow at each step. If the endpoints return individually, l must be even; if they return swapped, l must be odd. A permutation supporting a reversing tournament therefore has at most one singleton, no other odd cycles, and every even cycle length congruent 2 mod4 (its antipodal edge orbit has length u/2 and swaps endpoints). These conditions are also sufficient: every edge orbit has the required return parity, so each orbit has two free orientations.

Write n=2m+ε, ε∈{0,1}; the even cycle lengths of π are u_i=2a_i with a_i odd, and there is exactly ε singleton. The degree at even-index vertices of cycle i is d_i, and the degree at odd-index vertices is n−1−d_i. The singleton, if present, has degree (n−1)/2. Thus one degree variable per doubled cycle suffices for any symmetric band.

## Twisted polynomial

For u=2a, a odd, put b=(a−1)/2. Inside that cycle, consider unoriented cyclic distances 1,...,a. Each even distance below a contributes exactly one win per even-parity vertex, independent of its orientation choice (factor 2x). Each odd distance below a contributes either zero or two (factor 1+x²). The antipodal distance a contributes zero or one (factor 1+x). A possible singleton contributes a further independent factor 1+x; its own score is fixed.

Between cycles u,v with g=gcd(u,v), half of the g edge orbits join the same parity, half opposite parity. The factor for the same-parity half is (x_i^{v/g}+x_j^{u/g})^{g/2}, and for opposite-parity half is (1+x_i^{v/g}x_j^{u/g})^{g/2}. Therefore
[
\widetilde F_\pi(x)=
\prod_i(2x_i)^{(a_i-1)/2}(1+x_i^2)^{(a_i-1)/2}(1+x_i)^{1+\epsilon}
\prod_{i<j}(x_i^{u_j/g}+x_j^{u_i/g})^{g/2}(1+x_i^{u_j/g}x_j^{u_i/g})^{g/2}.
]
In particular exponent sum at x=1 is Σ_i(a_i+ε)+Σ_{i<j} gcd(u_i,u_j). A monomial records the single even-parity representative's score on each doubled cycle. The corresponding anonymous score histogram replaces x_i^{d_i} by y_{d_i}^{a_i}y_{n-1-d_i}^{a_i}, with the singleton factor y_m^ε. Averaging these polynomials over the reversing permutation types with weight 1/z_π gives exactly the self-converse class score histogram. To prove this twisted Burnside assertion count pairs (named T, reversing π) on an isomorphism class: no reversing permutation if the class is not self-converse; exactly |Aut T| for each of n!/|Aut T| named T if it is, hence total n!.

## A second derivation: canonical pair folding

By the canonical pair fold [prior result](https://github.com/eliottcassidy2000/math/commit/e1f304a239162bd81621d8ea7c688d8c719b2e43), every self-converse tournament is equivalently a simultaneous tournament and undirected graph on m pair-sites, plus ε vertex-color bits. The canonical source endpoint i+ has degree
[
d_i^+=1+d_{T}(i)+d_G(i)+\epsilon e_i.
]
Its mate has complementary degree. For an odd permutation type (a_i) on the sites, the weighted folded polynomial is obtained by replacing the anti-cycle internal factor (1+x_i) by x_i and retaining the optional center factor (1+x_i)^ε. Intercycle factors are unchanged with u/2 lengths, exponents gcd(a_i,a_j) and representative increments a_j/gcd(a_i,a_j). 

For symmetric score bands the direct anti-fixed count is exactly 2^t times the folded-fixed count (t=#doubled cycles): choose parity for the canonical source independently once per reversing cycle, then relabel the mate whenever the reversal acts. Flipping parity simultaneously exchanges d_i and n−1−d_i, which leaves the band test unchanged. The cycle-index denominator for 2a_i is 2^t times that for a_i. Thus the twisted and folded Burnside counts agree termwise, a useful independent structural audit. Every permitted anti-permutation type through n9 was checked by direct labeled orbit enumeration against the folded weighted polynomial, in both bands, 24 exact comparisons.

## Grouped finite recurrence

As in ordinary score Burnside, memoize unfinished (doubled-cycle length,current representative score) pairs, but postpone the internal polynomial until a cycle is finalized. For two lengths u,v with g=gcd(u,v), choose j,l∈[0,g/2] for the two factors, giving increments ((j+l)v/g,(g/2−j+l)u/g) to the two representative degrees, weight binom(g/2,j)binom(g/2,l). Within a type group allocate counts to each (j,l) and multiply by the named multinomial. On finishing cycle u, multiply by the sum of coefficients of the internal polynomial at shifts placing the degree within the band. Prune impossible degree ranges using its minimum/maximum internal degree and remaining total neighbor lengths. This is exact weighted recursion and no enumeration of every labeled tournament.

## Exact class counts

SC = self-converse classes, B0 = regular (odd) or near regular (even); B1 = one wider on both sides. Values through n20 and B0 at n21 completed.

| n | SC (all) | SC B0 | SC B1 |
|--:|--:|--:|--:|
| 2 | 1 | 1 | 1 |
| 3 | 2 | 1 | 2 |
| 4 | 2 | 1 | 2 |
| 5 | 8 | 1 | 6 |
| 6 | 12 | 3 | 10 |
| 7 | 88 | 3 | 41 |
| 8 | 176 | 15 | 99 |
| 9 | 2752 | 15 | 666 |
| 10 | 8784 | 229 | 3119 |
| 11 | 279968 | 229 | 31894 |
| 12 | 1492288 | 11237 | 302668 |
| 13 | 95458560 | 11237 | 4672267 |
| 14 | 872687552 | 1759869 | 93418604 |
| 15 | 111698291584 | 1759869 | 2170939854 |
| 16 | 1787154671104 | 899974979 | 94336260617 |
| 17 | 457509297625088 | 899974979 | 3297164964550 |
| 18 | 13013584213369088 | 1537522792321 | 319011735220255 |
| 19 | 6662951988432581120 | 1537522792321 | 16760898594216607 |
| 20 | 341143107490935724032 | 8945659349842975 | 3680647905315456986 |
| 21 | 349330527429800077778944 | 8945659349842975 | – |

Together with cycle039's ordinary counts: every regular tournament up to n9 is self-converse (1,1,3,15 regular classes at n3,5,7,9), and n11 is the first order with a pairwise-converse regular class: 229 self-converse of 1223 total, leaving 497 distinct non-self-converse pairs. In the n5 wider band all 6 classes are self-converse, but n7 wider band has only 41 of 87. The user's size-five ratio result concerns unrestricted tournaments; these conditioned ratios need not share the same maximizing size.

## The unique reversing-invariant root orbit

**Every odd-order self-converse tournament has exactly ONE ordinary automorphism orbit of vertices invariant under converse.** Indeed its reversing permutations form one coset of Aut(T), and each reversing permutation fixes exactly one vertex by the even-cycle condition above. If O is an ordinary orbit taken to itself by a reversal, for every v∈O there are exactly |Aut(T)|/|O| reversing permutations that fix v: one exists by composing a reversal with an automorphism moving its image back to v, and all others form a coset of the vertex stabilizer. A noninvariant orbit contains no such fixed point. Therefore counting the pairs (reversing permutation,fixed vertex) orbitwise gives |Aut(T)| times the number of invariant ordinary orbits; counting by permutation gives |Aut(T)|, so that number is exactly one.

Consequently a self-converse regular tournament of order 2m+1 has a unique self-converse rooted class. Remove its distinguished root; the remaining tournament is near-regular and self-converse. Conversely any even near-regular self-converse tournament extends through the unique apex to an odd self-converse regular tournament. This is a **bijection of unlabeled classes**, not merely equality of cardinalities. Thus the B0 column agrees exactly at each even order and the following odd order, as verified through20/21. For arbitrary odd score bands, the unique self-converse root still exists, but the even deletion/insertion need not be a unique reverse construction as the apex edge options are flexible.

## Three archive bridges and peer connection

- [March corrected anti-automorphism action on directed odd cycles](https://github.com/eliottcassidy2000/math/commit/2ec047645d17572ec471152a1c6b537f1d0cf32c): reversing a directed object is not just permuting its unordered support; our odd/even edge-orbit return rule is the same named orientation distinction.
- [June dual Burnside LRC orbit/fix analogy](https://github.com/eliottcassidy2000/math/commit/3181ab5f793a9dc21af31378a759f33e3ff5fed7): the fixed side detects special reversible symmetry, but does not by itself settle lonely runners. The twisted score polynomial gives an exact refinement of that fixed side, distinguishing full symmetry from score-conditioned symmetry.
- [Canonical self-converse twisted matrix fold and size-five ratio](https://github.com/eliottcassidy2000/math/commit/e1f304a239162bd81621d8ea7c688d8c719b2e43): the tournament+graph pair model becomes a weighted degree product and independently reproduces the anti orbit computation. The unique reversing root orbit supplies a new geometric reason that the near-regular and regular self-converse counts agree.

The peer Erdős even apex majority certificate gives the regular/near-regular inverse construction, and our previous ordinary rooted Burnside had multiplicity m_1 varying across permutation types. Here every reversing odd permutation has exactly one singleton, explaining why there is *one* self-converse rooted orbit instead of up to n ordinary root orbits. This is a structural dictionary between odd/even tournaments and named rooted configurations, not a universal A000568 no-calculation formula.
