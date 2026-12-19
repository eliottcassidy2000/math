# Unbalanced bit scales cost more than the universal quarter-power bound

In the synchronized profile [base-four height lock](https://github.com/eliottcassidy2000/math/blob/c9fb47edaa301da19550379831d3b4bb6772b49a/research/chan-pak-sevenfold-collision-base-four-height-lock.md), suppose the collision is near the sharp constant and use h for the two adjacent reduced gap bits and s for the stripped low bits. Put m=h+s. Then with Q=d²/v and Q*=81/124,
```
Q−Q* ≥ (81/124)[ 2^(−h−1) + (9/62)·2^(−s) ] − O(m 2^(−m)).
```
The coefficients are universal; they would be the exact first-order contributions from just the two compulsory defects if all other missing digits cost less. In particular if Q−Q*≤C v^(−1/4) along any sequence, h and s **must differ by O(1)** and the first mismatch in the reduced comparison must occur at or after h+m/2−O(1). This sharpens the search target: balancing the gap and the dyadic padding is not sufficient without a substantially longer correct reversal.

For the displayed inequality use the signed count identity in the linked note. The numerator is at least (9/4)(1+2^(−h−1)), since n=3·2^h. The denominator is at most (31/9)−2^(−s−1)+O(m 2^(−m)), since the larger address has a one at position s, and d≍2^m, v≍4^m. Expand the reciprocal from below by 1/(1−x)≥1+x, handling the signed error by Lipschitz continuity near x=0. The mixed positive term can be dropped. If the total error is O(2^(−m/2)), the two compulsory terms force h,s≥m/2−O(1), hence balance. The same signed identity forces nE=O(2^(−m/2)), where E is the excess of the reversed digit comparison over R(n). As in the [rigidity proof](https://github.com/eliottcassidy2000/math/blob/8c8bb99794ecf4e3a2dd1b3eb21ecc2663537e30/research/euler-chan-pak-sharp-collision-rigidity.md), an early mismatch at or below h+1 is excluded, and a first mismatch at i≥h+2 has E≥2^(−i). Thus i≥h+m/2−O(1), as claimed.

An exact consequence is a sharper asymptotic lower floor, with the even constraint on h retained. If ε_m is the smallest Q−Q* among near-sharp collisions in the band m (or +∞ if none), then
```
2^(m/2) ε_m ≥ Q* min_(h even)[ 2^(-(h−m/2))/2 + (9/62)2^(h−m/2) ] − o(1).
```
The minimum depends only on m mod 4. It is a lower floor, not an attained finite-scale coefficient. The published all-band family does not meet this tighter scale.
