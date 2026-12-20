# Exactly balanced dyadic seams have two second-order accumulation points

Begin with [the exact marked balance language](https://github.com/eliottcassidy2000/math/blob/e915bf231cf9c5942b243a721bf99d82848d2654/research/erdos-omission-four-label-exactly-balanced-dyadic-seams.md). Let E be the set of nonempty exactly balanced dyadic seams of the four-label omission law, including the integer seam 1. Write K for its closure in ℝ. Then the first derived set K' is
```
{0, 1, 3/2} ∪ {2^(−a), 3/2−2^(−a−1) : a≥1}.
```
Consequently K''={0,3/2} and K''' is empty. With K_ε the open Euclidean ε-neighborhood,
```
|K_ε| = 2ε(log₂(1/ε))² + O(ε log₂(1/ε)).
```
The Lebesgue measure of K_ε normalized to total mass 1 converges weakly to (δ₀+δ_(3/2))/2. In particular the integer seam is an accumulation point but carries no asymptotic neighborhood mass in this normalization.

## Coordinates and replay

The address begins with its integer part and the initial bit, then spells out the repeat and switch letters. Finish with the terminal bit 1, since the numerator at minimal depth m is odd. The language gives exactly
```
0 . 0^a 1^b 01     = 2^(−a) − 3·2^(−m),          a≥1, b≥2, m=a+b+2
0 . 1^b 01         = 1 − 3·2^(−m),               b≥2,      m=b+2
1 . 0^b 11         = 1 + 3·2^(−m),               b≥2,      m=b+2
1 . 0 1^a 0^b 11    = 3/2 − 2^(−a−1) + 3·2^(−m), a≥1, b≥2, m=a+b+3.
```
Plus 1. At fixed a the first and last rows approach their named base points. If a grows without bound those points and all their satellites approach 0 and 3/2, respectively. The two middle rows approach 1. Any infinite convergent sequence of distinct addresses has a subsequence in one of these cases, proving there are no further accumulation points. Direct replay of 196,605 repeat/switch words at depths 2–17 reproduced each numerator set using the three named nonempty starts, the A and B updates, and the final test 2u−3v+2w=0.

## Tube estimate and weak limit

For M≥4 there are exactly M²−6M+11 seams of depth at most M, by summing the depth counts and including 1. These points lie on the 2^(−M) grid. For L=floor(log₂(1/ε)), their ε-intervals at M=L−1 are disjoint up to endpoints, giving the lower bound. At M=L, take their intervals whether disjoint or not, giving at most 2ε(M²−6M+11) length. Any deeper seam lies within 3·2^(−M) of its base point in K'. Bases with a≤M are O(M) points; all bases with larger a are within 2^(−M) of an endpoint, and 1 is an extra base. Therefore the deeper seams and K' add only O(εM) to the upper bound, since 2^(−M)≤2ε.

At depths up to M the first family contributes M²/2+O(M) and the last family contributes M²/2+O(M). Outside any fixed neighborhood of 0 only finitely many first-family base indices a contribute, hence their exceptions number O(M); the corresponding statement holds for the last family at 3/2. The middle families contribute O(M), as does the entire tail at tube scale after dividing length by 2ε. Applying the disjoint-grid lower bound to each family in separate fixed endpoint neighborhoods proves their limiting shares are 1/2 each, which gives the weak limit.

This is a geometric extension of the [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), not a claim about arbitrary real seams or unrestricted Erdős problems. The normalization weights lengths of neighborhoods, not mass under the underlying digit law. The [two local zoom profiles](https://github.com/eliottcassidy2000/math/blob/9dd1d10ebd3c842040a67e31a7ad8c93de9b3cb9/research/erdos-omission-four-label-all-dyadic-seam-two-profile-law.md) concern the latter and use a different measure.
