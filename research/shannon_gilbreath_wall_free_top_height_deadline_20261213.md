# A wall-free top-height deadline for actual prime cones

Write x_j=(q_(j+1)−q_j)/2−1 for normalized gaps of consecutive odd primes. In any cone whose input is capped at M≥2, the following are upper bounds on the last depth at which the height M can occur, provided the prime labels exceed the primes in the tests:
- M=0 mod 3: depth zero only.
- M=1 mod 3: at most depth one.
- M=2 mod 3: an exact all-prime congruence deadline given below. If p is the smallest odd prime not dividing M+1, then p≥5 and the last depth is at most 2p−4 (also at most the least power of two ≥p−1, minus 1). Thus the top height vanishes by O(log M) cuts. No binary wall is assumed.

This concerns the **top cap of the input cone**, not generic orange cells at smaller heights. The exact congruence deadline is not a claim of prime realization.

## A maximal cone has a two-letter input

If a depth-d apex equals M, all d+1 leaves are 0 or M. Induct: a parent of a maximum is itself maximal and its other parent is zero. The high parent's input is entirely extreme by induction. The zero parent's cone overlaps that interval except for one endpoint. Varying that endpoint while its other leaves are extreme applies just the maps z↦z and z↦M−z once per cut, since its fixed comparison centers are themselves 0 or M. So a zero output forces that endpoint extreme as well. Conversely on this two-letter row all cuts are M times the binary Pascal update.

The raw steps at an extreme leaf are 2 and 2(M+1). If M≡0 mod 3 they coincide at a nonzero residue, making any two-step extreme strip impossible. If M≡1 the extremes must alternate mod 3, since neither step is zero and equal successive steps hit the forbidden residue. Their interior first differences all equal M and the second differences vanish. If M≡2 the large step is zero mod 3. A strip then contains at most one small step: two would advance twice by the same nonzero residue, even with any number of the large steps between them. An all-M tape dies after one cut. Therefore a deep maximal cone has one low leaf, with k high leaves to its left and l to its right. The apex is M if and only if k & l = 0, by Lucas at depth k+l.

## Exact all-prime rectangle

For an odd q not dividing M+1, put r=(M+1)^(-1) mod q in 1,…,q−1. Scale the raw high step to 1 and mark the vertex immediately before the small step at zero. The visited residues are the intervals [-k,0] and [r,r+l], reduced mod q. A vacant residue j exists if and only if
```
1≤j≤q−1−k,    0≤l≤((j−r) mod q)−1.
```
Thus the allowable words for q have a downward-closed set of pairs. At p the horizontal and vertical coordinates are both at most p−2. Primes q>2p−2 cannot be exhausted by the k+l+2 labels, and odd divisors of M+1 see at most two residues. Mod 2 is automatic. Hence the **exact all-congruence last depth** is the largest k+l with k & l = 0 and the displayed inequalities for some vacancy j_q at every odd q≤2p−2 not dividing M+1. For actual consecutive primes above 2p−2 this is an unconditional upper bound.

There is a one-variable implementation. At each k and relevant q put u=q−1−k. If u<1 reject k. The bound on l is u−2 if r=1, q−2 if r≥2 and u≥r−1, and q+u−r−1 otherwise. Intersect these bounds and select the largest nonnegative l with disjoint set bits from k. The coarse depth bound 2p−4 comes directly from k,l≤p−2; the dyadic bound comes from their disjoint bits.

Examples, with normalized cap M and maximum surviving congruence depth: (5,2), (8,3), (14,4), (29,7), (209,8). At M=29 the top cap survives seven cuts in the wheel model with (k,l)=(2,5), so it is gone at cut eight on actual prime cones under the cap and start conditions. Direct enumeration checked 2,430 single-low-leaf candidates across caps through 600 against the closed inequalities.

Finally every odd prime below p divides M+1, so by the prime number theorem p=O(log(M+1)) as p grows. This order is attained in the all-prime congruence model along M+1 equal to the product of the odd primes below p: take k=0 and l=p−3. Every smaller odd prime sees at most two residues, while every prime ≥p sees at most p−1 labels. The marked endpoint succeeds at depth p−3 by Lucas. This contrasts with the absence of uniform bounds on the whole gap tape, and does not imply a logarithmic binary-entry time.
