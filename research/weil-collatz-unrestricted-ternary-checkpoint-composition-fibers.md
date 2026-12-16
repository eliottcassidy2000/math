# Unrestricted odd-hop checkpoints give an exact composition fiber

The [persistent-suffix isometry](https://github.com/eliottcassidy2000/math/blob/9a02338131540e0df9dce2c9512e4a8642f9b223/research/collatz-deep-persistent-suffix-isometry.md) reads one trit per hop for a restricted alphabet from one endpoint. Increase the number of named observations instead: record every odd-to-odd boundary at a common ternary precision. An exact result then holds with **no alphabet restriction**, but with a sharp obstruction even when the total halving time is given.

## Full transcript with a fixed total

On either sign s=±1 let positive odd heights obey x_(i+1)=(3x_i+s)/2^j_i, with all j_i positive and exactly the 2-adic valuations. Fix E≥1, r≥1, the observed residues u_i=x_i mod 3^E for i=0,…,r, and J=sum j_i. Assume the residue transcript comes from some history, not necessarily with that J. Every u_(i+1) is a unit, since 3x_i+s is a unit. The relation

    2^j_i ≡ (3u_i+s)/u_(i+1) mod 3^E

determines j_i modulo P=2·3^(E−1), because 2 generates the units. Write a_i in 1,…,P for its positive representative. The exact fiber at duration J consists of

    j_i = a_i + P k_i,   k_i≥0,   sum k_i = K := (J−sum a_i)/P.

It is empty if K is not a nonnegative integer and otherwise has binomial(K+r−1,r−1) distinct halving schedules. Necessity is the congruence above. For sufficiency each finite schedule prescribes one odd residue of x_0 modulo 2^(J+1): construct it backwards from a terminal odd height modulo 2, multiplying by each 2^j_i then subtracting s and dividing by the odd unit 3, adding j_i bits at each stage. The resulting class produces exact valuations at every step. Impose x_0≡u_0 mod 3^E independently by CRT, and take arbitrarily large positive representatives. Forward propagation yields the full required transcript. This proves realizability on either rail with different seeds, not independent observations on a fixed orbit.

## Sharp uniform precision on persistent depth h

Suppose 3^h divides every label 4x_i+s, h≥1, and E≥h. The least possible j_i is q=3^(h−1): the marked relation reduces to 2^j_i≡−1 mod 3^h, equivalent to j_i≡q mod 2q. Hence, for r≥2 and an admissible total J, all compatible transcripts at precision E identify the entire schedule **if and only if**

    J < r q + 2·3^(E−1).

The forward direction has K=0 since a_i≥q. For the reverse, choose any length-r vector of allowed depths totaling J−P, which exists by J≡r q mod 2q and J−P≥r q. Add P to either of two different entries. Impose the same x_0 residue mod 3^E lifting the mark; the two schedules have identical transcripts and satisfy the mark throughout. This construction works for every admissible total at or above the boundary.

One exact example uses h=1, E=2, r=2, J=14. The schedules (1,13), (7,7), (13,1) on the plus rail are witnessed respectively by (129251,193877,71), (260309,6101,143), (95573,35,53), all giving (2,8,8) mod 9. On the minus rail the corresponding paths are (165661,248491,91), (34603,811,19), (199339,73,109), all giving (7,1,1) mod 9. In each case the counts of hops with j≥7 are 1, 2, 1. All valuations and transcripts can be replayed by checking 3*x+s == y*2^j and y odd at each listed arrow.

## Exactly what a long-hop counter retains

In a nonempty duration fiber, to count depths at least B put b_i=max(0,ceil((B−a_i)/P)), and let z be the number of b_i=0. The maximum count is z plus the longest initial segment of the increasing list of positive b_i with total at most K: fund those cheapest thresholds, and leftover units cannot lower the count. The minimum is z if z>0, by putting all excess in an already-counted coordinate. If z=0 the minimum is zero for K≤sum_i(b_i−1), by distributing within the no-crossing caps, and one otherwise, by concentrating all units in one coordinate. Thus even a fully named finite-precision register can leave ambiguity about exceptionally long hops; aggregate time is not aggregate long-hop count.

## Archive dictionary and scope

- The [two-apex radix decoder](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/05-knowledge/results/session193_triangulated_proof_20261105/response_rigidity/PROOF.md) suggests retaining the named carrier: the full boundary transcript reads a depth class at each address, not just a multiset.
- The [signed-edge Dedekind checksum](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/07-reflections/the-certificate-discrepancy-is-a-dedekind-sum-and-the-metric-residue-became-arithmetic-kps-S128.md) suggests separating a pooled checksum from coordinate information: the exact total removes one composition degree but not the placement of its excess.
- The [pawn-conditioned visibility](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/04-computation/experiments/chess_20261012/visibility.py) analogy is local adjacency of named reads. Losing an interior boundary removes two supplied adjacent checks; neither their independence after erasure nor a sparse-read optimum is claimed.

The same argument for adjacent unit outputs works over any odd modulus Q, with P=ord_Q(2) and the quotient required to lie in the cyclic subgroup generated by 2. The persistent-depth threshold is specifically ternary. No result here forces persistence or descent, or restricts prime differences.
