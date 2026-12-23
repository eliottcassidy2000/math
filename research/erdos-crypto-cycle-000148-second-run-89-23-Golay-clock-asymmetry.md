# 000148 — exact second binary-run extremum and the 89/23 Golay clock asymmetry

Cycle 215/223. Independent arithmetic; follows 147's fixed-weight convex gap theorem. For 2≤w≤L−2, among all length-L circular binary words of weight w whose ones are NOT a single contiguous block, the exact minimum of mean x(1−x) is

G(L,w) + (1−2^(1−w))(1−2^(1−(L−w))) / [3 L (1−2^(−L))].

Equality iff the circular word has two runs of ones, one a singleton, separated from the other by a single zero on one side (the other zero run has all remaining zeros). This is the exact next value, not only an inequality.

Proof. Set S=L−w≥2, g_i=1+t_i with t_i≥0,sum t_i=S. Excluding a contiguous block imposes t_i≤S−1. The convex oriented-pair objective of 147 is strictly convex on this truncated gap simplex, so any maximizer is a vertex. The vertices have exactly two positive coordinates S−1 and1 (or two ones at S=2). In the r-gap windows write C_r for the number containing both of these sites. Each site belongs to r windows, so r−C_r windows contain each one alone. Compared to the contiguous maximum, the loss from the r-gap contribution is exactly
2^(−r)(r−C_r)(1/2−2^(−S)).
For each r=1..w−1, r−C_r≥1; simultaneous equality is attained by adjacent sites and requires adjacent sites (use r2 if w≥4; at w2,3 every pair adjacent). Sum the losses, obtaining (1/2−2^(−S))(1−2^(−(w−1))). The factor converting pair-objective loss to mean g is 2/[3L(1−2^(−L))]. This gives the displayed expression and equality statement.

## A genuine connection to 89 and Golay's 23
For the actual binary period of 1/p with L=ord_p(2), nonwrapped integer B=(2^L−1)/p is odd and <2^(L−1). A second-extremal word must therefore have B=2^(w+1)−3 or B=3·2^(w−1)−1, according to which run is first. This turns the second-run condition into an exact divisibility chart. Trial-certified scan all primes 3≤p≤30000 (iterate doubling to obtain L, then compute B exactly; compare the two formulas) finds exactly ONE hit:
p=89, L=11, B=23=10111₂, w=4.
Its companion p23 has L11, B89=1011001₂, w4 but THREE circular one-runs, and is not extremal. Both share 2^11−1=2047=23·89, and binary Golay's 23 centroid cells each contain 89 nonzero syndromes. Now there is an exact new asymmetric property of the same cofactor pair: the 89 denominator, not 23, is the second optimum in the dyadic-capacity fixed-weight clock. This does not identify a Golay map with the capacity model.

Exact orbit numerators Σ_v v(p−v) are 1012 for p23 and12104 for p89. Corresponding uniform-arity limiting means from 145 are 3542/5566 and61944/86152. Their different means and run classes are structural, not merely shared factors. No claim of uniqueness beyond p≤30000.

Roots:
* [Euler Golay89 two 55|34 splits](../05-knowledge/results/euler_golay_89_coboundary_and_two_canonical_55_34_splits_20261212.md): the same cardinality hides different named supports.
* [Three prime clocks 23,89,3851](../05-knowledge/results/three_prime_clocks_23_89_3851_pythagorean_fold_20261208.md): the binary and ternary cofactor fork at exponent11.
* [Exotic surgery23 computation](../05-knowledge/results/surgery_exotic_23.out): 2047 and its 23·89 decomposition occur in the arithmetic numerator of bP_24.
* Lagrange's Golay89 Mathieu-centroid torsion seam is the peer connection: 89 is a genuinely named cell count, while the new run extremum picks which cofactor is denominator.

This is finite/modular extremal structure, not a proof of Erdős592, Golay-related rank conjectures, or Fermat-prime finiteness.
