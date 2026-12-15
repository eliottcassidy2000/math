# Sign-free Gilbreath residue languages beyond modulus three

The [exact ternary language](https://github.com/eliottcassidy2000/math/blob/1983fd8853c5158a9ecc869265740b8be06f0f91/research/gilbreath_mod_three_exact_sign_relaxed_residue_language_20261215.md) turns a zero run into a forbidden-block problem without specifying the gap shape. At the second folded row there is an equally exact finite-state description for **every odd prime**. In particular modulo five it gives an exponential rate about 0.42480 per cell under uniform unit residues, with no law assumed for the comparison signs.

## Exact second-fold language

Let a₀,…,a_(m+2) be prime-coordinate residues, required nonzero in F_p. These are the m+3 positions supporting m consecutive zero cells in fold row 2 (row zero is the full-gap row). Put
```
b_i=a_(i+2)−2a_(i+1)+a_i,    0≤i≤m.
```
There exists a positive integer gap tape with the given residue word and a zero run modulo p at row 2 **iff** either all b_i are zero, or all b_i lie in one pair {c,−c}, c≠0. Necessity is that the m+1 first-fold entries must all have the same residue c. Conversely, choose the first-fold sign at each site so its value is c. Arbitrary prescribed finite strict sign arrays can be realized over the positive reals by backward signed integration with sufficiently large additive constants at each row. Dilate to make the comparisons strictly separated, then round each prime coordinate to its required residue class; bounded rounding does not change those signs or positivity. The result is an integer tape, **not a prime existence statement**.

For a fixed nonzero c, scale the residues by c⁻¹. The transition graph has states (a,b)∈(F_p^×)² and arrows
```
(a,b) → (b,2b−a+1), (b,2b−a−1)
```
whenever the last coordinate is a unit. Write W_p(s) for its number of s-step walks, with any initial state. The c-pairs are disjoint, and the zero case is an arithmetic progression avoiding 0. Therefore the exact number of sign-relaxed residue words is
```
(p−1)[1+max(p−m−3,0)] + (p−1)W_p(m+1)/2 .
```
For p=3, a nonzero second difference is precisely the condition that its three unit residues are not all equal. This recovers the depth-two instance of the ternary language. For p≥5 the outdegree bound 2 already gives exponential scarcity among uniformly sampled unit residue words, even when an adversary may freely choose all signs.

## The eight-state calculation at five

Quotient the p=5 graph by simultaneous negation of the pair; each orbit has two states. In the order (1,1),(1,2),(1,3),(1,4),(2,1),(2,2),(2,3),(2,4), the lists of outgoing state indices (one-based) are
```
2; 6,8; 5,8; 2,4; 1,4; 5,7; 6; 3.
```
The graph is strongly connected and has a self-loop. Its Perron root is ρ≈1.6991910607, the largest positive root of
```
x^8−x^7−2x^6+2x^5−x^4−2x^3+3x²+x−1.
```
For example the full-graph walk counts at s=0,1,2,3,4 are 16,26,44,74,126. Perron–Frobenius now gives probability Θ((ρ/4)^m) for the sign-relaxed event under iid unit residues. That is an upper bound in any actual-gap model with the same residue-word law; it is not the chamber-conditioned probability, which may be smaller. The earlier [triangular chamber bound](https://github.com/eliottcassidy2000/math/blob/0e0bb6a653c2f403cb8ecfc8d82ba06567604ebe/research/gilbreath_small_modulus_run_residue_entropy_and_exact_laws.md) has a different premise and rate.

## A general sign-blind bound without assuming a fixed chamber

At depth d≥1 the zero run forces m+1 cells in row d−1 to have one constant residue c. For any one supporting cell, there are at most 2^(d(d−1)/2) choices of signs in its entire depth-(d−1) cone. For each such choice, the new rightmost prime residue is uniquely determined by c and the already exposed residues. Therefore if every next residue has atom probability at most θ after exposing earlier **residues alone**, the whole sign-relaxed run has probability at most
```
p · min(1, 2^(d(d−1)/2) θ)^(m+1).
```
The local sign choices can be overcounted independently because this is an upper bound, not a construction. The estimate is useful when the alphabet is sufficiently large relative to a fixed depth. At the smallest alphabets, actual automata such as the ternary language or the p=5 graph provide better information.

Fixed-window unit-residue equidistribution is conjectural for consecutive primes; an entropy estimate uniform at growing length is stronger. The [unconditional large-modulus sieve](https://github.com/eliottcassidy2000/math/blob/c1cacc9c6d3883bb5359070266e063c92b9a8fd1/research/gilbreath_adaptive_modular_multiplicity_distinct_endpoint_support.md) works on actual windows but does not supply this small-modulus hypothesis. Nothing here reaches the wall from 2.
