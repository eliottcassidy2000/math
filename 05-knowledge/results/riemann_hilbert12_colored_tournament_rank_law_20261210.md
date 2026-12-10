# Exact colored-tournament rank probabilities for primes 3 mod 4

Let p₁,…,p_r be uniformly sampled ordered distinct primes up to X, all 3 mod 4, with r≥3. Attach the color given by 3 or 7 mod 8. Let R be the maximal central elementary quadratic rank over K=Q(√p₁,…,√p_r) that is cyclotomic-disjoint and unramified at *all* places over K. Write

    B=binom(r,2)−r,    q=2^(1−r),    t=(r−1)2^(2−r).

For fixed r, or r=o(√log X), the arithmetic probabilities equal the following random-tournament probabilities to uniform relative error o(1) whenever the probability is positive:

| Value of R | Limiting probability in the colored model |
|---|---:|
| B−1 | 1−(r+1)q |
| B | (r+1)q−r q²(1+t) |
| B+1 | r q²(1+t) |

A zero entry means that rank is impossible, not just asymptotically rare. For r=3, for example, the respective probabilities are 0, 5/8 and 3/8. In the growing-r range the dyadically penalized value B−1 is typical, and the maximum-rank event is of order r·4^(−r), much rarer than the presence of a sink alone.

## From the local rows to a colored tournament

Use the [odd-prime and dyadic local rows](https://github.com/eliottcassidy2000/math/commit/64d5ae1c56804afb3bca6ee64b9a2d3767b987f2) and the [real twist repair when a prime is 3 mod 4](https://github.com/eliottcassidy2000/math/commit/c3af2a556cf660a986c169dc842ea2f1e9ebc6a4). Orient i→j when (p_j/p_i)=−1. Reciprocity makes exactly one orientation present. Each commutator variable belongs to one outgoing row, so the row conditions are even outdegree among selected arcs at each vertex. They are independent except for the absent row at a sink (at most one). This yields dimension B+s before the dyadic condition, with s the sink indicator.

Write b_i=1 for color 3 and zero for 7. The dyadic row weights arc ij by b_i+b_j. Its tail contribution cancels by the even outgoing row, leaving the head color. This row is independent exactly when some outgoing neighborhood contains both colors, since the odd-condition space is a direct sum of even subspaces on the outgoing sets. With δ the indicator of a mixed outgoing neighborhood, the rank is B+s−δ.

If both colors have at least two vertices, choose in each color a vertex with an outgoing neighbor of its own color. The arc between the two chosen vertices yields a mixed outgoing neighborhood at its tail. Thus δ=0 only in the all-one-color or singleton-color cases. In the latter, the singleton vertex b must beat every nonsink of the other-color subtournament, and this condition is sufficient.

## Enumerate the two rare events

In the independent uniform tournament and fair-color model, P(s=1)=rq. All vertices have the same color with probability q; there δ=0 and the sink probability is still rq. There is a singleton color with probability rq. In its other-color subtournament the sink probability is t. If that subtournament has no sink, δ=0 exactly when b beats all r−1 other vertices (probability q), and the full tournament has no sink. If it has a sink, δ=0 requires b to beat the r−2 nonsinks (probability 2q); exactly one of the two orientations of the remaining comparison keeps the full sink. Consequently

    P(δ=0)=q+r q²(1+t),
    P(s=1 and δ=0)=r q²(1+t).

Taking the distribution of s−δ proves the table. As a finite check, over every tournament and coloring at r=3,4,5, the three count triples are (0,40,24), (384,528,112), (20480,11328,960).

## Return to primes with one simultaneous cutoff

Condition on any prescribed color vector (the residues mod 8). The [quadratic-large-sieve argument for simultaneous primes](https://github.com/eliottcassidy2000/math/commit/91e6fdbf31adeeaf89d1aa3a13f6a6504d634a84) applies to these restricted weight sequences without change. Reciprocity for primes 3 mod 4 contributes a fixed sign when reversing the orientation convention, harmless to the bilinear bound. Thus every labeled tournament conditional on the color vector has the uniform probability up to relative error O_ε(2^binom(r,2) X^(−1/2+ε)), uniformly over all vectors.

The fixed-modulus prime number theorem gives the color vector probability 2^(−r)(1+o(1)) uniformly in the stated range: the two residue classes have asymptotically equal size with a classical effective error for modulus 8, and excluding repeated primes changes the probabilities by O(r² log X/X). Uniform relative control on the joint atoms transfers to all the (including rare) events in the table. The arithmetic conclusion concerns central elementary quadratic extensions of these prime bases, not arbitrary finite Galois extensions.
