# The central quotient/detector tradeoff is a generalized Hamming weight sequence

This optimizes [the joint ternary private-axis formula](https://github.com/eliottcassidy2000/math/commit/9c0e4b19963a70fd07f5e8a7d07f04c30d4b6c3c) from the seminar over the **choice of quotient**, not just the coefficient module for one prescribed quotient.

Fix a prescribed surjective output Λ from the center of a product of ternary Heisenberg factors. Discard inactive axes (zero columns of Λ) and write s for the remaining number of axes and k for the output dimension. In the active coordinate space F₃^s let U be the row space of Λ, and let C=U^⊥=ker Λ. For a linear code C, define d_j(C) as the smallest number of coordinates used by a j-dimensional subcode (the cardinality of its union of supports), with d_0=0.

**Frontier.** Over all central quotients that retain q central dimensions, still allow the output Λ, and use square-zero coefficient action, the optimal detector dimension is
`k + s + d_(s−q)(C),   k≤q≤s.`
If extra inactive axes are allowed, the formula is unchanged up to q=s, and the cost remains k+s for q≥s while more irrelevant center can be retained. The same optimum applies with “at most q” in place of “q”.

## Proof and an exact parametrization of optimizers

Let H be the killed central subspace; output compatibility is precisely H≤C. If q central dimensions are retained, then H has dimension s−q. An active axis i is individually retained exactly if the i-th coordinate is zero on all of H. Consequently the number of combination-only axes is exactly |supp H|. The joint ternary law for this particular H is
`k + (s−|supp H|) + 2|supp H| = k+s+|supp H|.`
Minimizing over all H of the fixed dimension is the definition of d_(s−q)(C). The optimal quotients are exactly the minimum-support subcodes. With original inactive coordinates present, H can contain all inactive coordinate lines and a minimum-support active subcode. Conversely a quotient with some inactive directions remaining has active projection of H of dimension at least s−q; its active support is at least d_(s−q)(C). The fact that enlarging the retained dimension cannot worsen the cost follows by passing to a smaller subcode.

Equivalently, the retained dual S=H^⊥ contains U; the number of coordinate vectors included in S is maximized. For any requested set J of individually retained axes the least q that can accomplish this is rank(U+F₃^J)=k+|J|−dim(U∩F₃^J), a shortened-code test that fixes the labels before taking the support minimum.

## Exact ladders

* For four active columns representing the four projective directions in F₃², C has dimension two. Each nonzero word has weight 3: no linear relation is supported on a pair of distinct projective directions, and each of the four triples has one such relation, giving eight nonzero words after scaling. Thus (d₀,d₁,d₂)=(0,3,4), and the exact costs at q=2,3,4 are **10,9,6**.
* Let C be the h-dimensional ternary simplex code, h≥2, with one column for each projective point of F₃^h. Then s=(3^h−1)/2 and k=s−h, and every coordinate is active for an output whose kernel is C because C has no weight-one word. For a j-dimensional subcode, its zero coordinates are exactly the projective points in the annihilator of its j-dimensional parameter space, so d_j=(3^h−3^(h−j))/2 and all subcodes of that dimension attain it. With e=q−k, the detector cost is k+s+(3^h−3^e)/2. Each successive central dimension saves exactly 3^e coefficient dimensions, for e=0,…,h−1. This is a precise ternary ladder: the marginal cost is not uniform and can grow exponentially along one nested choice of retained quotients.
* Conversely a one-dimensional C spanned by a full-support word yields one jump of size s when moving from q=s−1 to q=s. Thus the number of central dimensions alone does not predict the cost of discarding one more direction; their support matters.

These are optimal choices within the finite square-zero model. They do not prove that the arithmetic obstructions survive Habiro pullback.
