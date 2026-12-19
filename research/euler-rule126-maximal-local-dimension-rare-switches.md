# Rule 126: the opposite local-dimension endpoint is rare switching

For both Rule 126 column laws the largest ordinary local dimension is η=log₂ρ≈1.832506, where ρ=(3+√17)/2. An address attains η exactly when the density of changes between adjacent bits tends to zero. This is the dual endpoint to the [rare-repeat characterization of the minimum](https://github.com/eliottcassidy2000/math/blob/d933134ffba9a61f64f337c7b187eb90a5e61d51/research/rule126-local-dimension-rare-repeat-classification.md).

Use M₀,M₁ and the 17-state table in the [interior modulus note](https://github.com/eliottcassidy2000/math/blob/05670feadd4b47c70e60247da473ae05151dfa5b/research/rule126-stationary-frontier-quantitative-interior-modulus.md). Let S count changes in a length-n word, and l₁,…,l_(S+1) be lengths of its constant runs. Under either law its cylinder mass satisfies

    c ρ^(−n) 2^ceil(S/2) ≤ μ(I) ≤ C ρ^(−n) ∏_j(3 l_j)
                                     ≤ C ρ^(−n) (3n/(S+1))^(S+1).

For the lower bound mark the two anchor states {1,5}. Each digit has a transition from either anchor back to that set; either two-digit switch 01 or 10 has two distinct paths from either anchor back into the set. Both terminals equal one on the anchors, and the Perron measure gives positive mass to state 1. At least ceil(S/2) of the switch pairs can be picked disjointly (the pair starts form a subset of a line; greedily take every other adjacent one). Chaining the anchored paths gives the lower bound.

For the upper bound drop the two dead states 2 and 6. In either constant digit matrix the row sum of its l-th power is at most 3l for l≥1. For digit 0, the vector on all live states is, for l≥2 (dead entries kept as zeros),

    (3l,3l,0,2,1,3l,0,2,3(l−1),1,1,3l−1,3l−1,1,1,1,1).

The l=2 case and one multiplication certify the formula by induction; l=1 has maximum 3 by inspection. For digit 1 interchange the coordinates 4 and 8, 11 and 13, and 12 and 14 in this displayed vector. The same base and induction check applies. Multiplying the constant-run bounds and applying AM–GM yields the upper estimate.

The ball version follows by adjacent dyadic addresses: incrementing or decrementing a binary word changes the number of switches by at most two, flipping a pivot and constant suffix, and passing a bounded number of additional digits also changes the count by at most a constant. A ball at radius 2^(−n) contains a level-(n+1) cylinder at its center and meets a bounded number of level-n cylinders. Thus S=o(n) implies local dimension η. If limsup S/n>0, the lower mass bound along that subsequence forces dimension strictly below η there. The point set is uncountable and has Hausdorff dimension zero by the same low-entropy count as for repeats, now applied directly to switch masks. The bitwise alternating mask exchanges the two extremal address sets, but this does not assert a measure-preserving map between them or any Rule 30 prize result.
