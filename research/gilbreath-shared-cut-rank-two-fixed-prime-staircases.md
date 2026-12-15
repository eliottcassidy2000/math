# Two independent shared-cut forms suffice for arbitrary fixed-prime staircases

The [rank-one classification](https://github.com/eliottcassidy2000/math/blob/9c3660f5775db5fcd366c163debc3030cac3ab26/research/gilbreath-shared-cut-rank-one-two-power-classification.md) permits at most one Pareto point with optional labels at any prime, or two with mandatory labels. The threshold is sharp: **rank two suffices for arbitrarily many Pareto points, even at a prime fixed in advance**. All jump entries are positive. These are synthetic shared-copy banks, not realized prime-gap charts.

## Construction

Fix a prime p and strictly decreasing positive integers K_1,...,K_l all coprime to p. Choose T so P=p^T>K_1^2+1. Use two labels in each tier j=1,...,l, with two independent forms L and M. The pair (L coefficient, M coefficient) of the two labels is

    (p^(jT−1), P^(j−1)),
    (p^(jT−1), (P−K_j+1) P^(j−1)).

Use jump rows L,(1+p)L,M with desired jumps u,u,0 and u!=0. The rank is exactly two: in each tier the L coefficients agree while the M coefficients differ. For modulus p^a the conditions are precisely v_p(L)=a−1 and M=0 modulo p^a. For arbitrary composite modulus, projecting to its p-primary part preserves the nonzero verdict: p·u=0 forces all of u to live there. Hence no other prime or composite can dominate the resulting prime-power points.

## Exact frontier

At p^(jT) take K_j−1 copies of the first label in tier j and one of the second. All other copy counts are zero. Then L=K_j p^(jT−1), while M=P^j. The verdict is nonzero precisely as needed, and rank is K_j.

Conversely consider an optional portfolio of total rank at most K_1. Let j be the smallest occupied tier, and let x,y be its two copy counts. Since 0<x+y<=K_1<P, the later tiers cannot cancel its leading base-P block in L. In particular v_p(L)>=jT−1, so any feasible exponent a is at least jT. Reduction of the M equation modulo P^j now forces

    x−(K_j−1)y = 0 modulo P.

If x+y<K_j, the absolute value is <P and equality over the integers would require either x=y=0 or x+y>=K_j, a contradiction. Thus any feasible pair of modulus and rank in this budget is weakly dominated by (p^(jT),K_j). Portfolios bigger than K_1 are dominated by the first listed point, since no exponent below T is possible even at higher rank: all coefficients of L are divisible by p^(T−1). The l exhibited points, strictly increasing in modulus and strictly decreasing in rank, are therefore the **entire** optional Pareto frontier.

For mandatory labels, duplicate each of the 2l columns P^l times as separately named marks. The mandatory all-one contribution vanishes in both forms modulo every p^a with a<=lT. Extra ranks in this range have exactly the optional problem. Consequently all l displayed points persist after adding the mandatory floor to their ranks. Larger moduli can add Pareto points but cannot dominate these, and no additional independent form was used. This is an existence construction, not a claim that the duplication is efficient.

At the fixed prime 3 take T=4 and K=(7,4,1). The exact optional frontier is (81,7), (6561,4), (531441,1). A replay enumerated all 1,716 copy vectors of sum at most seven and checked exponents 1 to 20. Exponent 13 also works at rank three but is dominated by exponent 12 at rank one.

The [earlier many-row staircase](https://github.com/eliottcassidy2000/math/blob/284bfb56c3dfd2ff0abdd5196066e11c2cd9fa9b/research/gilbreath-shared-label-arbitrary-prime-power-pareto-frontier.md) uses extra row forms to enforce the tiers. Here the nonnegative copy budget makes lower base-P digits unable to hide behind carries, so the two forms suffice. This is analogous to [bounded integer lifts in the atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md), where integer budget feasibility is stronger than residual compatibility alone.
