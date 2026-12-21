# A tournament model of the communication budget in the Tate preprint

Section 1 of the [Tate divisors preprint](https://raw.githubusercontent.com/openai/math/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex#L270-L289) proposes a specific contradiction, rather than a bare count of algebraic cycles: a nonalgebraic class gives Brauer classes of growing order; vanishing of sections provides a rank gap; tensor powers amplify the gap; and transport through a comparison family would exchange long messages at too little cost. The argument rates the error by matrix rank, and its geometric gluing lemma is essential. The following is an independent finite blackboard model, not an audit or a proof of the geometric lemma.

## Exact cyclic exchange bound, with only local outputs

There are r≥2 parties, each holding an independent uniform m-valued label. They broadcast at most c bits in total, with speakers determined by the transcript. At the end party i must know the label of party i+1 cyclically. Outputs may depend privately on the party's own label; they need not be public. For a fixed transcript the inputs form a box A_1×…×A_r. On successful inputs in that box one coordinate determines all others, because the next coordinate is a function of the current one and the fixed transcript. Hence the number of successful tuples in the box is at most min_i |A_i|, which is no more than the geometric mean of the side lengths. Hölder across the at most 2^c disjoint boxes gives

    success ≤ (2^(c/r)/m)^(r−1).

Truncate the bound at one. Conditioning on the random coins shows the same bound for randomized protocols with worst-case bit budget, even with private coins. For m=2^k and c=rj (0≤j≤k) it is exact: everyone publishes j coordinates; everyone guesses that the other party's unrevealed coordinates match their own. The cycle is correct exactly when all r unrevealed suffixes coincide, which has probability 2^(-(r−1)(k−j)).

For two parties this bounds ordinary exchange, including approximate exchange. For three parties this is cyclic transport around an oriented triangle, rather than three independent pairwise comparisons: once the transcript is fixed, the successful assignments must close around the whole cycle. Reversal of the cycle has the same cost. A union of disjoint cycles would no longer have the one-coordinate property; its count would instead have one free coordinate per cycle.

## Realization by marked tournament tilings

Fix the Hamiltonian spine in a labeled n-vertex tournament. To store one k-bit input at each party, pick r disjoint sets of k unconstrained arcs, fixing every other arc. This is possible whenever r k≤(n−1)(n−2)/2. Cyclically transporting each marked arc bank to its preceding party gives precisely the above model. Forgetting the named arcs, or asking only for a single Hamiltonian-path count, changes the function: it gives no reason to apply the exchange bound. The necessary bridge for a Chan–Pak argument would be an actual completion family whose prescribed outputs let each party reconstruct the intended neighboring register. Counting tilings or observing a rank drop without that decoding requirement is not enough.

There is also an exact diagonal rank interpretation: for a fixed protocol let the diagonal operator mark successful inputs. The rank fraction of its complement is precisely the error fraction, over any field. This gives a literal finite rank-fraction version of the bound for diagonal contracts, including tensor products (rank fractions of independent diagonal contracts multiply). It does not imply the preprint's lower bound for arbitrary noncommuting linear operations.
