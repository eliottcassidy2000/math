# Forbidden crown rectangles: many-color compression and integral one-color capacity

The [three-color compression and shadow theorem](https://github.com/eliottcassidy2000/math/blob/4635eddada072113cf4dd5d0e64604b084b532ed/research/gilbreath-crown-all-width-zero-rectangle-compression-shadow-proof.md) combines two claims. The ordinary-cardinality compression works in every number of colors, but the hidden-rank shadow is genuinely different once there is a fourth color.

Let both shores consist of width-K compositions into m≥3 colors. A cell is forbidden if some coordinate sum exceeds K. For ordinary cardinality, every all-forbidden rectangle can be replaced, preserving both sizes, by one that uses just one forbidding color. Consequently the sharp ordinary product is

    binom(floor((K−1)/2)+m−1,m−1) · binom(ceil((K−1)/2)+m−1,m−1).

## Compression with any number of fixed coordinates

Reserve color z and push one other coordinate x into z on both shores. Fix all remaining coordinates on each shore; write q,r for the two sums left over for x and z. If some fixed coordinate already violates, the move changes nothing relevant. Otherwise for a right x-value b in [0,r], the left x-values compatible at both moving colors form

    [max(0,q+r−K−b), min(q,K−b)].

If q+r≤K, the whole two-coordinate product is compatible, so such a nonempty pair of slices could not occur. Otherwise the union over a nonempty right slice Y has size at least |Y|+K−r unless it covers [0,q]. To check this, group its intervals into connected components. A component built from k intervals with extreme b-values u,v has size min(q,K−u)−max(0,q+r−K−v)+1. With neither end clamped the size is 2K−q−r+v−u+1≥K−r+k, since q≤K. With only the upper end clamped it is K−r+v+1≥K−r+k. With only the lower end clamped it is K−u+1≥K−r+k. Both clamped would cover the domain. Summing over components gives the claim. Thus nonempty slices X,Y in an all-forbidden rectangle satisfy |X|+|Y|≤q+r−K+1. Replace each by its initial segment: every new pair has x sum≤q+r−K−1, so z violates.

Iterate for every x other than z. The sum of all z values strictly increases on a nontrivial change and is bounded. The resulting shores are coordinate downsets off z. If some pair violated a different color, decrease that color to make its sum exactly K. All the other off-z sums stay below K, and the new z sum is at most K because the combined total is 2K. This contradicts forbiddenness. The resulting shores lie in high-z simplices with thresholds C,D, where C+D≥K+1. Optimize the product of the two simplex counts by making the two residual widths K−C,K−D differ by at most one: the ratio of successive binomial coefficients decreases.

## The hidden-rank frontier when the forbidding color is fixed

For m≥4, inside a high-color simplex a_z≥C≥1, put w=K−C. Its integral hidden read rank is exactly

    binom(w+m−1,m−1) − (w+1).

Indeed on the exterior face a_z=0, an additive function vanishing there forces every other color to have the same affine slope, using three colors for the unit-transfer comparison. Gauge it to zero. On each slice a_z=t<C its remaining constant must be zero. Thus the additive functions supported in the simplex are exactly the indicators a_z=t for C≤t≤K. Over every field they give independent constraints, and over the integers they require exactly one omitted address per slice: prescribed other values extend by making each slice sum zero. The marginal lattice is saturated by the [integral inventory bank](https://github.com/eliottcassidy2000/math/blob/b489b4e08a3e7edf472535e520b2ed81072d93d5/research/shannon-gilbreath-crown-unimodular-inventory-bank-arbitrary-boolean-surgery.md); equality of ranks over all fields makes the read image saturated, so this extension really lifts integrally.

For example at K=8,m=4, thresholds 5 and 4 give ranks 16 and 30, admitting 480 arbitrary additions. They give the sharp fixed-color product: writing F(w)=binom(w+m−1,m−1)−w−1, the sequence F(w) for w≥1 is log-concave. To see this, F(w)/(w+1)= [∏_(j=2)^(m−1)(w+j)/j]−1. If P(w) denotes the product then P(w+1)/P(w) decreases in w, and (P(w+1)−1)/(P(w)−1)=1+[P(w+1)/P(w)−1]/[1−1/P(w)] also decreases. The additional factor w+1 is log-concave too.

This also pinpoints the obstruction to a direct lift of the three-color shadow. For four colors and threshold 5 at width 8, deleting two distinct units gives exactly the width-six high-color simplex with threshold 4: it has just 10 addresses, but the integral hidden rank is 16. Ordinary compression therefore gives the unrestricted upper bound 20·35=700 at this width, while 480 is attained and optimal for a fixed color. The unrestricted many-color hidden frontier is not settled by this argument. This is a finite compatibility model, not a statement about prime adjacency.
