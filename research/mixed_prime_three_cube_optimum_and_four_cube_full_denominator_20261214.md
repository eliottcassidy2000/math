# Three-cube optimality and a four-cube full-denominator improvement

This sharpens [Euler’s full-dyadic construction](https://github.com/eliottcassidy2000/math/blob/f64b1807e3ca487392c994149941aea87d5171a9/research/mixed_prime_full_dyadic_denominator_every_dimension_20261214.md) and explains the [first 2,3,5 quarter](https://github.com/eliottcassidy2000/math/blob/902e26113ba4b4e398eebe1623f5a3ee5e586b9c/research/mixed_prime_first_quarter_cost_2_3_5_20261214.md). Work in one prime-free block in the normalized array units. An elementary cube is the standard signed {0,1}^s cube translated by a vector of nonnegative exponents. Its amplitude must be divisible by the product of the sheet primes to those exponents, taking the top corner in the site divisibility condition.

## Euler’s family is optimal among all trades using at most three cubes

Write a signed amplitude after absorbing the translation sign, so overlapping cubes have the same checkerboard background sign. In any direction at a site, an individual cube contributes exactly once, either to the outgoing prefix (its lower endpoint) or with reversed sign to the incoming prefix (its upper endpoint). The direction cost is the sum of the absolute grouped amplitudes. Where only two distinct cubes meet, some direction distinguishes their endpoints, so the maximum pays the full absolute weight. Coincident cubes are combined.

With three cubes, only their common intersection can contribute a correction. If empty, cost is integral. If their anchors agree in c coordinates, the intersection has 2^c sites; the relative grouping and correction are identical at all those sites. The correction at one site is even, so for c≥1 the full denominator 2^(s−1) is impossible.

Thus the anchors vary in every coordinate, and in each coordinate they take exactly two adjacent values. There is one common site. The signs must not all agree. Call the same-sign pair the majority. If the majority anchors agree in some coordinate, the minority is alone on the other side there and that direction has no loss. Consequently the majority anchors must be opposite corners of the binary anchor box. The distinct minority anchor shares an endpoint with each majority cube somewhere, and the loss, minimized over the directions, is twice the smallest magnitude of the three amplitudes. This is the complete three-cube characterization: positive loss of odd half-loss at a unique site is necessary and sufficient for the full denominator.

For any fixed translation arrangement of this shape, the cost is the sum of the three magnitudes minus their minimum divided by 2^(s−1). It increases with each magnitude. Let a,b be the products of the primes in the two complementary coordinates selecting the two majority anchors from the bottom of their box. Moving the box down can only reduce lower bounds on all amplitudes. If a,b>1, the minority at the bottom is different from both and has unit amplitude; this achieves the initial Euler cost

    1 + a + b − 1/2^(s−1).

If one of a,b equals 1, the other is the product P of the entire bank and a distinct minority costs at least 2, which cannot beat a nontrivial split because a'+b'≤P for any nontrivial a'b'=P. Blocks other than b=1 scale the same norm by an integer and cannot improve the minimum. Splitting at most three cubes over different prime-free blocks produces no denominator defect at all, as no block then contains three cubes. Hence the optimum for at most three cubes is attained by the product split of minimum a+b, and no one- or two-cube array has a fractional normalized cost.

## A four-cube star improves every triple of sheet primes

More generally partition the s sheet directions into m nonempty groups of sizes n_g and products a_g. Use a base cube of opposite signed amplitude −c (c≥1) and add one cube of positive background amplitude a_g shifted in its group. For a given site of the base cube, let I be the groups on which every coordinate is one. These are exactly the shifts meeting the base there. At a direction within an active group g, that shift is on one endpoint and every other shift and the base are on the other. Directions outside I do no better. Choosing the largest active amplitude minimizes cancellation. The local loss is

    2 min(c, sum_{i∈I} a_i − max_{i∈I} a_i),

with loss zero for empty or singleton I. Off the base, a site belongs to at most one shifted cube, because any exponent two belongs to exactly one group. Thus the exact normalized cost is

    c + sum_g a_g
    − 2^(1−s) sum_{I⊆[m]} min(c, sum_I a − max_I a)
                                   ∏_{j∉I} (2^{n_j}−1).

For three groups ordered a≤b≤d, the undivided loss sum has parity min(c,b)+min(c,a+b): the two pairs with smaller entry a have odd multiplicities and cancel modulo two. The smallest c with odd loss is b+1. That choice also minimizes cost among c with full denominator in this family: the proportion of sites with at least two active groups is at most one half (each indicator is independently at most a fair bit), so increasing c cannot decrease the formula. This works in any dimension with at least three axes.

In particular, for three individual primes p<q<r the four-cube choice c=q+1 has full denominator four and exact cost

    r + p/2 + 3q/2 + 3/4.

The best three-cube split for those primes is r|pq, at cost r+pq+3/4. The improvement pq−p/2−3q/2 is positive for every p≥2,q≥3. For 2,3,5 the four-cube construction is the unique known minimizer from the finite exhaustion: the signed coefficients of its untranslated and three single-axis translated cubes are −4,−2,−3,−5 before absorbing the shift signs. They are recovered by the full three-direction outgoing prefix of the minimizing array. Thus the apparently irregular first quarter is a balanced local three-shift mark with one paid base cube, not a separate numerical coincidence. For other prime triples this is an explicit upper bound on the first quarter, not a global minimality claim.

## Odd-dimensional singleton stars and the median rule

[Euler’s concurrent unit-star law](https://github.com/eliottcassidy2000/math/blob/48a426be8ba2ff7a790c22ce1c4de387766b1ae7/research/mixed_prime_star_cube_linear_cost_full_denominator_20261214.md) uses a unit base for even numbers of groups and merges a pair of shifts when the number of groups is odd. A larger base can fix odd parity **without merging any shifts**.

Let the number s of singleton shifts be odd, and let p<q be the smallest two primes. For an active subset I, put R(I)=sum_I a−max_I a, or zero for empty I. There are N=2^s−s−1 positive residuals, an even number. The only positive residuals at most q are p and q: a subset of size at least three has residual at least p+q. There are s−1 subsets with residual p and s−2 with residual q. Thus the smallest positive c giving odd loss numerator is c=q+1: for c≤q everything below c has even multiplicity, while at q+1 the odd number of residual-q pairs changes parity. The exact cost at this choice is

    sum p_i − (q+1)
      + [(q+1)(s+1) + (q+1−p)(s−1) + (s−2)] / 2^(s−1).

Indeed, compared with c on all N positive residuals, the two shortfalls are c−p and c−q with the indicated multiplicities. The resulting numerator has odd parity. For every odd s≥5 this cost is strictly below sum p_i, since the bracket divided by q+1 is less than 2s+(s−2)/(q+1)<2^(s−1). Euler’s merge-two unit star costs at least sum p_i in this range: it increases the shift sum by pq−p−q≥1, and the correction for a unit base is strictly less than two. Hence the unmerged weighted star strictly improves the merge-two bound for all odd s≥5. For s=3 it gives the four-cube formula above.

For arbitrary groups, view R as a multiset on the 2^s base sites, using the multiplicities in the exact formula. If C(c) is the cost at base amplitude c, then

    C(c+1)−C(c) = 1 − #{sites with R>c}/2^(s−1).

Thus the unrestricted optimum is the median of the residuals (with the full interval allowed in case of a plateau). The full denominator requires the additional mark sum min(c,R) odd. Since C is convex in c, the constrained optimum is the cheapest of the closest eligible amplitudes on either side of the median interval, or any eligible amplitude inside it. The same upper-tail count simultaneously updates the cost and the parity. This is a finite weighted median rule on active subsets, not a claim of an efficient algorithm for all subset sums or of optimality over arbitrary arrays.
