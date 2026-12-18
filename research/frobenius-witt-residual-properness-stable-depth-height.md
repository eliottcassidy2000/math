# The split-Witt residual is proper downward on rational marked configurations

For fixed even jet count d≥4 and g=3d/2 named rational points on the projective line, write U for the [normalized finite residual Euler product](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9eda9f20a45a95d50d244b5e30fb4d9151822836/sources/frobenius-witt-projective-normalized-euler-product.md). The [local forest estimate](https://github.com/eliottcassidy2000/math/blob/83e8d0d23d3a3e9aeafce7fd9994f8dafe110a14/research/frobenius-witt-graphic-forest-factor-uniform-euler-upper.md) gives more than a global upper bound. In this split model U tends to zero along any sequence escaping every finite set of rational projective configurations. In particular each positive superlevel set is finite modulo labeled PGL₂(Q), and the global maximum is attained.

## The charged tree height and a uniform error

In an integral chart at p, retain clades C of sizes 2 through g−2 with lengths l_C. These are the internal edges of the unrooted marked residue tree, with parallel complementary descriptions of the same edge contributing their combined lengths. Common depth and the path towards a lone leaf are uncharged. Define

    S = log B = Σ_p log p · Σ_charged C l_C,
    E = Σ_p log p · Σ_charged C γ(|C|) l_C,
    γ(h) = [h(g−h)/(g−1) − 1_(3 does not divide h)]/3.

These are intrinsic: cyclic rerooting reverses the side of an edge, and γ(h)=γ(g−h). Equivalently the additive tree, stripped of its terminal paths, is read by valuations of cross-ratios. For a split of at least two leaves on either side, a quartet with a pair on each side reads the length of the path between its two branch vertices. Choose the two leaves on each side from distinct branches at the endpoint of the split edge to attain its length exactly. The clade formula for this read is obtained by expanding the four pair-difference valuations. If a chart inserts a bivalent vertex, the two lengths add and the same read is unchanged.

Uniformly over these rational configurations,

$$
\log U=-E+O_g\!\left(1+\frac{S}{\log(2+S)}\right).
$$

Indeed the local estimate is log U_p = −log p·Σ_C γ(|C|)l_C + log P_p + O_g(1), with P_p the weighted forest factor. At unchanged primes beyond the fixed cutoff the factor is exactly one. At charged primes, 0≤log P_p≤Σ_C log(1+l_C). Split at p=√S for large S. The small-prime terms and their O_g(1) constants cost at most O_g(√S log(2+S)), since there are O_g(1) clades per prime and every length is O(S). For the large primes, log(1+l)≤l log 2, and total counted lengths are at most 2S/log S. Each charged prime contributes at least one such length, which absorbs the summed O_g(1) constants as well. The finitely many uncharged small primes are uniformly bounded in both directions by the same local estimate. This proves the error bound without any prime distribution estimate.

For 2≤h≤g−2 the smallest charge is γ_*=(g−3)/(3(g−1)), attained at a pair split. It follows that U≤B^(−γ_*+o_g(1)) uniformly as B→∞. This is an upper decay exponent; it does not claim every family has the same exponent.

## Recovering a height bound from the tree

Normalize three distinct named nodes to 0, 1, ∞. Each other coordinate is a rational cross-ratio r. At p, the contribution of a clade to v_p(r) is the signed sum of its four pair incidences. This sum is zero unless the clade contains exactly two of the four names, and its absolute value is at most one. Such a clade is charged. Consequently

    Σ_p |v_p(r)| log p ≤ S.

In particular the rational height H(r)=max(|numerator|,denominator) in lowest terms is at most B. For any fixed bound on B there are only finitely many tuples of these normalized coordinates. Hence any sequence of distinct labeled projective configurations, except for finitely many repeats of any one bounded collection, has U tending to zero. Equivalently the set U≥ε is finite for each ε>0. Pick any rational configuration and take its positive U as ε; a maximum over that nonempty finite set is a global maximum. The argument applies for each fixed d and says nothing about the maximizing configurations. At d=2 the normalized residual is identically one and the three named points already have a unique projective configuration.

## The forest factor has a two-boundary recurrence

The same clade picture allows an exact bottom-up count without listing the forests. Give each interval subtree a state (T,C): total forest weight, and the weight of forests connecting its two boundary vertices. A singleton leaf starts at (1,0). For ordered children forming a series chain, the states combine by multiplying their T's and their C's separately. Indeed child graphs share only cut vertices, so any combination of forests is valid and the two outer ends connect exactly when every child connects its own ends. At a proper clade with its own chord of weight w, update

    (T,C) → (T+w(T−C), C+w(T−C)).

Only disconnected boundary forests admit the added edge. Close the two outer boundaries at the whole-bank root; the surviving weight is T−C, since a path between the identified endpoints would turn into a cycle. The whole-bank chord is a loop and is omitted. This gives a linear-size recursion in the clade tree. For three triple children of length one inside a charged proper clade of length two, the children give (T,C)=(8,1), and the parent gives (22,15). If the top chain has an isolated leaf gap, its connected weight vanishes and nothing is subtracted on closing. Without a gap, the subtraction is exactly the shared-depth dependence. This is a named-boundary analogue of the [Erdős–Straus block-cut forest price](https://github.com/eliottcassidy2000/math/commit/be02b40cb52fdac480cc058ba9a3626d61ee5779), not a transfer of that Diophantine problem.

These conclusions concern one normalized split-Witt invariant. They prove neither a global shtuka comparison nor a universal arithmetic height inequality.
