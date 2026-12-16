# Crown obstruction graphs: exact robust prime budgets in the disjoint-tile compiler

In the [disjoint-tile hereditary compiler](https://github.com/eliottcassidy2000/math/blob/f326056e2c9d663e80dbfcbf5c0f0673ec1d29f4/research/gilbreath-hereditary-wheel-certificate-resource-tradeoff.md), fix the width-eight stem and permit a fixed reusable background bank. Require the minimal forbidden pairs to be exactly (L_i,R_j) for i≠j on m left and m right marked labels. This is the crown graph: all cross-pairs except the m paired exclusions. Let d≥1 mean each forbidden pair must remain forbidden after losing any d−1 designated wheel primes.

**Exact budgets in this compiler.**
- Without loss of a wheel (d=1), the minimum number of designated primes is the least k with binom(k,floor(k/2))≥m.
- At m=3 and arbitrary d, the minimum is 3d.
- At m=4 and arbitrary d, the minimum is 3d for even d and 3d+1 for odd d.
- For any m≥2, put w=floor(m/2). The lower bound ceil(m(m−1)d/[w(m−w)]) is attained whenever d is a multiple of binom(m−2,w−1).

No minimum is asserted for arbitrary non-tiled wheels or a fixed prescribed prime budget with insufficient background.

## Reduce wheel choice to a set family

A useful wheel for rejecting a pair has exactly two uncovered tiles after the background has arrived. If there is one uncovered tile then a singleton would already be rejected, contrary to the target. Three or more uncovered tiles cannot reject a pair. A two-tile wheel contributes a complete bipartite graph, whose parts must be one left and one right group: otherwise a same-side pair would fail. Both groups are nonempty, and the same numbered pair may not occur on opposite tiles. These observations also hold for a system having additional wheels that reject larger redundant subsets. The larger wheels cannot help any pair survive deletions.

Orient the two tiles as left and right. Let S_i be the set of wheel indices at which L_i is on the left tile. Since the pair (L_i,R_i) must remain legal, R_i can only be on the right tile at indices outside S_i. Assigning it to **all** those indices never creates any new unintended pair. Thus an optimum is equivalent to a binary set family satisfying
```
|S_i \ S_j| >= d     for every ordered pair i≠j.
```
An edge is then witnessed at exactly those primes. Deleting any d−1 primes preserves each edge iff that condition holds, while independent subfamilies cannot acquire a new obstruction from deletion. Conversely such a family compiles through CRT at distinct suitable tiling primes, using the same physical background bank at every wheel. At an active prime with T tiles unfilled by the stem, leave two tiles for the two parts, and spend T−2 background slots. Surplus backgrounds are inert, so the requisite bank size within these assignments is the maximum of T−2. Unused coordinates can be dropped.

## Count and attain

For d=1 the condition says exactly that the S_i form an antichain. A random maximal chain meets at most one such set, and a set S lies on a fraction 1/binom(k,|S|) of maximal chains. Summing gives the stated upper bound on the number of available labels at k primes; any collection of half-size sets attains it.

For robust designs, one coordinate carrying a of the m left indices rejects a(m−a) directed pairs, at most w(m−w). All m(m−1) directed pairs need d witnesses. This proves the lower bound. Use every w-subset as a coordinate equally often: for each ordered pair the first index is inside and the second outside in exactly binom(m−2,w−1) of the subsets, yielding equality at the stated multiples.

At m=3, singletons each repeated d times give 3d. At m=4 the lower bound is also 3d. Equality would force each coordinate to have exactly two indices and each directed pair exactly d witnesses. The latter forces all four binary words to have the same weight, since |S_i|−|S_j|=|S_i\S_j|−|S_j\S_i|=0. Their total weight would be 2·3d, so their common weight is 3d/2. Equality is impossible for odd d. For even d use the six two-element subsets d/2 times each; for odd d apply the even construction for d−1 and append the four singleton coordinates. This proves the exact budgets.

As a small witness, for m=4 and loss of one wheel, the six two-element subsets give six primes total, rather than twelve separate single-pair certificates or eight copies of the optimum nonredundant atlas.

The [common-wheel cube](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-wheel-switch-cubes-and-three-way-sieve-coupling.md) motivates distinguishing one shared constraint from many marginal checks. The [common-phase cap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/free-wheel-cap-versus-common-pattern-translation.md) separates prime assignment from physical gap minimization. The [private-hole identity criterion](https://github.com/eliottcassidy2000/math/blob/7351dded0b59e6d9ee52d66cb04edce43663c31c/research/gilbreath-private-hole-identity-minors-and-arity-bounds.md) similarly separates ranks and redundancy: here the multiplicity that matters is across different primes, not extra holes on one prime. None of these compiler budgets establishes consecutive-prime realizability.
