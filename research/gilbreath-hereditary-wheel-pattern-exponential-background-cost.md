# Arbitrary width-eight wheel patterns can require exponentially many backgrounds

The [hereditary pattern construction](https://github.com/eliottcassidy2000/math/blob/f7e035c8ef5fa1d9bad966edf6a0eb87d6cc244c/research/gilbreath-wheel-admissibility-arbitrary-hereditary-patterns.md) realizes any finite downward-closed family of marked branches using a common width-eight prefix and a fixed bank of background branches. The cost cannot always be small, even when physical gaps and CRT precision are unlimited.

Let B*(n) be the largest, over nonempty hereditary families on n labeled branches, of the smallest number of fixed backgrounds realizing that family. Keep the same two-block, 17-address marked prefix; the third-block alternatives each contribute at most eight new addresses. The lower bound below allows both full and alternating masks. The earlier all-full tile construction gives the upper bound. Then
```
Ω(2^n / n^(3/2)) ≤ B*(n) ≤ O(2^n sqrt(n)).
```
In particular some admissibility complexes require exponentially many background alternatives. The bound concerns physical branches, not the number of primes, number of bits, or the largest gap.

## Only clickable holes have to be counted

Allow at most B background branches and put Z=17+8(n+B). A prime p>Z cannot obstruct even the full union, hence need not be encoded. At p≤Z, specifying the common C,K and the n marked source letters modulo p takes at most p^(n+2) choices. Even allowing an extra two mask choices per marked branch per wheel costs only 2^n in this upper bound. These data fix every marked offset, including its common frame; their non-prefix union has at most 8n **clickable residues**.

Now forget the individual background branches. If they leave a hole that no marked branch can hit, the wheel imposes no constraint. Otherwise only the subset of the ≤8n clickable residues still missed by the backgrounds and prefix matters. Precisely those may be filled by a future marked subfamily, so the entire per-wheel hereditary condition is determined by at most 2^(8n)+1 possible background states. In particular it does **not** cost 2^p to record an arbitrary background omission pattern.

Multiplying the upper bounds for all p≤Z gives at most exp(O(nZ)) labeled hereditary patterns, by the elementary bound Σ_(p≤Z) log p=O(Z). This upper bound already permits all cross-wheel assignments whether or not a common integer frame realizes them. Extra choices of the actual background count ≤B cannot increase the per-wheel state range. On the other hand the family can include all sets of size below floor(n/2) and any subcollection at that middle size, giving at least
```
                   2^binom(n,floor(n/2))
```
different hereditary patterns. Comparing logarithms gives B*(n)=Ω(binom(n,floor(n/2))/n), the stated lower bound. The obstruction is the number of contexts, not the magnitude of a scale that would transport them.

For the upper bound, the set of minimal forbidden subsets is an antichain of size L≤binom(n,floor(n/2)). Use the [positive-density full-tile primes](https://github.com/eliottcassidy2000/math/blob/e837cdfdeea80a8af454254d50541d43901f308c/research/gilbreath-width-eight-optimal-wheel-covers-via-coset-tiling.md), discarding small primes until there are enough protected tiles for any one of the forbidden sets. The first L eligible primes have largest size O((L+n)log(L+n)). The [shared-background construction](https://github.com/eliottcassidy2000/math/blob/f326056e2c9d663e80dbfcbf5c0f0673ec1d29f4/research/gilbreath-hereditary-wheel-certificate-resource-tradeoff.md) reuses the same physical backgrounds at all primes, so costs at most a constant times that largest prime rather than their sum. This proves the displayed upper bound; no consecutive-prime realization follows.
