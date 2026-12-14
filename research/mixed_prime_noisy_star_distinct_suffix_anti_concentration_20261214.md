# Distinct suffix sheets sharpen the noisy star ambiguity to rank −3/2

The [antichain suffix construction](https://github.com/eliottcassidy2000/math/blob/4ea48dc584cbf0fa233da786734182c0d9f9f0e3/research/mixed_prime_noisy_star_list_antichain_suffix_bound_20261214.md) hides a list of equal-sum prime pairs under noise of order W/sqrt(t), where W is the span of the smaller prime in the list and t is the full bank rank. With its same hypotheses, the exact midpoint construction already hides the list under noise

    O(W min(S t^(−3/2), t^(−1/2))),

where S is the common pair sum. The constant is absolute. Thus for the fixed sum-120 six-pack, arbitrary distinct suffix primes above 120 suffice at noise O(t^(−3/2)); no superincreasing choice or spacing between consecutive suffix primes is needed.

## Count repeated sums before counting nearby sums

Keep the notation of the cited construction: the difference between the extreme curves, scaled by 2^(t−1), is one hinge bounded by W and translates of a nonnegative bump of height at most W supported in an interval of width <S. Write ℓ=t−2. The translates from a suffix prefix of length j occur at all of its subset sums, *with multiplicities*.

For every integer x, the proportion of subsets of a j-prefix with sum exactly x is O((j+1)^(−3/2)): for j>=1, replace subset bits by independent fair signs and apply the distinct-integer Sárközy–Szemerédi bound (see the original research account by [Nguyen](https://people.math.osu.edu/nguyen.1261/cikk/Stanley-LO.pdf#page=2)). The case j=0 is absorbed by the constant. This applies because the suffix sheets are distinct positive integers. At a fixed center all contributing translations have subset sums in an interval of width <S, containing at most S integers. So there are at most O(S·2^j/(j+1)^(3/2)) of them for this prefix. Independently the antichain bound gives O(2^j/sqrt(j+1)), uniformly even when many incomparable sets have the same sum.

Sum across j=0,…,ℓ−1. For either fixed exponent α=1/2 or 3/2, one has Σ 2^j/(j+1)^α=O(2^ℓ/(ℓ+1)^α), by splitting at ℓ/2 and bounding the upper half by a geometric sum. Normalization removes 2^ℓ, and the one hinge gives only an exponentially small additional term (absorbed in the bound). The radius of the common midpoint is half the uniform distance of the extreme curves, because the curves are pointwise ordered. This proves the claim, with the finite ranks t=2,3 absorbed by the absolute constant.

More generally one can replace S by 1+floor(S/g) if all the suffix primes are in a progression of step g and all contributing subsets have the same cardinality. In particular this last refinement holds if the spread of the entire suffix sum at fixed cardinality is smaller than the gap between successive cardinality bands after expanding those bands by S. Within one band, the lattice step is g; distinctness after common translation and scaling still gives the O(j^(−3/2)) point bound, even without conditioning on cardinality. Without disjoint bands the unconditional bound above is the safe one.

This is an upper bound on the noise needed for ambiguity, not a claim of a matching lower bound for every suffix. Widely separated subset sums still give the previously proved exponential radius. The fixed-sum assumption is essential to this argument: it turns a hinge difference into a bump, so a local interval estimate applies after gluing.
