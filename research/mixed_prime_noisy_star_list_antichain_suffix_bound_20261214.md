# Noisy equal-sum star lists do not require a superincreasing suffix

This extends [Gauss’s exact list radius for superincreasing suffixes](https://github.com/eliottcassidy2000/math/blob/b753e5498790f52ed837aa7749e673becc703fb8/research/mixed_prime_star_exact_noisy_list_ambiguity_equal_sum_pairs_20261214.md). Fix a collection of prime pairs with sum S, smaller coordinate in a span W, and append the same increasing suffix of ℓ=t−2 distinct sheet primes. Assume only that every suffix prime exceeds S, not that the suffix grows geometrically. All pairs remain simultaneously consistent with one normalized noisy curve at error at most

    W/(2^t) [1 + sum_(j=0)^(ℓ−1) binom(j, floor(j/2))].

For growing ℓ the bracket is (1+o(1)) 2^ℓ sqrt(2/(πℓ)); thus the error bound is (1+o(1)) W/(2 sqrt(2πℓ)). The radius is an upper bound on the noise needed to hide the list, not the minimal radius for every suffix.

## Translation overlap is an antichain problem

Take two smaller coordinates a<b with b−a=w. As in the exact construction, their cost difference with normalization cleared consists of the nonnegative hinge P(c) plus the translates of a nonnegative bump B(c), all between zero and w. B is supported in an interval of width less than S. Each prefix of length j, for j=0,…,ℓ−1, contributes one translate for each subset of that prefix. Unlike the superincreasing case, translates may overlap or even coincide, and they are counted with their full multiplicity.

At any c, the subsets contributing a nonzero translate from one prefix have sums in an interval of width below S. Because every suffix prime exceeds S, two comparable subsets have sums differing by more than S. The contributing family is an antichain, so has at most binom(j,floor(j/2)) members: under a uniformly random maximal chain, an individual k-subset is seen with probability 1/binom(j,k), and at most one member of an antichain can be seen. This proof counts even tied sums correctly. Add across the prefixes, add the one hinge, and divide by the normalization D=2^(t−1).

All curves stay pointwise ordered, so their common-transcript radius is still *exactly* half the extreme diameter. Only our estimate of that diameter is an upper bound. The same midpoint works for the full list and preserves the exact rank and prime sum. Stirling, summing the geometric weights 2^j/2^ℓ near the last prefix, gives the stated asymptotic.

This gives a tradeoff between the number of reliably hidden first-pair choices, suffix separation, and required error. For the known sum-120 six-pack, for example, the six-way ambiguity persists with this explicit radius after adjoining any distinct suffix primes above 120; no carefully growing suffix needs to be constructed. The exact smaller exponential radius remains applicable when distinct suffix subset sums are separated by more than S.
