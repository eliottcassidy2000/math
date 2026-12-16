# The exact first crossing depth of a dyadic cut in a positive carry layer

At the all-positive reference take the unsigned carry-k masks, those with v₂ C(P−1−u,i)=k, P=2^d. A cut at c reads the parity of the source indices strictly below c. For an interior cut with b=v₂(c)≥k≥1, the first gate height that changes this read is exactly 2^(b−k). More generally, whenever u<2^b and a mask changes that cut, its carry layer is forced by the identity k=b−v₂(u).

## Proof

A crossing mask starts at i=c−a, 1≤a≤u. Its part below c has parity C(u−1,a−1) mod 2, by the alternating partial-binomial identity reduced mod 2. This equals one precisely when pop(a−1)+pop(u−a)=pop(u−1). For c=t·2^b, t odd, and u<2^b, write n=P−1−u. Then
* i=(t−1)·2^b+(2^b−a);
* n−i=(2^(d−b)−t−1)·2^b+(2^b−1−u+a).

Using pop(2^m−1−x)=m−pop(x), the valuation pop(i)+pop(n−i)−pop(n) becomes b+pop(t−1)−pop(t)+pop(u)−pop(a−1)−pop(u−a). For a parity-changing mask this is b−v₂(u), because t is odd. In particular no height below 2^(b−k) can work. At height u=2^(b−k), take a=1: the mask {c−1,c−1+u} changes the cut and has exactly k carries. Both source sites are interior since c is at least 2^b from either end and u≤2^(b−1).

## Depth consequences

For a positive carry-k menu capped at U≥1, every internal multiple of 2^(k+floor(log₂ U)+1) is still protected. These cut constraints are independent on the even interior space: the successive nonempty blocks each have their own parity, with only the total redundant. For k in the [full-span middle layers](https://github.com/eliottcassidy2000/math/blob/bcf41757b1b73308f67c1b1f90a295d48bb8fcd4/research/heraclitus_gilbreath_two_highest_positive_carry_layers_exact_pools.md), the midpoint alone forces height at least 2^(d−1−k). Source 1 can only be reached by i=1, where the unsigned count is n; this forces u≥2^k−1. Thus full rank starts no earlier than max(2^(d−1−k), 2^k−1). The bound is not always tight: exact binary elimination at d=8,k=5 first reaches P−3 at height 36, versus the lower bound 31. This separates crossing a marked cut from attaining full global rank.

All statements concern frozen masks. They do not constrain the first Gilbreath value on consecutive primes without an additional arithmetic argument.
