# Sum the whole shallow toll: rare cheap routes from actual prime gaps

**PROVED unconditional bulk estimate.** Build on the [all-direction shallow toll](https://github.com/eliottcassidy2000/math/blob/be500b0b73e15d3ad5111e205f4cb0c510ee4be7/research/gilbreath_typical_origin_all_direction_shallow_toll_20261214.md), the [span-budget sieve](https://github.com/eliottcassidy2000/math/blob/6ed4e65c485ee2fdf37c62597e22691071fb941a/research/gilbreath_typical_orange_shallow_rows_span_budget_large_sieve_20261214.md), and the [named path code](https://github.com/eliottcassidy2000/abstract-structures/blob/3a41075f89f59961075d9dab0c16797de1778431/cards/marked-ray-escape/gilbreath-path-triangular-sibling-code.md). Price the **sum** of all sibling tolls and use the true depth of each inverse fold rather than paying at the largest depth on every marked site. No assumption on probability distributions of primes or choice of path directions enters.

Write L=log X, l=log log X, d=floor(κl), T=floor(d L^β), where 0≤β<1, κ>0, and put
```
A = κ(1−β) − (log 2) κ²/2.
```
When A>0, the number of consecutive-prime half-gap origins anchored at a prime in [X,2X] from which **any** d-step forward path pays total toll at most T is at most
```
X exp(−(A/2−o(1))l²).
```
If one counts only origins with starting height bounded by any fixed power of L, the exponent A/2 is replaced by A. In fact this second estimate holds under any seed bound with logarithm o(l²). The listed range is β+κ(log 2)/2<1; it reaches deeper than the separately thresholded count. For κ=(1−β)/log 2 the exponent A=(1−β)²/(2 log 2) is maximal for this argument.

In particular, at most X exp(−(A−o(1))l²) origins of height at most T+1 can feed height above one past depth d: a surviving larger-parent path would have total toll less than T during those first d steps. These are exceptions counted in the bulk, not a placement theorem on the anchored wall. A typical gap may be larger than T.

## 1. Enumerate the complete toll word

Fix a positive integer seed g≤G, a sequence of d directions, and nonnegative integer sibling heights s₁,...,s_d with sum at most T. At step t, the skipped sibling contains the newly introduced endpoint and t−1 already known gap entries. In its height computation this extreme endpoint goes through exactly t−1 successive maps u↦|u−a|, where all a are computed from the known entries alone. There are at most 2^(t−1) inverse choices for the new gap. Positions, directions, and the toll identities are all carried through the count. Therefore the total number of possible labeled words of d+1 gaps is at most
```
G · 2^d · binom(T+d,d) · 2^(d(d−1)/2).
```
Here binom(T+d,d) counts every nonnegative toll vector with sum ≤T. This handles an adaptive choice of cheapest path: union over the direction words after taking the exact bound for each one.

A large span is not a new degree of freedom. With known gaps capped by M at step t, every a in the fold is at most M (unsigned differences never increase the maximum). Inverting the composition gives the new top gap at most s_t+(t−1)M. Induction gives a maximum ≤(d+1)!(G+T), and hence a raw prime-offset span S≤2(d+1)(d+1)!(G+T). For log G=O(l²), log S=O(l²). This is why no independent span cap is needed.

## 2. Uniform prime-tuple sieve on these words

Each word fixes u=d+2 distinct offsets of prime positions; its root may be interior, but the leftmost prime of an actual packet lies in [X/2,2X] since S=X^o(1). Drop consecutiveness only after fixing the offsets. Apply [Montgomery–Vaughan, The Large Sieve, Corollary 1](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2) in exactly the form used by the span-budget sieve. Take z=l^5 and Y=X^(1/(32u)), retain primes z<p≤Y, and truncate the squarefree sieve modulus at sqrt(X). For occupancies ν(p) the unrestricted weights at p are ν(p)/(p−ν(p)). Under normalized product weights the expected log modulus is at most u sum_(p≤Y)(log p)/p≤(log X)/16 for large X, so the cutoff retains at least a fixed fraction of the weight. The collision loss in the logarithm of the product is bounded by
```
sum_(z<p≤Y) (u−ν(p))/p ≤ binom(u,2) log(S)/(z log z) = o(1).
```
Indeed each collision comes from a nonzero difference of distinct offsets. Prime reciprocal sums then give logarithm of the sieve denominator at least u(l−O(log l)), uniformly in the word. There are at most X exp(−u(l−O(log l))) possible translations per word, up to an absolute constant.

Combine with the word count and log binom(T+d,d) ≤ d log(e(T+d)/d)=βdl+O(d). For log G=a l²+o(l²) the resulting count is at most X exp(−(A−a−o(1))l²). The errors O(l log l) do not affect the displayed main constant. Taking a=0 gives the bounded-seed assertion. To remove the seed condition, set G=floor(exp(A l²/2)). Larger half-gaps starting in [X,2X] number O(X/G), by telescoping the consecutive prime spacings from the first start to the prime after the last; that prime is below 3X for large X by the prime number theorem. This balances the two estimates.

The missing step is no longer a positive-density family but control of its exceptional origins, as well as the much larger gaps. Neither a superpolylogarithmically small exceptional fraction nor an arbitrarily expensive fixed-origin path excludes a moving source from the wall.
