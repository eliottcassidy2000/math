# In odd characteristic a single lost radical rank cannot hide an orbit discrepancy

The [binary arity and erasure theorem](https://github.com/eliottcassidy2000/math/blob/d7e817775bf3926150d8a7d39f9e1386b7c5f67a/research/artin_binary_radical_erasure_arity_sharp_cardinality_20261214.md) permits an arbitrary single missing rank above depth one. At an odd prime p, the true augmentation ranks are more redundant. An equal-size discrepancy that agrees on single returns must differ at **at least p−1 consecutive depths**, with a prescribed top endpoint. This bound is attained; for the very first allowed band the minimum common size is p(p+1).

Let X,Y be finite sets acted on by E=F_p^d, with |X|=|Y|. Let O(t) be the difference of their orbit-count polynomials (the coefficient on t^h counts orbits of size p^h), and use f(z)=1+z+⋯+z^(p−1). The [augmentation-layer formula](https://github.com/eliottcassidy2000/math/blob/7ea33f3ad9dc2ebec6e794d7db51b4050fa0d172/research/grassmann_circuit_radical_filtration_restores_fixed_return_count_20261214.md) gives

    O(f(z))=(z−1) Σ_(j≥1) (R_j(X)−R_j(Y)) z^(j−1).

Equal size gives O(p)=0. Agreement on each single-return fixed count further gives O(1)=0: on a p^h-orbit a uniform element fixes all points with probability p^(−h), so its mean fixed count is 1.

Suppose O is nonzero of degree h with leading coefficient a. Put m=p−1. The highest m coefficients of O(f(z)) come solely from a f(z)^h, since each lower orbit power has degree at most (h−1)m. All m are strictly of the sign of a (the powers have positive coefficients at every degree in that range). The rank polynomial is obtained by dividing by z−1; at its top, each coefficient is the sum of the leading coefficients of the numerator through one more term. Hence all m of the differences at

    hm, hm−1, …, hm−m+1

are nonzero and have the same sign, and higher differences vanish. This conclusion in fact needs only equal size. Therefore an omission set containing no *entire* such aligned band cannot conceal any different orbit-size census. With singles supplied, h≥2 since O has two distinct roots. For p=3, one erased rank is always recoverable from the others and the total size alone.

## The first band is sharp even with pointwise single-return equality

On E_0=F_p² compare one regular orbit plus p fixed points, against one quotient orbit of size p for each of the p+1 lines. Both have p(p+1) points, and every nonzero element fixes exactly p on both sides: it has just its own line as a stabilizer on the second side. The orbit difference is O(t)=(t−p)(t−1). Consequently the rank polynomial is

    (1+z+⋯+z^(m−1)) (z+z²+⋯+z^m),

so exactly ranks m+1,…,2m differ, and the joint fixed difference is p. Inflate along E→E_0 in any ambient rank at least two.

If the only allowed missing depths are this first band, any discrepancy has h≤2 by the top-degree equation. Single-return agreement forces O to be a nonzero integer multiple of (t−p)(t−1). Its positive dimension mass is at least p²+p, which proves minimality, not just a construction. The argument does not claim that every later aligned band is attainable with aligned-band-only erasures. It concerns actual characteristic-p radical ranks, not artificially recombining the ranks into a shorter orbit-coordinate list or constructing a cross-prime frame.
