# In odd characteristic a single lost radical rank cannot hide an orbit discrepancy

The [binary arity and erasure theorem](https://github.com/eliottcassidy2000/math/blob/d7e817775bf3926150d8a7d39f9e1386b7c5f67a/research/artin_binary_radical_erasure_arity_sharp_cardinality_20261214.md) permits an arbitrary single missing rank above depth one. At an odd prime p, the true augmentation ranks are more redundant. An equal-size discrepancy that agrees on single returns must differ at **at least p−1 consecutive depths**, with a prescribed top endpoint. In contrast to binary, disagreement cannot be confined to that top band alone once singles agree. The smallest example by total number of points has p(p+1) points per side and erases depths 2 through 2p−2.

Let X,Y be finite sets acted on by E=F_p^d, with |X|=|Y|. Let O(t) be the difference of their orbit-count polynomials (the coefficient on t^h counts orbits of size p^h), and use f(z)=1+z+⋯+z^(p−1). The [augmentation-layer formula](https://github.com/eliottcassidy2000/math/blob/7ea33f3ad9dc2ebec6e794d7db51b4050fa0d172/research/grassmann_circuit_radical_filtration_restores_fixed_return_count_20261214.md) gives

    O(f(z))=(z−1) Σ_(j≥1) (R_j(X)−R_j(Y)) z^(j−1).

Equal size gives O(p)=0. Agreement on each single-return fixed count further gives O(1)=0: on a p^h-orbit a uniform element fixes all points with probability p^(−h), so its mean fixed count is 1.

Suppose O is nonzero of degree h with leading coefficient a. Put m=p−1. The highest m coefficients of O(f(z)) come solely from a f(z)^h, since each lower orbit power has degree at most (h−1)m. All m are strictly of the sign of a (the powers have positive coefficients at every degree in that range). The rank polynomial is obtained by dividing by z−1; at its top, each coefficient is the sum of the leading coefficients of the numerator through one more term. Hence all m of the differences at

    hm, hm−1, …, hm−m+1

are nonzero and have the same sign, and higher differences vanish. This conclusion in fact needs only equal size. Therefore an omission set containing no *entire* such aligned band cannot conceal any different orbit-size census. With singles supplied, h≥2 since O has two distinct roots. For p=3, one erased rank is always recoverable from the others and the total size alone.

## The smallest pointwise single-blind witness and why the top band cannot stand alone

On E_0=F_p² compare one regular orbit plus p fixed points, against one quotient orbit of size p for each of the p+1 lines. Both have p(p+1) points, and every nonzero element fixes exactly p on both sides: it has just its own line as a stabilizer on the second side. The orbit difference is O(t)=(t−p)(t−1). Consequently the rank polynomial is

    (m+(m−1)z+⋯+z^(m−1)) (z+z²+⋯+z^m),

so exactly ranks 2,…,2m differ, and the joint fixed difference is p. Inflate along E→E_0 in any ambient rank at least two.

For minimality, if h=2 then single-return agreement forces O to be a nonzero integer multiple of (t−p)(t−1), with positive dimension mass at least p²+p. If h≥3, one side contains an orbit of size at least p³, which exceeds p²+p. Separately, if only the top band could differ, the rank polynomial would be divisible by z^((h−1)m). Because f(z)−1 has a simple zero at z=0 and z−1 is nonzero there, O would have a root of multiplicity at least (h−1)m at t=1. Its additional root at p would force degree at least (h−1)m+1>h for odd p and h≥2. Thus even retaining every rank except the aligned top band suffices when single results agree. It concerns actual characteristic-p radical ranks, not artificially recombining the ranks into a shorter orbit-coordinate list or constructing a cross-prime frame.
