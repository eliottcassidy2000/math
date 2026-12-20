# Which side of its limit does a separated reciprocal minor approach?

The [reciprocal accumulation hierarchy](https://github.com/eliottcassidy2000/math/blob/9b48f3c0380b340d08fe5f6180d9f0565480fff3/research/erdos-gilbreath-reciprocal-minor-accumulation-rank.md) gives the limiting product of two separated blocks. The *first nonzero moment of the balanced block* determines both how fast and from which side it is approached.

Put a fixed block U of charge +1 (one more active than inactive name) on the left, and a nonempty balanced block B of p active and p inactive names at distance L to its right. Write ε=+1 on active sites and −1 on inactive ones. Let h≥1 be the first index with μ_h=Σ_(b∈B) ε_b b^h≠0. Then for the unsquared augmented determinant magnitude D(L), compared to its positive split limit D_∞,

    log[D(L)/D_∞] = ((−1)^(h+1)/h) μ_h L^(−h) + O(L^(−h−1)).

The correction for the squared coefficient is twice this in logarithmic units. This includes the two adjacent-pair orientations on opposite sides of the quintic accumulation value two.

Proof. The ratio is exactly ∏_(a∈U,b∈B)(L+b−a)^(ε_a ε_b), by the reciprocal Cauchy product. Its power of L is zero. In the logarithm, the coefficient at order n is (−1)^(n+1)/n times Σ ε_a ε_b(b−a)^n. By the binomial theorem that sum vanishes for n<h; at n=h it is μ_h Σ ε_a=μ_h. The first surviving moment is unchanged by translating either block. If desired either sign can be realized by translating the balanced pattern by one and interchanging the original active/inactive designations, so that the resulting active sites are again even.

## A sharp dyadic budget

The largest achievable h among balanced blocks with p names of each kind is exactly **1+v₂(p)**. In fact shift all coordinates to nonnegative integers and put Q(x)=Σ ε_b x^b. The first nonzero moment index is the multiplicity h of its zero at x=1: falling powers and ordinary powers are related by an invertible triangular change of basis. Since active and inactive names have opposite parity, |Q(−1)|=2p. The integer factor (x−1)^h implies 2^h divides 2p.

For equality take h=1+v₂(p) and Q₀(x)=∏_(i=0..h−1)(1−x^(3^i)). Its subset sums are distinct, its coefficients are ±1 with precisely the required parity association, and there are 2^(h−1) positive and negative sites each. Use p/2^(h−1) disjoint, sufficiently separated even translates of that block. This preserves distinctness and multiplies the first nonzero moment by the number of copies. The construction is a sparse signed Pascal/Prouhet stencil: parity alone supplies the upper limit, but it is the integer cancellation order that sets the approach rate and orientation.

This concerns a single reciprocal coefficient at a time, not adaptive score optimality or a prime pattern.
