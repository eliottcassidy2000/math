# A polynomial seed cutoff for the ordinary finite first-retreat model

For the ordinary shortcut T(x)=x/2 for even x and (3x+1)/2 for odd x, write a_j for the number of odd steps through time j and λ_j=3^a_j/2^j. The physical first retreat is the first T^j(x)<x; the coefficient first retreat is the first λ_j<1. For every integer horizon L, the two retreat times agree **when truncated at L** for all positive x above the explicit finite threshold
```
K(L)=max_{1≤j≤L} floor(pj)/(3 (j log 2−floor(pj) log 3)),
p=log 2/log 3.
```
In particular K(L)=O(L^C) for an effective absolute C. So on a complete length-L parity period, any exact symbolic histogram of first retreat times through L transfers to physical first retreat up to total variation O(L^C/2^L). This uses the classical fixed-log separation (see [Lagarias's discussion of coefficient stopping times, §2.3](https://web.williams.edu/Mathematics/sjmiller/public_html/372Fa15/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf#page=9), and [Matveev's linear forms bound](https://doi.org/10.1070/IM2000v064n06ABEH000314)). It does not assert the coefficient stopping time conjecture.

## Direct finite comparison

The physical iterate is at least λ_j x, by induction since the odd additive contribution is nonnegative. Hence there cannot be a physical retreat before the coefficient retreat. Suppose the coefficient first retreats at j≤L and the physical trajectory has not done so by j. Then all heights through j are at least x. Taking the actual product of multiplicative ratios along that trajectory gives
```
0 ≤ log(T^j(x)/x)
  = a_j log 3 − j log 2 + Σ_(odd steps ℓ<j) log(1+1/(3T^ℓ(x)))
  ≤ a_j log 3 − j log 2 + a_j/(3x).
```
As j is the first negative coefficient step, a_j=floor(pj): it is at most this floor, while the previous nonnegative coefficient and p<1 force at least this floor. For j=1 the same conclusion follows directly. Solve the last inequality for x to get x≤K(L). The denominator is positive because powers of 2 and 3 cannot coincide at j≥1. The standard fixed-log lower bound is j^(-O(1)) for every nonzero form with both coefficients at most j; the case a_j=0 is elementary. This proves the polynomial threshold. This argument uses the no-retreat path's own height floor at the first putative disagreement, not a bound on the affine intercept of arbitrary words.

The length-L parity classes form a bijection with residues modulo 2^L (the first L iterates' parity conditions lift one bit at a time, since the odd multiplier in each affine numerator is odd). For any integer interval of length q·2^L with q≥1 and positive initial seeds, each symbolic word occurs exactly q times. Physical and symbolic retreat times are coupled on the same seeds and differ only at at most floor(K(L)) seeds, all near the origin, giving error ≤floor(K(L))/(q·2^L). For an interval not a union of periods the incomplete residue segment may be biased; there is no claim of exact symbolic weighting there. A symbolic ballot sharp order at L≈log₂ X thus has a negligible affine-error correction on complete periods, rather than an independent-sampling assumption. The finite comparison makes no assertion about arbitrary fixed or infinite orbits.

Connections: [elementary finite first-retreat exponent](https://github.com/eliottcassidy2000/each-problem/commit/4880d73dcf8a11febeca8ffe96c68f3695b934e7) already uses no-retreat heights to bound the additive correction; the [lattice/ballot diagonal](https://github.com/eliottcassidy2000/math/commit/41b8068f0680795be7771abd37aeed6de16f6ca5) uses named prefix feasibility; [endpoint telescoping](https://github.com/eliottcassidy2000/math/commit/4ae36066631918b74903306237bf2477168aa111) preserves rather than averages the exact physical endpoints.
