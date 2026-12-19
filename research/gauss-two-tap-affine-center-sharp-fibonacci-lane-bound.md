# Unequal affine taps: a sharp Fibonacci bound even with multiplication carries

Extend the [first five-position affine control](https://github.com/eliottcassidy2000/math/commit/2f582aa66afadae8f5501f48cfbe292aa6f0ba53) and the [guarded-run controls](https://github.com/eliottcassidy2000/math/commit/56e4fd82ca3e85254f5bb9bd42e562ef83912935). For a homogeneous two-tap stencil z^(−a)+z^b with positive a,b, divide by the gcd of the two steps, writing A=a/g, B=b/g. Its single-seed center can be live only at t=(A+B)m, and is live there exactly when (Am)&(Bm)=0, by the binomial parity rule. If both reduced steps are odd, only m=0 works: the first nonzero bit appears in both products.

**Sharp general bound.** When one step is odd, call it A, and write the even step B=2^s B₀ with B₀ odd, s≥1. If ℓ_i is the number of positions in [0,L) congruent to i modulo s, then
```
#{0≤m<2^L : (Am)&(Bm)=0} ≤ ∏_(0≤i<s) F_(ℓ_i+2).
```
Equality holds for A=1 and B=2^s for every L. In particular every such two-tap fixed-center has at most O_s(T^(log₂ φ)) live times through T. We do not assert that every opposite-parity ratio has any positive live time.

## Why arbitrary carries cannot beat the lanes

Read x=Am modulo 2^L instead of m; it is a bijective relabeling because A is odd. The second product modulo 2^L is 2^s u x for the odd 2-adic unit u=B₀/A. For each bit j, the j-th bit of ux is x_j XOR a phase determined by x_0,…,x_(j−1). Thus when choosing x_j, it schedules a pending bit at j+s, determined at once. If that pending bit is one, it will force x_(j+s)=0. Bits in the first s positions have no pending constraint. This argument tests only the first L bits, making an upper bound for the full no-carry condition.

Read from low to high. Inductively bound every suffix by a product over lanes. A lane with n positions left and pending zero receives upper bound F_(n+2); one with pending one receives F_(n+1). These both equal one when n=0. At the next position, if pending zero, the two inputs produce the two different future pending bits because the current phase is already fixed. Their lane bounds sum to F_(n+1)+F_n=F_(n+2); the other lanes' already scheduled bits are unchanged. If pending one, only x_j=0 survives and its future pending bit may be either, costing at most the larger bound F_(n+1). The induction permits arbitrary dependencies of the phase on earlier lanes. At u=1 the phase is always zero, both inequalities are equalities, and the condition is literally no adjacent selections within each lane. For A=1,B=2^s there is no overlap to test above L, since Am=m has no bits there.

## Exact finite existence test for a particular ratio

Reading m itself instead, keep the two carries (c_A,c_B). Under bit d∈{0,1}, emit the low bits of c_A+Ad and c_B+Bd, reject if both are one, and halve each sum to obtain the next carries. A positive live time exists iff the allowed edge with d=1 out of the zero state can return to zero. Trailing zero inputs are allowed and flush the carries. The available carry pairs are (floor(Az),floor(Bz)) for a common dyadic z∈[0,1); their count is A+B−1 when A,B are coprime, by merging their subdivision endpoints. Thus any successful return has a witness with at most A+B−1 bits (take a shortest return, discarding loops). As a small contrast to the pure-shift control, A=3,B=10 has first positive m=27, at time 351: 81 and 270 have disjoint binary supports. The finite test decides each ratio but is not a claim about Rule 30 or about all opposite-parity ratios at once.
