# Exact range constant for even maximal ascent obstructions

This closes the unevaluated continuous range term in the [odd/even spacing law](https://github.com/eliottcassidy2000/math/blob/f0bde8fc7c293fdca8edb86e0c24e748d89a6496/research/odd-affine-maximal-ascent-obstruction-spacing-parity.md). It counts prescribed phase patterns in the [odd-affine ascent model](https://github.com/eliottcassidy2000/abstract-structures/blob/473e21ec835f2ae6fb5b721fda3f3b4c1d593488/concepts/fermat-bott-clock/odd-affine-band-ascent-helly-number.md), not ascent patterns along a full Collatz orbit.

Write N=2m, L=(2−Nδ)/2, and let R be the range of the alternating walk of two independent uniform m-part compositions of L. Then

    E[R]/L = c_m = 2·4^(m−1)/[(2m−1) binom(2m−2,m−1)] − 1/m.

Thus the even density is exactly

    (2m−1)! L^(2m−2)/( (m−1)! )² · (δ − c_m L).

The first five constants (m=1…5) are 1, 5/6, 11/15, 93/140, 193/315. The m=2 constant recovers the [four-ascent law](https://github.com/eliottcassidy2000/math/blob/2e5e40ba1d3b8d4b000350edfa6dfc42c4fe8043/research/collatz-ascent-obstruction-exact-three-and-four-density.md); m=5 is the ten-mark case for multiplier 7. Stirling gives c_m=√(π/m)−1/m+O(m^(−3/2)). The alternating free phase has mean allowable width δ−c_m L, not the worst-case δ−L.

## Two one-sided laws

Normalize L=1. Put n=m−1 and represent the partial sums A_i,B_i by two independent sorted n-tuples of uniform points, with endpoints A_0=B_0=0 and A_m=B_m=1. The walk has valleys A_i−B_i and peaks A_i−B_(i−1). Put V=max_i(A_i−B_i) and M=max_(1≤i≤m)(A_i−B_(i−1)). Swapping the tuples negates the valleys in law, so E[R]=E[M]+E[V], without any independence claim. For 0≤t<1 and n≥1,

    P(M>t) = (1−t²)^n,
    P(V>t) = n/(n+1) · (1−t)^2 · (1−t²)^(n−1).

To prove both, shift the blue B points right by t. Let a be the number of red A points below t, b the number of shifted blue points above 1, and s=a+b. The counts a,b are independent Bin(n,t). Inside (t,1) conditionally there is a uniform word with u=n−a red upsteps and d=n−b blue downsteps. Its red lead starts at a and ends at b. The event V≤t means the lead never goes below zero. The event M≤t means it stays at least one, including both endpoint leads: A_1 must precede t, the (j+1)st red must precede each shifted jth blue that arrives by 1, and B_n+t must reach 1. Equalities may be ignored for the continuous law.

Reflect a path up to its first hit of −1 for V, or of 0 for M when a,b>0. The numbers of failing words are binom(2n−s,n+1) and binom(2n−s,n), respectively. If a=0 or b=0 all words fail for M. In deriving the binomials, reflection changes the starting lead to −a−2 or −a, so the new upstep counts are n+1 and n.

Multiplying by the probabilities for a,b cancels the uniform-word denominator. For V all nonzero groups have s≤n−1, so the sum of binom(s,a) over the full group is 2^s. For M the two boundary choices with a=0 or b=0 contribute the same binomial as the reflected count after cancellation for s≤n (the all-zero group is counted once). The two sums, with s≤n−1 and s≤n respectively, therefore have coefficients n/(n+1)·binom(n−1,s)·2^s and binom(n,s)·2^s before t^s(1−t)^(2n−s). The binomial theorem gives the displayed tails.

Integrate the M tail to get I_n=∫₀¹(1−t²)^n dt=4^n/[(2n+1) binom(2n,n)]. For V, expansion of (1−t)^2 and I_n=2n I_(n−1)/(2n+1) give E[V]=I_n−1/(n+1). This also follows at m=1 directly from the full up-and-down step, R=L. The valley atom at zero has probability 1/m: it is the balanced two-color Catalan condition. For large m the peak scale is L/√m, with P(√m M/L>x)→exp(−x²). These are marginal laws, not a claim that the two endpoints of the surviving interval are independent.

## Archive transfers and checks

- [The archived four-mark square](https://github.com/eliottcassidy2000/math/blob/2e5e40ba1d3b8d4b000350edfa6dfc42c4fe8043/research/collatz-ascent-obstruction-exact-three-and-four-density.md) showed that **length**, not a count of feasible adjacent-excess lists, is the correct observable. Keeping the whole interval is what preserves the even factor.
- [Rooted cycle observations](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) suggested rooting the closed walk and separating its two marked readings. The valley and peak reflection walls are one level apart; treating both as the same mark loses the atom and gives the wrong integral.
- [First-hit dilation](https://github.com/eliottcassidy2000/math/commit/cafb2fc20454d51293edcc8c36d34b6a404813b1) kept the first boundary contact rather than the terminal location. Here that first contact is the reflection point; testing only final leads would never separate successful and failing interior shuffles.
- As arithmetic checks, exact beta integration of the two unsimplified double sums for 1≤m≤21 gives the stated formula; independent uniform sampling at m=2,3,5,8,12 agreed with the predicted means within 0.003 and with the peak and valley tails at t=0.4 within 0.004. The formulas are proved above, not inferred from those checks.
