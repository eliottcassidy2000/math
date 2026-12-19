# At stride two the Gilbreath filter has an exact Fibonacci collision law

For Rule 30 F and ordinary difference P=1+S, the only alternative to x after reading the first full filtered row is x⊕1. At stride one [Euler's law](https://github.com/eliottcassidy2000/math/blob/1364ad21707b2db782c130adb4399a65ad9b0f9d/research/rule30-two-row-lag-filter-exact-collision-exponent.md) gives exact collision probability 2^(−N) on N second-row reads. At stride two the exponent becomes log₂(2/φ), with an exact two-track Fibonacci count. This sharpens the [generic all-stride bound](https://github.com/eliottcassidy2000/math/blob/838dae40b01bd30505a72ef5643bdb8c98fbf4d5/research/rule30-two-filtered-rows-reconstruction-at-all-strides.md) in this instance.

Write y_i=x_i⊕x_(i+1). The exact unfiltered stride-two discrepancy is
    D_i = F²(x)_i ⊕ F²(x⊕1)_i = y_(i−1) OR y_(i+1).
With i fixed write l=y_(i−1), m=y_i, r=y_(i+1), v=x_i. Direct substitution gives F(x)_i=l⊕m⊕vm and F(x)_(i+1)=m⊕r⊕(v⊕m)r. The one-step complement discrepancy is y. Now use the quadratic difference rule
    D_i=l⊕m⊕r⊕F(x)_i r⊕F(x)_(i+1) m⊕mr.
Substitution cancels the m and v terms, leaving l⊕r⊕lr, which is OR. This is a named two-step gate, not an affine quotient for the whole CA.

Observe N≥1 consecutive outputs of the second filtered row. A collision means the N+1 consecutive D values in question are all equal. In the underlying span of N+3 consecutive y bits:

- If every D is zero, the full span is all zero (both parity tracks are hit since N≥1).
- If every D is one, each of the two parity tracks separately has no adjacent zeros. Neighboring bits on the track are two sites apart in y. There are no other restrictions.

The y bits under a fair iid x are fair independent (the finite first-difference map has a free initial bit). Numerically, if a=ceil((N+3)/2) and b=floor((N+3)/2), the exact collision probability is
    [1 + F_(a+2) F_(b+2)] / 2^(N+3),
where F_0=0,F_1=1 are Fibonacci numbers. This is Θ((φ/2)^N), and its ratio to (φ/2)^N tends to φ^7/40. The first positive values are 5/8, 1/2, and 13/32. For full rows the collision locus consists of the constant y=0 case and the two independent golden-mean tracks with no adjacent zeros. Thus the exceptional locus has topological entropy log φ per site (lifting from y to x introduces just one free bit), even though it has fair measure zero.

The connection to the [five-position Zeckendorf control](https://github.com/eliottcassidy2000/math/blob/2f582aa66afadae8f5501f48cfbe292aa6f0ba53/research/gauss-affine-3-to-5-single-seed-zeckendorf-control.md) now has an exact address correspondence: complement each parity track to get a no-adjacent-ones word. This is a spatial grammar of collision rows, not a claim that the nonlinear stationary center follows a Fibonacci clock. Related archive ideas: [guarded addresses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), [marked cross-fold seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), and [finite versus persistent masks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md).
