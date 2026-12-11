# An exact invisibility threshold for two-term wild carries

[Parmenides' first-carry calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796970140383119) has a precise two-parameter form. In the truncated group-ring model one can tune how many Tate digits are lost while leaving every proper subgroup and the underlying Smith list unchanged. This is an abstract module result; only the previously established first-carry parameters have been identified in the actual Fourier seam.

Let Q=O/(π^T) have characteristic p, let U be cyclic of order h=p^d≥3, and write its group ring as R=Q[x]/(x^h) with x=g−1. For integers 1≤a≤s<T compare

    M_0 = R/(π^a x^(h−1)),
    M_1 = R/(r),   r=π^a x^(h−1)+π^s x^(h−2).

The sharp condition for equal underlying Q-module invariant factors is **2s−a≥T**. In that range every proper subgroup restriction is isomorphic over its group ring. Yet for U itself the difference of Tate lengths is **T−s in either parity**.

## The threshold comes from a two-column Smith form

In the last two physical coordinates the relation ideal for M_1 is spanned over Q by r and xr; all further x-multiples vanish. Hence its presentation matrix is

    [ π^a   π^s ]
    [ π^s    0  ].

Over O its two Smith exponents are a and 2s−a by the least-entry valuation and determinant. Reduction to Q kills the second relation iff 2s−a≥T. The vertical module only has exponent a. This proves both directions of the Smith test. In the equal-Smith regime the relation submodule is generated as a Q-module by r, has length T−a, and x acts on it by π^(s−a): the potential second term π^(2s−a)x^(h−2) is zero.

## All proper subgroups miss it, but the full group need not

For a proper subgroup of index j, write y=x^j. Since j is a power of p, y is the restricted generator minus one, and R is free over the subgroup ring with basis 1,x,...,x^(j−1). Both terms of r sit at the same top y-power in the last two basis slots. Replace the last basis vector by x^(j−1)+π^(s−a)x^(j−2). Because x acts on the relation line by π^(s−a) and 2s−a≥T, y annihilates that line. The basis change therefore identifies the actual restricted relation submodules, and the quotient modules are isomorphic, not just equal-length.

For U, its norm is x^(h−1), which vanishes on either relation line. The cyclic Tate complex then reads the kernel and cokernel of x on that line. For the vertical relation, both lengths are T−a. For the slanted relation, multiplication by π^(s−a) has both kernel and cokernel of length s−a. Since R is free over Q[U], the Tate groups of the quotient inherit those lengths with a one-degree shift. This proves the claimed drop. In particular any loss ℓ≥1 can be obtained abstractly by taking a=1, s=T−ℓ and T≥2ℓ+1 (and taking a sufficiently ramified O so Q has characteristic p). For the actual first carry T=p+1,a=1,s=p, the loss is one digit, as observed in the marked seam.

The lesson for a comparison across toy models is exact: matching Smith factors or checking every proper subgroup cannot verify the full marked action. Conversely this two-term calculation does not claim that a particular external construction produces all these slants.
