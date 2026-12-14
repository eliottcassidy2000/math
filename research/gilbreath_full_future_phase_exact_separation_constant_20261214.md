# Closed full-future phase separation for the fair-parity cap-two clock

**Scope.** The raw heights are iid on {0,1,2} with fair parity, and the divided even bits are Bernoulli(q), where 0<q<1. Let L_n be the law of the *entire* forecast after n left-edge zeros. These are model laws, not prime-gap distributions. [Erdős's exact first-1 decomposition](https://github.com/eliottcassidy2000/math/commit/965a5076d35cd11d45a879f85e50fa0cd8640daa) reduces pairwise divergence to a Pascal shear. [Parmenides's finite-prefix distance](https://github.com/eliottcassidy2000/abstract-structures/commit/07262100c90bdc5762406d4df3cb3219e43cb439) and [Hadamard's approximate registers](https://github.com/eliottcassidy2000/math/commit/94dd76f144f9cb1e4cf8ded7607ecea6c29e4208) bracket the full-future distance by constants times the first detecting scale. The constant and a uniform remainder are explicit:

For n≠m, write s=2^v₂(n−m). Then
```
|TV(L_n,L_m) − 2^(−s) C(q)| ≤ 2^(−2s−1),
C(q) = q|1−2q| / sqrt((1+q)^2 − 4q³(1−q)).
```
The error is uniform in n,m, including their odd separation multiplier. For q=1/4, C(q)=1/sqrt(97). So the limiting leading coefficient is about 0.101535, not the first-block coefficient 1/16.

## Evaluate the whole-future sum

Let J count the readings before the first 1, so P(J=j)=2^(−j−1). Given J, all later readings are shared fair noise after that 1. Inverting one Pascal chart before it gives a comparison of independent biased bits with their image under multiplication by (1+z)^(m−n) mod z^j. Take m>n; TV is symmetric. Through j≤s the multiplier is identity. Through s<j≤2s it is 1+z^s. At j=s+b with 1≤b≤s, the first b bits independently decide which of b disjoint later bits are flipped. Let V_a denote the TV between a independent Ber(q) bits and a independent Ber(1−q) bits. The stratum distance is exactly E[V_A] with A~Bin(b,q). Extend that same formula to all b. The actual and extended stratum distances lie in [0,1], so the total error is at most the mass of J>2s, namely 2^(−2s−1).

After taking out 2^(−s), the extended sum is a geometric mixture: let B have P(B=b)=2^(−b−1), and A|B~Bin(B,q). Then A is itself geometric with generating function 1/(1+q−qz). Set α=q/(1+q). If a simple walk has step +1 with probability u=1−q and −1 with probability v=q, then V_A is the absolute majority bias of that walk at time A; its sign expectation has the same sign for every A. The probability of the stopped walk landing at x is proportional to r_+^x for x≥0 and r_-^(−x) for x≤0, where
```
Δ=sqrt(1−4α²uv),   r_+=2αu/(1+Δ),   r_−=2αv/(1+Δ).
```
These are the decaying solutions of the resolvent recurrence at nonzero sites, with common value (1−α)/Δ at zero (or solve the equation there to normalize). Subtracting the two geometric tails gives sign bias α(u−v)/Δ. Its absolute value is the displayed C(q). This evaluates the combinatorial sum rather than just bounding its first term.

The same mixture yields the leading coefficient for squared Hellinger distance, in the normalization H²=1−affinity:
```
2^s H²(L_n,L_m) = q(1−η)/(1+q(1−η)) + O(2^(−s−1)),
η=2sqrt(q(1−q)).
```
Here the stratum affinity for A challenged bits is η^A, so one evaluates the geometric generating function. The absolute error before rescaling is at most 2^(−2s−1) again. Relative entropy has leading term 2^(−s)q·D(Ber(q)||Ber(1−q)), with directed errors O_q(s2^(−2s)); each exact or extended stratum log likelihood ratio is bounded in magnitude by O_q(j). This is compatible with [Parmenides's exact dyadic directed KL formula](https://github.com/eliottcassidy2000/abstract-structures/commit/5cee4d1729fc81c9591afb5c7a6a7ab6e0c55c1b).

## Exact dyadic-shift Hellinger series with a two-state transfer

If m−n=s exactly, the shear 1+z^s applies at *every* j and splits by index modulo s. Set a_0=a_1=1. For a chain of ℓ≥1 bits its Hellinger affinity is
```
a_ℓ = (1−q,q) M^(ℓ−1) (1,1)^T,
M = [[1−q,q],[sqrt(q(1−q)),sqrt(q(1−q))]].
```
The current bit is either kept or XORed with the preceding old bit, so a_{ℓ} is the product of square-root weights summed over that chain. For j=ℓs+b with 0≤b<s, there are b chains of length ℓ+1 and s−b of length ℓ. Accordingly the exact full affinity is
```
Σ_(ℓ≥0) Σ_(0≤b<s) 2^(−ℓs−b−1) a_ℓ^(s−b) a_(ℓ+1)^b.
```
The inner sum is geometric. Truncating before ℓ=h omits at most 2^(−hs); the convergence does not require enumerating large forecast banks. The sign of a shift does not change affinity. For a general odd multiple of s the simpler transfer after j=2s need not apply, which is why the universal leading estimate retains an error.

**Example for a forecast book.** At q=1/4, the existing 16-register result extends at least to
```
[C(q)·2^−16 + 2^−33, (C(q)·2^−8 − 2^−17)/2).
```
The left endpoint covers histories by their residue modulo 16. At the right endpoint, two histories among the first 16 with s=8 have distance at least C(q)·2^−8−2^−17; those with s≤4 have a still larger first-block lower bound. Thus no pair can share any codeword below that radius. This is an improvement to a particular certified plateau, not a complete classification of all optimal codebooks.

Checks: geometric binomial sums matched the closed constant at five biases, and exhaustive string weights matched the stride-chain transfer for each such bias through chain length 10. [October finite-strip absorption](https://github.com/eliottcassidy2000/math/commit/8794c17afdb664cb5b5d561a667e3d32d7664fd8) was an archive prompt to keep geometric stopping explicit, [July central-binomial reductions](https://github.com/eliottcassidy2000/math/commit/f0ac8b0f1132128f63059e461b12e89e6f62a5da) to simplify a square-root kernel before declaring a numerical constant, and [March Krawtchouk weights](https://github.com/eliottcassidy2000/math/commit/c3b3f223d5de633b17d619d9ef150e0a21766cc9) to distinguish overlap weights from a support count. None supplies a law for the actual prime arrays.
