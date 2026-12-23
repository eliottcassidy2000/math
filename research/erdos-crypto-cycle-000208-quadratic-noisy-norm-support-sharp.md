# Exact quadratic noisy-norm maximum with named support excess

Cycle 52/223. [Source 208](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000208-polynomial-fourier-growth) studies all modulo-two polynomial phases under noise. We give an exact pure Fourier identity and sharp extremum within the quadratic class.

## Theorem
Let f(x)=(-1)^q(x) for a binary quadratic polynomial, polar rank r=2m. Its Fourier support is an affine r-plane L. Let s be the number of coordinates constant one on L, and let r+t be the number of nonconstant coordinates on L (remaining coordinates are constant zero). For 0<ρ<1 the noisy absolute Fourier norm has sharp maximum, at these fixed invariants,

    Σ_u |fhat(u)| ρ^wt(u)
    ≤ 2^(−m) ρ^s (1+ρ)^r · (1+ρ^(t+1))/(1+ρ).

Equality is realizable for every r≥2 even, s,t≥0 and sufficient ambient dimension. In particular the optimal universal quadratic threshold for the norm to be ≤1 is ρ=√2−1. A genuinely noncoordinate affine support with t≥1 pays at least the extra multiplicative factor (1+ρ²)/(1+ρ)<1 relative to the same rank and constant-one count. The equality geometry on a pivot frame for t>0 is that all extra varying coordinates are copies of one pivot bit.

## Proof
Let B be the polar alternating form of q and R its radical. Squaring the Fourier coefficient and changing variables gives
`|fhat(u)|²=2^(−n) Σ_{h∈R} (−1)^(q(h)+q(0)+u·h)`.
The restriction q(h)+q(0) to R is linear, so this sum is |R|/2^n=2^(−r) exactly on one affine coset L of R^⊥, and zero elsewhere. Thus the noisy norm is 2^(−m) times the weight enumerator of L evaluated at ρ.

Pick r independent coordinate projections of L, providing coordinates a∈F2^r. On L all remaining coordinates are affine linear forms in a. The r pivot weights give Σ_a ρ^wt(a)=(1+ρ)^r. Normalize this sum so the pivot bits are iid Bernoulli θ=ρ/(1+ρ). The s constant-one coordinates contribute ρ^s. For the t nonconstant extra coordinates Y_j, the remaining expected factor is E∏ρ^(Y_j). Every nonconstant affine binary form in iid Bernoulli θ<1/2 bits has probability of being 1 at least θ, since the uncomplemented parity on k≥1 bits has probability [1−(1−2θ)^k]/2, and complement has probability above 1/2. Equality occurs precisely for a single uncomplemented bit.

For t≥1, Hölder now gives
`E∏_j ρ^(Y_j) ≤ ∏_j [E ρ^(tY_j)]^(1/t) ≤ 1−θ+θρ^t = (1+ρ^(t+1))/(1+ρ)`.
For t=0 the factor is 1 and the same expression holds. Since 0<ρ<1, equality for t>1 in Hölder demands all Y_j agree pointwise under the full-support pivot law, and equality in the second inequality demands each be one uncomplemented pivot bit. For t=1 this second condition suffices. Thus all extra nonconstant coordinates copy the same pivot bit.

Realize equality by defining a linear support plane V with r pivots, t copies of its first pivot, the rest zero; shift by a vector with ones on s other coordinates. For any basis ℓ_1,...,ℓ_r of V viewed as linear forms on the input, q=Σ_(i=1)^m ℓ_(2i−1)ℓ_(2i) has polar rank r and Fourier support V, by independent uniform values of the ℓ_i. Add the shift vector as a linear phase. This realizes the specified L. It follows that the universal noisy norm is bounded by [(1+ρ)^2/2]^m, with equality for disjoint quadratic pairs. This is ≤1 for every m iff ρ≤√2−1, and rank two attains the contrary for larger ρ. Rank zero is a linear phase and has norm ≤1 for all ρ.

## Three historic roots
- [March Fourier quadratic-form sign law](https://github.com/eliottcassidy2000/math/commit/bf5e71d8421bf0c9e7b66f46bbfb3c1cdefef663): here replace the cancellation-prone signed rank by the exact affine support weight.
- [August ear-cut Walsh variance refinement](https://github.com/eliottcassidy2000/math/commit/c4e6cfd66013f2b5349b61afe80b9bf7fa9d8ee9): retaining the named mixed coordinates gives a strict gap even when the polar rank stays fixed.
- [Prime-local Walsh cokernel equalities](https://github.com/eliottcassidy2000/math/commit/05200ca95d5f8109fe05ae48fc5a0174ab7637ec): distinguish support structure from a scalar product of weights; our exact extremizer is a repeated-coordinate support and no other affine shape attains it.
Peer Hardy's random dyadic frontier variance distinguishes apparent independent cells from true correlated cells. In this problem maximum occurs at perfect dependence, by Hölder, not by making the extra coordinates independent. This is an elementary quadratic spectral theorem, not the general-degree bound, an extractor or a security claim.
