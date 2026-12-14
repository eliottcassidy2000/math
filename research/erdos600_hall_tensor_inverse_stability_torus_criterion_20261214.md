# Exactly when cancellation of a known Hall partner is stable

In the [tensor cancellation law](https://github.com/eliottcassidy2000/math/blob/bd61927dc940ab253a046982c3acb956bded4f07/research/erdos600_hall_profile_tensor_cancellation_20261214.md), represent a Hall profile by its source masses on rational slopes. For a known nonempty partner Q, let F_Q be the Laurent polynomial whose exponents are the prime valuations of its slopes and whose coefficients are its source masses. Let d include all primes occurring in Q (the empty set is allowed). Then
```
||X−Y||_1 ≤ C_Q ||X⊗Q−Y⊗Q||_1  for all live Hall profiles X,Y
```
holds **if and only if F_Q has no zero on the unit d-torus**. Norms count source-mass discrepancy on the exact slopes, not an error in a single matching count. The test holds even if X,Y use additional primes, and failure is witnessed by connected tree profiles.

## Nonvanishing gives an absolutely summable inverse

If F_Q is nonzero on the compact torus, 1/F_Q is smooth there. Its Fourier coefficients g_n are absolutely summable: apply integration by parts with (1−Δ)^k for an integer k>d/2, obtaining |g_n|≤O_Q((1+||n||²)^(-k)). Fourier multiplication gives g*Q=δ_0. Convolve with the signed input and use the ℓ¹ convolution bound. Additional primes merely index disjoint cosets of the subgroup carried by the known partner, so apply the same inequality on each coset and add.

## A torus zero gives tree-realizable near-collisions

Write a torus zero as e^(iθ). On the integer box [−L,L]^d take u_n=exp(−i n·θ) and zero outside. Away from a constant-width boundary the convolution with Q vanishes, by the zero relation; its ℓ¹ mass is O_Q(L^(d−1)), while ||u||_1=(2L+1)^d. At least one of the real and imaginary parts has ℓ¹ norm at least half this much, and either part's output mass is at most the same boundary bound. Fix L, approximate this real signed vector by a rational one arbitrarily closely in ℓ¹, and multiply by a common integer. Choose that integer to clear coefficient denominators and all rational-slope denominators, so both the positive and negative parts are valid integer Hall profiles. If needed add the same nonzero Hall atom to both. Each is realized by a connected tree, and scaling preserves the input/output discrepancy ratio. The ratios diverge as L→∞. Thus an exact inverse can exist without being uniformly stable.

**Smallest clock example.** Take Q with unit source mass at slopes 1 and 2. It is the polynomial 1+z. Split unit masses at slopes 1,2,…,2^L (powers of two, indexed by exponents 0,…,L) into even and odd exponents. The difference convolves to the two endpoint masses only, while the input ℓ¹ discrepancy is L+1. This is an exact pair of large Hall profiles whose intermediate differences all cancel under a known partner. In contrast, a partner having one source-mass atom strictly bigger than the sum of all others has a simple explicit stability constant, the reciprocal of that excess, by the reverse triangle inequality.

This stability assertion concerns the full retained profile and does not change the scope of the open Erdős #600 extremal problem.
