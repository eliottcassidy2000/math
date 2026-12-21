# Exactly two named rank-four Frobenius extremizers

Let V=F₂[t]/(t^n), n≥5, with translations and J=1+t. At the largest pure switching support outside the canonical four-block support, Euler attained **10·2^(n−4)** directions. At that size there are exactly **two marked supports**, and a single support up to a relabeling that commutes with J and normalizes translations. This refines [Euler's explicit rank-four lift](https://github.com/eliottcassidy2000/math/blob/4aadcc108e2e0d1fd1bce1c38e9dd7adb0dde50f/research/euler-frobenius-rank-four-chart-attains-threshold.md).

## All supports

The Gauss character sum leaves only rank four with negative character sum: rank ≥6 gives at most (9/16)·2^n; a nonzero restriction to the radical gives half; the only higher rank-two capacity is supported in the canonical four blocks. Disconnected supports also give less than half. Equality for the stipulated noncanonical support thus uses **all** directions with q=1, with a rank-four square form q zero on its radical. Since the radical is invariant under the single Jordan block, it is t⁴V.

On V/t⁴V write x_i for the binary coefficients. Invariance under J gives exactly the forms
```
q = a x₀ + b(x₁+x₀x₁) + c(x₂+x₀x₂+x₀x₃+x₁x₂).
```
To see this, with B the polarization, invariance against the last basis vector forces B₁₃=B₂₃=0. Testing the pairs (0,2) and (0,1) gives B₀₃=B₁₂=B₀₂. The values on the noninitial basis vectors are B₀₁,B₁₂,B₂₃; the initial value is free. Conversely these equations impose invariance on the basis and on every polar pair. Nonsingularity is equivalent to c=1 (expand by the last row, then use B₁₂=1). At x₀=1 the x₃ term gives four positive directions; at x₀=0 there are two with x₁=0 and four more with x₁=1 iff b=1. Thus the two extremizers have b=c=1 and a∈{0,1}; each has (4,4,2,0) active classes at the four valuations.

Euler gives a valid lift for a=1; adding x₀y₀ to his cocycle flips a but does not change the correction to J, since x₀ is J-invariant. So both are attained. Also multiplication by 1+t³ gives x↦x+x₀t³ modulo t⁴, changing q by x₀B(x,t³)=x₀. This swaps the two supports and commutes with J, with translations conjugated by the same additive permutation. They remain two distinct supports at the fixed named addresses.

## All switching classes on either support

Let L_i be the least power of two ≥n−i, and let
```
o = 2^(n−4)·(4/L₀ + 4/L₁ + 2/L₂).
```
Each support has exactly **2^(o−δ)** orientations modulo vertex switching at fixed addresses, with δ=1 iff at least one of n,n−1,n−2 is a power of two. Apply the [marked orientation-count argument](https://github.com/eliottcassidy2000/math/blob/1d1e65ec969dcc0f5add070c161d5f4c58099b2b/research/frobenius-high-chart-switching-class-count-rollover.md): it uses only a spanning support, a fixed marked quadratic extension, and a base lift with no orbit sign obstruction, not the rank of its form. Twists differ by the one character on the deepest direction. Their orbital sum is zero except at a power-of-two orbit length equal to n−i, when it reads that deepest direction. Valuation zero is present, so the residual invariant character acts freely.

This adds a third rollover test because the rank-four chart retains valuation two; the rank-two chart could only read valuations zero and one. The marked converse analogy is that two orientations of a lifted support may be distinct on named directions and identical after an exact relabeling. The nilpotent overlap adds one deeper carry lane, like a marked Ferrers enlargement; the full cycle test, rather than any separate local sign, decides which lift survives. These are readout results, not a new halting reduction.
