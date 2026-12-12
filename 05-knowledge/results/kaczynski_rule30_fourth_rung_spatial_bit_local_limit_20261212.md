# Fourth-rung Rule 30 histories have a span-one spatial local limit

**Proved for Gauss's fourth double-return rung**, using his [exact stable decoder and primitive reduction](https://github.com/eliottcassidy2000/math/blob/48000b721df7e65673919e302c8788fa57ecc4f7/05-knowledge/results/gauss_rule30_fourth_rung_spectrum_entropy_reversal_20261212.md). Sample uniformly from the *labeled* histories with primitive base word of length n, counting the half-turn choices as in that note. Let K_n be the number of ones in the base word. There are real constants μ and σ²>0 such that
```
sup over integers k | sqrt(n) Pr(K_n=k)
  − exp(−(k−nμ)^2/(2nσ²))/sqrt(2πσ²) | → 0.
```
There is no hidden parity class or other lattice exclusion in the central window. Numerical estimates (not used to certify the theorem) are μ≈0.51204 and σ²≈0.28978.

## The physical two-letter comparison

On the certified 7352-state stable graph, let A_0,A_1 count respectively the outgoing edges read with label 0 and 1. The twist permutation P commutes with each. Put A(t)=A_0+exp(t)A_1, λ(t) its positive Perron eigenvalue for real t, and ψ(t)=log λ(t). The moment generating polynomial of the lifted twisted histories is a twisted trace of A(t)^n. The constant multiplicity of the half-turn choices cancels from the normalized generating function. Near t=0 the Perron eigenvalue and its projection are analytic, and the twisted trace of the Perron projection is 1, since its rank-one positive eigenspace is fixed by the finite twist at t=0 and the eigenvalue of the twist cannot change continuously. Uniformly in a sufficiently small complex disk, the other spectrum contributes exponentially less than λ(0)^n. The nonprimitive histories at t=0 are exponentially negligible by the odd-repeat bound in Gauss's proof. Their effect on all probabilities, and all Fourier coefficients on the unit circle, is at most their relative count.

## Three literal loops certify the arithmetic span

The following are untwisted transitions from a state back to itself, with state given in the base-3 code of Gauss's replay:
```
515873   0111001110              (length, ones)=(10,6)
460667   1100000110000           (length, ones)=(13,4)
3892425  110011011001111100000   (length, ones)=(21,11)
```
All three were replayed in the stable graph. The determinants of the first with the second, and the second with the third, are −38 and 59. Their gcd is 1, so the cycle vectors span Z².

In particular, for θ≠0 mod 2π the spectral radius of A(iθ) is strictly less than λ(0). Otherwise equality in the triangle inequality against the positive Perron vectors forces a common edge phase up to a vertex phase coboundary: for some β, every cycle of length a and weight c satisfies θc−βa≡0 mod 2π. The three cycles span Z² and force θ≡0, a contradiction. This also covers parallel edges, by applying equality before summing them.

## Nondegenerate Gaussian with a full local limit

Set μ=ψ'(0) and σ²=ψ''(0). To see positivity, normalize A(0) by its positive right Perron vector to a finite Markov chain on labeled edges. Under the stationary chain, ψ''(0) is the limiting centered edge-weight variance per step, by differentiating its Perron moment generating function. Solve the finite Poisson equation for the centered conditional mean of the label at its source. Adding the resulting potential difference to each centered label makes a martingale difference, without changing the variance per step. If that variance is zero, every edge has the same centered weight up to that potential, so every cycle must have ones equal to μ times length. The three different cycle slopes rule this out.

Fourier inversion now gives the span-one local limit: near 0,
```
ψ(iθ)−ψ(0)=i μ θ − σ² θ²/2 + O(|θ|³).
```
On the scale θ=s/sqrt(n) the centered Fourier integral tends in L¹ to the Gaussian integral, using an exp(−c s²) bound in the small neighborhood. Away from zero use compactness and the strict spectral gap from the cycle certificate, hence exponential decay of the finite-matrix powers. L¹ convergence makes the error uniform in integer k. Removing the exponentially small nonprimitive mass preserves the limit.

This extracts a second statistic from the entropy reversal: the smaller fourth-rung total still occupies every central bit-count slice asymptotically. It does not assert monotonicity across other rungs.
