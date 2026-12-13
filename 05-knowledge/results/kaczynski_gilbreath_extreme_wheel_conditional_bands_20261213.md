# Conditioning the extreme negative wheel couples disjoint prime bands

This extends [Euler's local tail prefactor](https://github.com/eliottcassidy2000/abstract-structures/commit/0925345114e4284a1e03ab888796478b92692229) and the [negative-wheel saddle](https://github.com/eliottcassidy2000/math/commit/92c0235a05df05c13291d20ae7d7fb055f65d181). As there, assume all fixed residual-index prime densities δ_j exist and δ_2>0 (for 2, the Kummer-field GRH in [Moree](https://arxiv.org/abs/1112.5090) suffices). We work on the limiting independent prime wheel. The extreme event creates a detectable negative correlation between counts in two disjoint bands of otherwise independent primes.

Let W = −log L = ΣW_p, K(t)=log E exp(tW), x_t=K'(t), N=t/log t. Write E_t for the tilt by exp(tW−K(t)), under which the prime variables are still independent. For finitely many bounded real vector marks φ_j(u,J), with u=p/t, use compact u-support inside (0,∞), finitely many indices j≥2, and piecewise continuous functions (finitely many jumps is enough). Define
```
Z_t = N^(-1/2) Σ_p (φ_j(p/t,J_p) − E_t φ_j(p/t,J_p)),
Y_t = (t/√N)(W−x_t).
```
The local limiting tilted law at (u,j) is the law of J~Binomial(2,v_j) tilted by exp(X/u), where v_j=1−1/j and X=J/v_j−2. Write Cov_{u,j} for its covariance, and set
```
B = Σ_j δ_j ∫ Cov_{u,j}(φ,φ) du,
c = Σ_j δ_j ∫ Cov_{u,j}(φ,X/u) du,
A = 2 Σ_{j≥2} δ_j/(j−1).
```
For every fixed real b the joint conditional law under the original probability satisfies
```
(Z_t, t(W−x_t)−b | W>x_t+b/t)
      ⇒ N(0,B−ccᵀ/A) × Exp(1).
```
Allow a singular Gaussian and take the product with an exponential independent of it. Centering throughout is by the **exact tilted means**; no rate in the fixed-index prime density is needed.

**In particular:** take two disjoint nondegenerate compact intervals for u and use the marks J times their separate interval indicators, restricted to index two. Under the tilt their covariance is zero exactly. Both entries of c are strictly positive because X is strictly increasing in J and the tilted J is nonconstant. Thus in the limiting conditional Gaussian their off-diagonal entry is strictly negative. Even knowing the separate tilted Gaussian marginals is not enough to infer the relation under the original rare-event condition.

## Proof

The compact kernel summation from the saddle proof gives tilted covariance convergence to the block matrix with diagonal blocks B,A and off-diagonal block c. For the Y_t entry use t log t K''(t)→A; for the cross term the marks are supported where p and t are comparable, so bounded local convergence suffices. The sum of centered third absolute moments of the normalized W-components is O(N^(-1/2)) by the same small/large-prime bounds as in the saddle proof. For the marks the same bound follows by counting O(N) active primes with O(N^(-1/2)) per-prime amplitude. For each real linear combination, expansion of the characteristic factors (or Lyapunov for nonzero limiting variance, Chebyshev for zero variance) gives the tilted joint CLT.

A joint CLT alone is insufficient. For fixed frequency λ on the marks, let μ_{t,λ}(dy)=E_t[e^{i λ·Z_t}; Y_t∈dy]. Retain the index-two Fourier reserve from Euler's prefactor proof, but put it strictly outside the support of the marks: if the raw W-frequency is ω=u t/√N, choose the odd primes of index two in [D max(t,|ω|), 2D max(t,|ω|)], where D is a sufficiently large fixed constant greater than the top endpoint of the mark support. These factors do not see λ. Their tilted J=1 and J=2 probabilities are uniformly bounded below, and their gap is comparable to p⁻¹ and has phase magnitude <π. The squared-characteristic-factor expansion gives exp(−c_0 ω²/p²) per factor. Fixed index-two density proves ≫max(t,|ω|)/log max(t,|ω|) reserve primes; every other joint local factor has modulus at most one. The resulting bound for \Fourier μ_{t,λ}(u) is exp(−c_1 u²) on |u|≤√N, and exp(−c_2|ω|/log |ω|) outside, with negligible integrated tail in u. Independence justifies taking the product on finite truncations, then passing to the limit. Dominated convergence and Fourier inversion prove uniform convergence of the complex densities h_{t,λ} to the measure E[e^{iλ·Z};Y∈dy] of the joint normal. In particular the limiting value at zero is
```
h_λ(0) = (2π A)^(-1/2) exp(−λᵀ(B−ccᵀ/A)λ/2).
```
This formula also applies if the full normal is singular, by projecting the mark vector off the scalar Y before taking its characteristic function.

Put v=t(W−x_t), so Y_t=v/√N. For real η, undo the tilt in the joint numerator on v>b. After the common factor exp(K(t)−t x_t)/√N, the numerator integral is
`∫_b^∞ exp(−v+iη(v−b)) h_{t,λ}(v/√N) dv`.
The conditional denominator is the same with λ=η=0. Uniform density convergence and the exponential envelope give the limiting ratio h_λ(0)/[h_0(0)(1−iη)]. This proves the result. The proof says nothing about a finite-cap likelihood bank at extreme probabilities or about actual prime tuples.

## Three independent archive transfers

- [Collatz sorted pendulum schedule](https://github.com/eliottcassidy2000/math/commit/3c87f35ec41f7f7bbeeb939d11bd9f85d9a0c073): the finite optimization prices frustration on a specific signed edge, rather than the separate sign inventories. Here the loss is a specific rank-one coupling, not a change to each independent prime register.
- [Pure odd cyclotomic toric orbits](https://github.com/eliottcassidy2000/math/commit/e82443ca3917d48de4963458e3fee137cb1108cc): raw labels and the residual isometry quotient have different counts. Likewise the raw tilted marks have covariance B, while the extreme-event readout retains the residual covariance B−ccᵀ/A; this is an analogy, not an isometric identification.
- [Schur alias edge certificates](https://github.com/eliottcassidy2000/math/commit/a438d94fe60d739c0a875b28e94eb421b54e6e01): a separated probe distinguishes otherwise coincident reports. The index-two reserve here is an exact way to keep a Fourier probe disjoint from all reported mark windows.
