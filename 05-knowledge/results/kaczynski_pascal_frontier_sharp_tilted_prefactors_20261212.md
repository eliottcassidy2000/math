# Sharp two-sided tilted prefactors for the fixed-bank frontier

2026-12-12. [Euler's Gaussian and large-deviation regimes](https://app.slack.com/archives/C0CR5PHT4LR/p1797052070977139) follow the [arbitrary-degree Pascal frontier](kaczynski_pascal_fixed_bank_and_exact_physical_one_lie_20261212.md). The tail also has an exact leading prefactor that preserves the entire height-one rule, not just its saturated value.

Write n=h−1, L=Δ−1, K(x)=1+x+...+x^L, B(j) for the height-one budget (zero for j≤0), B∞=B(L), and A(x)=Σ_(j≥1) B(j)x^j. Then F(h,D)=[x^D] K(x)^n A(x). For ranks with D/n bounded away from 0 and D below the mean nL/2 by much more than √n, choose λ∈(0,1) with λK'(λ)/K(λ)=D/n. Let σ²_λ be the variance of the distribution with mass λ^a/K(λ) on a=0,...,L. The sharp estimate is
```
 F(h,D) =
   K(λ)^n λ^(−D) A(λ) / √(2π n σ²_λ)
   · [1 + O(n^(−1/2) + 1/{n(1−λ)²})].
```
It is a relative asymptotic throughout that below-mean moderate range, not just at fixed slope. Constants may depend on the degree, noise budgets, and the fixed positive lower bound for D/n.

The upper tail of the frontier is just as explicit. Put H(j)=B∞−B(L−j), with H(j)=0 for j≤0, and let A_H(x)=Σ_(j≥1)H(j)x^j. Then exactly
```
 B∞ Δ^n − F(h,D) = [x^(nL+L−D)] K(x)^n A_H(x).
```
Hence in the reflected lower-tail range its sharp prefactor uses A_H, which in general is not A. In particular an exactly symmetric digit kernel need not give symmetric noise prefactors.

## Proof

Tilt each digit from the uniform distribution to the mass λ^a/K(λ). If S_n is the sum of n tilted digits, exact expansion gives
```
 F(h,D)/(K(λ)^n λ^(−D)) = Σ_(j≥1) B(j) λ^j P_λ(S_n=D−j).
```
Uniformly for λ in a fixed interval [c,1] with c>0, Fourier inversion gives the lattice local normal approximation with error O(n^−1) uniformly in the argument. Briefly, the centered characteristic function is 1−σ²_λ t²/2+O(|t|³) with uniform remainder and variance bounded below. On small |t| its nth power differs from exp(−nσ²_λ t²/2) by O(n|t|³ e^(−c'nt²)); this integrates to O(n^−1). Away from 0 the modulus is uniformly less than one on [−π,π], because adjacent digits both have positive masses. Extending the Gaussian integral to the whole line is exponentially harmless.

Here the mean is exactly D. Replacing the central Gaussian e^(−j²/(2nσ²_λ)) by 1 changes its weighted average by O(Σ j² B(j)λ^j/(nA(λ))). This is O(1/[n(1−λ)²]) since B is bounded above and is at least B(1)>0 for j≥1. The uniform absolute local error gives the remaining relative O(n^−1/2). Positive derivative of the tilted mean shows that the assumed below-mean separation is exactly what makes √n(1−λ)→∞ in the moderate regime. The reflection identity is only the change of index s↦nL−s in the exact convolution, using palindromy of K. Its boundary weights H are nonnegative, eventually positive and constant; the same weighted estimates apply (one may omit leading zero terms).
