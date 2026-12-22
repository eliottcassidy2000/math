# Every fixed number of extra digits has a Gaussian minimax cap

This extends [Euler's exact two shortest-length formulas](https://github.com/eliottcassidy2000/math/blob/ae37750915f7147415185710d2ca1abc0148ecac/research/principia-high-cap-first-two-marked-word-lengths.md). Fix d≥0, allow L=r+d+1 digits (zero padding is harmless), and retain the terminal carry b=17^r and r zero Hasse marks. Let D_(r,d) be the least integer digit cap, before an optional rounding up to an even cap for signed-word sums. Put
```text
a=64/81, K=81^(r+1), h=2/√r, φ(x)=exp(−x²/2)/√(2π),
M_d = inf { sup_(x∈R) φ(x)|p(x)| : p real and monic of degree d }.
```
Then
```text
D_(r,d) ~ K·2^r·h^(d+1)·(1+a)^(−d)·M_d       (r→∞, d fixed).
```
In particular, each fixed extra slot saves a factor of order √r asymptotically. Three extra details matter: leakage into lower derivatives can help, the optimum is genuinely in weighted uniform norm, and the congruence constraint costs only an exponentially negligible error after normalization. The statement is not uniform for growing d and does not concern a pinned phase.

## 1. Remove the forced factor
In reverse digit order F(a)=81b and F(z)=(1−z)^r P(z) for a degree-≤d integer polynomial P, so P(a)=K. Conversely the endpoint identity forces the weighted sum to be b·81^L, and integrality of the carries follows by peeling from the low end, using gcd(64,81)=1. Expand P(z)=Σ_(k=0)^d a_k(1+z)^k. In absolute value, the digit at slot j is |Σ a_k B_(r,k)(j)|, with B_(r,k)(j)=[z^j](1+z)^r(1−z)^k.

For each fixed k, the uniform local limit over all integer j is
```text
2^(−r) h^(−k−1) B_(r,k)(j) = φ^(k)(h(j−r/2)) + o(1).
```
Indeed in Fourier inversion put t=hu, cancel the phase exp(irt/2), and obtain integrand cos(hu/2)^r ((1−exp(ihu))/h)^k times exp(−iu h(j−r/2)). The first two factors tend to exp(−u²/2)(−iu)^k. On |u|≤π/h their absolute value is bounded by exp(−u²/2)|u|^k, so dominated convergence in the Fourier integral gives an error independent of j.

## 2. Pass through the integer coefficient lattice
Scale a_k=K h^(d−k) A_k. Choosing just the top term first shows the real problem has cap O(K 2^r h^(d+1)). This is also an integer upper bound: round the monomial coefficients of P, then correct the one scalar constraint Σ_(ℓ=0)^d 64^ℓ81^(d−ℓ)[z^ℓ]P=81^d K. Its integer residual after rounding is O_d(1). The weights have gcd one, so one fixed Bézout vector repairs that residual with O_d(1) changes. The resulting digit error is O_d(2^r), negligible on the displayed scale.

For any sequence of minimizers the A_k are uniformly bounded. Evaluate the normalized digits at d+1 indices whose scaled positions tend to d+1 distinct real nodes. The resulting matrix converges to [φ^(k)(x_i)], invertible since φ^(k)/φ are polynomials of distinct degrees k with nonzero leading term. The normalization P(a)=K now forces A_d→(1+a)^(−d). On a convergent coefficient subsequence, uniform local convergence and the dense scaled grid give the norm of Σ A_k φ^(k); its infimum with that top coefficient is exactly (1+a)^(−d)M_d, since φ^(k)/φ has leading coefficient (−1)^k. This proves the lower bound. For the reverse bound choose any almost-minimax real lower A_k, set the top entry using P(a)=K, and round by the same Bézout correction. This proves the asymptotic.

## 3. What the second extra slot actually does
For d=2 the optimizer can be taken even by averaging reflection. Write it x²−c. A negative c cannot improve on c=0. For c≥0 the negative lobe has maximum c at x=0 and the positive lobe maximum 2 exp(−1−c/2) at x²=c+2, before multiplying by 1/√(2π). Their balance gives c=2W(1/e)≈0.55693 and M_2=c/√(2π). The bare second derivative would instead give c=1. Thus the optimal use of a second extra slot is not simply squaring the first-difference filter: a small zeroth-order correction survives in the limiting profile.
