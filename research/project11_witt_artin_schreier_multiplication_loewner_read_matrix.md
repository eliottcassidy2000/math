# A divided-difference matrix for multiplication in named Witt samples

[The coherent phase atlas](https://github.com/eliottcassidy2000/math/blob/92562aa368afde38b3bf600592ae2ade653c6949/research/project11-witt-phase-atlas-exact-count-fixed-multiplier.md) prices multiplication by the support of the marked row. Here is an explicit support formula in a different but compatible named observer: the [power-basis Teichmüller evaluations](https://github.com/eliottcassidy2000/math/blob/a34ad6a3624d9d439b252816fe500cdf239799ab/research/project11_witt_weighted_trace_sharp_moment_reciprocal_budget.md) for the Artin–Schreier model. At residue depth these samples are exactly phase-shifted evaluations. At higher precision we keep the named sample coordinates, not an assertion that the chosen evaluations remain Frobenius translates.

Let R=Z_p, let z satisfy B(z)=1 in the unramified degree-p extension, with B(X)=X^p−X. Write t for the p Teichmüller representatives in R, set γ_t=1/B′(t), and let S_t evaluate the degree-<p power-basis representative at t. The γ_t and the differences of distinct addresses are units. For a specified multiplier g(z) with deg g<p, the output S_a(g(z)x) is
```
 (g(a)+γ_a g′(a)) S_a(x)
 + Σ_(t≠a) γ_t [g(a)−g(t)]/(a−t) · S_t(x).
```
Thus modulo p^m an off-diagonal sample at t is needed **exactly when** g(t) differs from g(a) modulo p^m. It needs only m−v_p(g(a)−g(t)) digits, when that quantity is positive. The diagonal sample is governed by the displayed derivative correction, not just the fiber of g.

Proof: the Lagrange basis polynomial is ℓ_t(X)=γ_t B(X)/(X−t). Consequently ℓ_t(z)=γ_t/(z−t). For the coefficient of S_t(x), write
```
g(z)ℓ_t(z) = g(t)ℓ_t(z) + γ_t·(g(z)−g(t))/(z−t).
```
The second term is already a polynomial representative of degree at most p−2. Evaluating at a gives the formula, including the derivative at t=a. Arbitrary input sample values are independent because the Vandermonde determinant is a unit. Varying one unread input with nonzero coefficient proves necessity, even for adaptive sample queries on any transcript. This lower bound does not cover mixed linear queries that directly compute the desired output.

## One reciprocal: two off-pole reads, all p reads at the pole

For the named multiplier 1/(z−s), the representative is g(X)=B(X)/(X−s). Its samples vanish except g(s)=B′(s). If a≠s the formula collapses to
```
S_a(x/(z−s)) = (S_a(x)−S_s(x))/(a−s).
```
Both samples are necessary and sufficient, at every Witt precision. If a=s, *every* off-diagonal coefficient is the unit −γ_t B′(s)/(s−t), while the diagonal is B′(s)+γ_s B″(s)/2. For odd p, B″(s)/2 is divisible by p, so the diagonal is a unit as well. The pole output therefore needs all p samples even modulo p. In the characteristic-five packet of this abstract observer, the exact costs are 2 away from the pole and 5 at it.

For contrast, multiplication by z itself has unit off-diagonal coefficients γ_t, and diagonal a+γ_a. Exactly at a=1 this diagonal has valuation one; all other diagonals are units. So this almost-dense multiplier uses p−1 residue samples at a=1, and all p at every higher precision, needing one fewer digit from that one diagonal sample. These are named-coordinate effects in a supplied cyclic chart, not a reconstruction of the arithmetic source's fourth residual.
