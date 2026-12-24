# Marked exterior entropy separates spectral concentration from distinct vertex names

For the cyclic interval tournament, **one and the same positive operator** has a localized spectral law and a spreading law on actual distinct vertex sets. Its rth exterior power gives both, with an explicit finite marked density. This complements the [unmarked half-order threshold](https://github.com/eliottcassidy2000/each-problem/commit/ab06212d5b44a23e2740a099ac18e7690811473c) and the separate [named cycle entropy](https://github.com/eliottcassidy2000/each-problem/commit/28f9d3273be1bbcc0cfdc42adbb94f694376bf61).

## One operator, two marginals

For n=2m+1, let A be the cyclic interval adjacency and G=AAᵀ−m²J/n, removing the trivial constant mode (J is the all-ones matrix). It is positive semidefinite, with eigenvalues λ_j including the zero constant mode. For fixed r≥1 and r<n, normalize Λ^r G to have trace 1. Its eigenbasis probabilities are p_J=∏_(j∈J)λ_j/e_r(λ). Its named vertex probabilities are
`p_I=det G[I]/e_r(λ)`, |I|=r.
The latter are the fixed-size determinantal law in the sense of [Kulesza–Taskar](https://www.alexkulesza.com/pubs/kdpps_icml11.pdf). The common joint law is `p_J |det U[I,J]|²`, where U is the normalized cyclic Fourier eigenbasis. Both marginal identities follow by Cauchy–Binet. Exterior powers enforce distinct vertex names exactly. They do not determine directed cyclic order, so this is not a replacement for the named squarefree adjacency determinant.

## Exact marked minors: folded cyclic spacings with a parity correction

The entry (AAᵀ)_(i,j) is m−d(i,j), by overlap of the two outgoing intervals. Fold the *actual named labels* by h_i=2i mod n. Sort the h-labels of I around the n-cycle and let d₁,…,d_r be the positive consecutive folded gaps including the wrap (d₁=n for a singleton). Then
```
det G[I] = (1/4)·(∏ d_j)·[1 − (1/n) Σ_(d_j odd) 1/d_j].
```
To prove it, divide G[I] by n and switch each row and column by its half-sign σ_i=(-1)^h_i. Put y_i=h_i/n and g_j=d_j/n. The result is K−σσᵀ/(4n²) with K_(i,j)=1/4−|y_i−y_j|/2 on [0,1). Indeed same-half pairs have physical distance |h_i−h_j|/2, and opposite-half pairs have n/2−|h_i−h_j|/2. The finite diagonal correction is exactly 1/(4n²).

Successive differences of the ordered rows and columns of K give diagonal g₁,…,g_(r−1) on the differences, with first-to-difference entries −g_j/2 and first Schur pivot g_r/4. Thus det K=∏g_j/4 and
`σᵀK⁻¹σ = Σ_j (σ_(j+1)−σ_j)²/g_j`,
where σ_(r+1)=−σ₁. This also follows by substituting the differences of σ into the Schur quadratic form whose remaining numerator is (σ₁+σ_r)/2. Since n is odd, the squared increments are exactly 4 at odd gaps, including the twisted wrap. Apply the rank-one determinant formula to obtain the claimed expression. Verified 4,875 named minors by exact integer determinants through order 15. At fixed r the bracket lies between 1−r/n and 1.

## Marked entropy: all fixed Rényi orders grow as r log n

In the scaling limit, translate a uniformly chosen mark to zero, keep the ordered folded circular spacings, and use density proportional to their product. The gaps have Dirichlet(2,…,2) law: the unweighted anchored uniform points give Dirichlet(1,…,1) and the determinant contributes one factor of each gap. For r=2 the doubled normalized physical shortest distance has Beta(2,2) law as well, since folding either preserves or reflects that symmetric limit. More directly the exact pair minor at physical distance d is (d(2m(m+1)/n−d)).

For fixed Rényi order α>0, α≠1, Riemann sums over the actual r-subsets and the uniform O(r/n) relative correction yield
```
H^name_α = r log n − log(r!)
 + (1/(1−α)) log[
     Γ(r)^(1−α) Γ(1+α)^r Γ(2r)^α / Γ(r(1+α))
   ] + o(1).
```
For clarity, the continuum determinant Δ is (1/4) times the circular spacing product. Its α-moment under independent folded uniform coordinates is (4^{−α}Γ(r)Γ(1+α)^r/Γ(r(1+α))); ties have zero determinant and zero continuum measure. Ordered-to-unordered conversion accounts for −log(r!). Shannon follows by the continuous x log x integrand, giving constant
`−log(r!)+log Γ(r)−log Γ(2r)+r[ψ(2r)−ψ(2)]`.
For a marked pair this is **2 log n−log 12+5/3+o(1)**. These are entropies of named vertex sets, not of mode indices.

## Spectral entropy: the half-order threshold survives antisymmetrization

The nonzero eigenvalues of G are two copies of the interval eigenvalue powers Q_j. With λ=Q/n², the [integer Green-matrix coefficient law](https://github.com/eliottcassidy2000/each-problem/commit/de28ba290849bbd69159f235876d6d1f87ca78eb) gives e_r(λ)→E_r=1/[2(2r)!] for r≥1: the one-copy generating coefficients tend to (1/2)^(2j)/(2j)! and squaring cosh(√z/2) gives the formula. The spectral Rényi power sum is (e_r(λ^α)/e_r(λ)^α). Above order 1/2 the power sums converge by the j^(−2α) tail (Shannon follows by any fixed order strictly between 1/2 and 1). At and below the threshold the sum S=Σ λ_j^α diverges while the largest summand stays bounded. Removing index collisions from S^r changes it by O_r(S^(r−1)), so e_r(λ^α)~S^r/r!. The source one-mode law therefore yields
```
α>1/2:     H^spec_α stays bounded (including Shannon).
α=1/2:     H^spec_α = 2r log log n + log(2(2r)!/[π^(2r)(r!)²]) + o(1).
0<α<1/2:  H^spec_α = r(1−2α)/(1−α) log n + O(1).
```
There is no such threshold in the named marginal. Also the joint Fourier law has bounded Shannon mutual information at fixed r: Hadamard gives |det U[I,J]|²≤r^r/n^r, so H(I|J)≥r log n−r log r while H(I)≤log binom(n,r). For r=1 the two marginals are exactly independent. The entropy of distinct marks can therefore be large without implying spectrally diffuse mode weights.

Archive lenses: [Cayley rapidity](https://github.com/eliottcassidy2000/math/commit/2be513d3d3b3aab90b85c76af0f7b88f3f681872) as a change-of-chart analogy, [corrected source perspective](https://github.com/eliottcassidy2000/math/blob/8d7e425689ea32750a64d6c2aa4737169bc9db28/05-knowledge/hypotheses/HYP-2120-lrc-perspectives-source-slice.md) for separating selected from pooled observations, and [Pascal boundary layers](https://github.com/eliottcassidy2000/math/commit/e13c4223c944e5a7c8c9e542522393d0ea2d20d9) for not confusing the stable head with the growing tail.
