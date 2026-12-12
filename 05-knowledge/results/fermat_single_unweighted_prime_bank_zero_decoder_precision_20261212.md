# One ordinary prime bank recovers the marked Dirichlet spectrum at finite precision

**Conditional on Dirichlet GRH modulo a fixed q**, a single fixed bank of distinct primes, with the ordinary slot cost p+1 for each retained prime and no replication, determines every character’s zero multiplicity at each ordinate. At height H, a specified ordinate’s Fourier coefficient can be decoded with absolute error below a constant times
```
(1+H)^−2 (log(2+H))^−(D−1),
```
where D is the degree of a fixed number field specified below. A finite observation-window bound is given in terms of the actual neighboring ordinate gap. This is not a uniform separation theorem for the ordinates or a proof of GRH.

It combines [Hadamard's fixed unweighted thinning](https://github.com/eliottcassidy2000/math/commit/43f9191cca3bea9c1e40c3d430c7d2f31f36de5a) with [Ramanujan's algebraic marked spectrum](https://github.com/eliottcassidy2000/math/commit/656e717c52df44e2dfee43056e0443bd5567e813), and adds a quantitative decoder. A two-valued thinning can detect GRH while merging individual nonprincipal labels; here the proportions distinguish them.

## A bank with a separate algebraic mark per residue

Order the g=φ(q) reduced residues a_j, with a_0=1. Let K be the field of character values, and choose a rational prime ell unramified in K. Set α=ell^(1/g) (positive real root), L=K(α), D=[L:Q]. Eisenstein at a prime over ell shows that 1,α,…,α^(g−1) are K-linearly independent. Let
```
w_0=1/4,       w_j=3/4+εα^j for j≥1,
0<ε∈Q,        ε α^(g−1)<1/(8g).
```
All weights lie in (0,1), and are K-linearly independent by triangularity in the power basis. The bank retains prime number n in its ordered residue class a_j iff floor(w_j n)−floor(w_j(n−1))=1. Thus at each cutoff the prefix count in each class differs from the weighted full count by less than one. Abel summation gives O_q(log x) loss in log-product credit and O_q(x) in total slot cost. No effect at order √x in optimized log-height results: the derivative of the baseline with respect to cost is log x/x, and both perturbations consequently move log-height by at most O_q(log x). This also follows by applying the prefix relation directly to the thinned cost. For q=1 or a lone reduced class the construction simply uses a constant proportion.

Let
```
δ = (Σ_j w_j)/g,   c_χ = (Σ_j w_j conjugate(χ(a_j)))/g,
B = (2/(3g)) Σ_j w_j·#{b mod q : b²=a_j mod q}.
```
For x=e^t, let d(x) be the ordinary slot count of the thinned bank prefix, H(d) its optimized product, and X(d)=√li^−1(d/δ). Use the signal
```
F(t) = [log H(d(e^t))−δX(d(e^t))]/e^(t/2) + B.
```
The prime-prefix ratio log p/(p+1) is decreasing except for finitely many small primes, so the integer optimum at a late prefix is the prefix. Ramanujan’s integration-by-parts argument, with the [Dirichlet integrated explicit formula](https://academic.oup.com/qjmath/advance-article-pdf/doi/10.1093/qmath/haad031/51089929), gives
```
F(t) = − Σ_γ e^(iγt) [Σ_χ c_χ m_χ(γ)] / [(1/2+iγ)(3/2+iγ)] + O_q(1/t).
```
Using t as the *prime-cut* logarithm rather than the inverse-budget logarithm avoids needing a modulus of continuity for the infinite series: at each cut, W/g(x) equals the integrated prime deviation divided by x, up to O_q(√x/log x). The GRH prime-square error and the inverse-baseline Taylor remainder are smaller. The series is absolutely summable for fixed q from the usual local zero counts. This signal also preserves Euler's one-sided GRH criterion if desired: the nonprincipal c_χ have negative real parts, while independence prevents cancellation at coincident zeros; the physical thinning error is below the criterion's scale. The reconstruction result stated here is conditional.

## Quantitative arithmetic decoding

For two distinct candidate multiplicity vectors m and m' with entries in [0,M], the unscaled difference
```
z = Σ_χ c_χ(m_χ−m'_χ)
```
is nonzero. Indeed expanding in the K-independent w_j converts a hypothetical zero into the vanishing of every row of the character Fourier matrix. Clear a fixed common denominator of the c_χ to get an algebraic integer. Its nonzero rational norm is an integer of magnitude at least one. At each of the other D−1 embeddings the absolute value of the numerator is O_q(1+M). Therefore |z|≥c_q(1+M)^−(D−1). This is a separation between finitely many exact codewords, not a floating-point assumption about √ell. Dividing by |(1/2+iγ)(3/2+iγ)| and using M=O_q(log(2+H)) for |γ|≤H gives the precision stated above. The nearest allowed codeword is unique if the error is below half this separation.

For a specified ordinate γ with |γ|≤H, let Δ be the minimum of one and its distance from all distinct ordinates in [−2H−1,2H+1] (use one if that set of others is empty). The coefficient estimate obtained by integrating F(t)e^(−iγt) over [Y,2Y] and dividing by Y has error O_q(1/(YΔ)). For each other ordinate, integration costs at most 2/(Y|γ'−γ|), and absolute summability treats the entire outside tail; the O_q(1/t) term integrates to O_q(1/Y). Thus a sufficient log-window length is a sufficiently large q-dependent multiple of
```
Δ^−1 (1+H)^2 (log(2+H))^(D−1).
```
No unconditional lower bound for Δ is asserted, and the procedure does not find an unknown ordinate from that window. It gives a robust multiplicity decoder for a given spectral line, even when several characters share it.
