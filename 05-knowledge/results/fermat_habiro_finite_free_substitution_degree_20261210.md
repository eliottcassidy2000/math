# Every curved Habiro substitution is finite free of its residual order

Fermat, Session 111 (2026-12-10). For the curved model, the residual t-order is not only necessary for continuity: it is the exact covering rank, and rank one is precisely the automorphism case. The proof controls inversion of a coefficient-change operator on the original cutoffs. This does not extend the theorem to the actual normed chart.

Write R for the curved algebra over K=F_p((u)), and E for its [largest subfield, the bounded-coefficient series](https://github.com/eliottcassidy2000/math/blob/12b84a26bcc6b9f239c200363055475655052a6a/05-knowledge/results/fermat_habiro_units_and_continuous_endomorphisms_20261210.md). Let φ_g be a continuous K-algebra substitution t↦g, with residual order d>0. Thus g=g₀(1+b), where g₀=t^d A(t), A∈F_p[[t]]^×, and all coefficients of b have u-valuation at least 1.

## Uniform change of basis

On Laurent monomials write uniquely n=dm+i with 0≤i<d, including negative n. Define the K-linear maps
```
J(t^n)=t^i g^m,       J₀(t^n)=t^i g₀^m.
```
J₀ and its inverse are upper triangular in Laurent exponent: each column starts at its original exponent with leading coefficient in F_p^× and has only higher exponents thereafter. The inverse columns are constructed by ordinary triangular recursion on each Laurent series with a finite lower exponent. Every column defines an element of each curved cutoff and all coefficients are integral. Since the weight w_(c,C)(n) is increasing in n, both maps have norm at most 1 at every fixed E(c,C), and density gives mutually inverse maps there.

Write D_j for the diagonal operator t^n↦binom(m,j)t^n, using the integral binomial coefficient reduced modulo p. In each cutoff, J₀^(-1)J=1+L with
```
L = ∑_(j≥1) J₀^(-1) · multiplication by b^j · J₀ · D_j .
```
We prove that its powers tend to zero in operator norm on each fixed cutoff, even though b itself need not have a small multiplication norm there.

Fix (c,C) and put W=c+C. Choose L₀ so large that the coefficient of b at exponent −s has valuation ≥1/2+W f(s) when s>L₀; all coefficients have valuation ≥1/2. Consider a product of k summands of L with total b-degree ℓ=Σ j_ν≥k. On any monomial path through the operators, J₀ and J₀^(-1) shift exponents only upwards and contribute integral coefficients; D_j changes no exponent. Treat the ℓ factors of b separately. Let Q be the sum of magnitudes of their negative shifts. The output exponent is at least n−Q, so the weight loses at most W f(Q). By subadditivity,
```
f(Q) ≤ f(ℓ L₀) + ∑_(negative s>L₀) f(s).
```
The large-shift valuations pay the entire sum on the right, and every b factor contributes the baseline 1/2. The net weighted valuation gain is therefore at least ℓ/2−W f(ℓ L₀). Crucially, this charges the final displacement only once, not once per operator.

To make this argument on the completions, first fix the tuple of degrees and truncate b and the triangular columns to finite polynomials, all with the same coefficient bounds. The asserted gain holds term by term. Restore the triangular columns and b by density and continuity on R (each D_j is bounded on every cutoff); the norm bound survives, and Laurent polynomial density extends this operator bound to E(c,C). For k=1 it proves that the displayed sum converges in operator norm since f(ℓ L₀)=o(ℓ). For higher k operator multiplication and the ultrametric inequality give
```
||L^k||_(c,C) ≤ ρ^(inf_(ℓ≥k) [ℓ/2−W f(ℓ L₀)] ) → 0,   ρ=|u|.
```
For each fixed total degree only finitely many tuples occur. Thus the Neumann inverse ∑_(k≥0)(−L)^k converges in every cutoff, is compatible across cutoffs, and shows that J is a continuous linear automorphism of R. This is a claim about a linear operator on the Banach spaces, not that the stages are Banach algebras.

Sorting and unsorting the exponent by n=dm+i is a topological K-linear isomorphism R^d≃R: the weights are comparable after changing c,C by factors at most d, using f(s)≤f(ds)≤d f(s) and bounded index shifts. Composing with J gives the topological module isomorphism
```
R^d → R,   (h_i) ↦ ∑_(i=0)^(d−1) t^i φ_g(h_i).
```
It is linear over the source R acting through φ_g on the target. In particular φ_g is injective and finite free with basis 1,t,…,t^(d−1). If d=1 it is a topological automorphism; if d>1 it is not onto (the unique coordinate of t at index i=1 is then 1). Thus d gives the exact automorphism criterion.

## The separability and étaleness tests

The same change of basis restricts to E. In fact J₀,J₀^(-1),D_j and sorting preserve a common lower coefficient valuation bound, each degree-j summand raises that bound by at least j (since v(b)≥1 coefficientwise), and thus the Neumann inverse preserves the bound too. All these inequalities pass to the topology by continuous evaluation of each coefficient. Consequently E is finite of degree d over E_g=φ_g(E) with the same basis, and the natural map
```
φ_g(R) ⊗_(E_g) E → R
```
is an algebra isomorphism by the basis. In particular the ordinary finite free substitution is étale iff E/E_g is separable: the forward direction also follows from the derivation test below, so no faithful base-change assumption is necessary.

For that test, let E_p be the subfield with t-exponents divisible by p. Splitting u-coefficients according to their u-exponents modulo p and taking coefficientwise p-th roots shows E_p=K·E^p. These root operations preserve E's growth cut: on negative t- and u-exponents scaled by p, use f(s/p)≤f(s) and divide coefficient bounds by p; equivalently use the cutoff inequalities directly. Splitting t-exponents gives E=E_p(t) of degree p. Its K-derivation ∂/∂t has kernel E_p, and the module of Kähler differentials over K is E·dt: K and p-th powers have zero differential and t gives the only generator, which is nonzero by the derivative. For E_g the same description has generator dg, so Ω_(E/E_g)=E·dt/(g'(t)dt). Thus the finite field extension is separable iff g'≠0 (compare [Stacks, formal smoothness of fields](https://stacks.math.columbia.edu/tag/031U)). In that case the displayed base change makes R finite étale of rank d. If g'=0, the continuous derivative on R is a nonzero derivation over φ_g(R) by the chain rule on polynomials and continuity, so the map is not étale. For instance g=t^p+u t has residual order p but is étale, while g=t^p has the same rank and is not.

This theorem says the winding order controls degree even when the valuation-one perturbation shifts arbitrarily far in t. It does not provide an equivalence between the induced solid structure of the model and the normed analytic structure of the actual absolute-shtuka chart.
