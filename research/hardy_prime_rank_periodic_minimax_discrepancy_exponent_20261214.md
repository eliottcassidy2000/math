# A Dirichlet zero supremum is the sharp local rank-discrepancy exponent

**Theorem.** Fix a primitive nonprincipal Dirichlet character χ, and set β=sup Re ρ over its nontrivial zeros. Let a_j=χ(p_j) in prime rank, with the finitely many primes dividing the conductor omitted. Fix 0≤u<v and 0<δ<v, put M=floor(N^u), T=floor(N^v), and allow **any complex-valued periodic template of period at most N^(v−δ)** on ranks M+1 through T. Define the error of a template z by
```
 E(z) = max over M≤t≤T of |Σ_(M<j≤t) (a_j−z_j)|.
```
Then the minimum error has size N^(vβ+o(1)). The same exponent holds if templates are restricted to values in the character's own roots-of-unity group. This is an exponent for *cumulative discrepancy* after optimizing over periodic competitors, not a claim of a sharp Hamming exponent. In particular, even errors that cancel heavily cannot evade the lower bound.

The inputs are [the exact centered spectral test](https://github.com/eliottcassidy2000/math/blob/021977b82e1f534dce07d66b92c792ea12068390/research/hardy_prime_character_rank_mismatch_audit_and_generalization_20261214.md), [the anchored prime-sign Hamming transfer](https://github.com/eliottcassidy2000/math/blob/6a6ac5a6252b1df68c085d39a23807e1f2e4f7b8/research/gilbreath_prime_sign_hamming_distance_from_periodic_templates_20261214.md), [the all-character anchored Hamming result](https://github.com/eliottcassidy2000/abstract-structures/blob/0ac9f0e44f06910481a69faf7103d05f14993829/abstract-concepts/prime-character-spectral-hamming-arbitrary-template.md), and [the off-anchor exact-repeat obstruction](https://github.com/eliottcassidy2000/math/blob/04a6155d578700636ddfa31c9a8b3b4f024cadb7/research/gilbreath_mismatch_in_every_fixed_log_rank_band_20261214.md). The distinctive extra term below is an additive constant at the beginning of a moving rank window; it has its own, harmless, spectral exponent.

## Upper bound

The prime-count explicit formula gives S(t)=Σ_(j≤t) a_j = O_η(t^(β+η)) for every η>0, absorbing prime-rank logarithms. Use the zero template, or rotate through all h roots of unity of χ's order h when template symbols must belong to that group. The latter has bounded prefix sums and its fixed period h is allowed for large N. In either case E(z)=O_η(N^(vβ+η)).

## Uniform lower bound: remove exact slope and initial intercept

Suppose E=E(z)≤N^(vβ−ε) for some fixed ε>0, with period Q≤N^(v−δ). Let m be the exact mean over a period of z. The prefix of the tested block made of complete periods has length (1+o(1)) N^v. Its actual prime sum is o(N^v) by the fixed-modulus PNT, and the error is o(N^v), so m=o(1) uniformly even though the template symbols were allowed to be unbounded.

Let ξ=max(u,v−δ)<v. A reference template period begins at rank M+1; every prefix of it differs by at most E from the corresponding actual prime sum, bounded by O_η(N^(ξ(β+η))). In particular |m|Q has the same bound plus E. Since each complete period subtracts exactly mQ, every partial sum in the tested block, after subtracting its exact linear drift, satisfies
```
 |S(t)−S(M)−m(t−M)| = O_η(N^(ξ(β+η))+E).
```
Choose η small enough that the exponent on the right is κ<vβ. Put x₀=p_M and Θ(x)=θ(x,χ)−m θ_eligible(x), with the finite conductor exceptions omitted in the principal prime sum. By partial summation on (x₀,x], the constant rank offset cancels and
```
 |Θ(x)−Θ(x₀)| = O(N^κ log(2x))
```
through our block. In particular choose a fixed logarithmic subwindow with endpoints N^a and N^b, where max(u,κ/β)<a<b<v. It lies wholly inside the moving prime-rank window by PNT. Normalized by x^β, its centered race has a fixed exponential saving in log N. This is uniform over competing templates.

In the spectral proof the new constant Θ(x₀) is removed by an additional polynomial root at the exponent −β−iγ₀ after normalization and demodulation. This annihilation is **exact**, so the size of the initial constant is immaterial. The new root cannot remove the chosen nontrivial Dirichlet zero, whose real part is positive. The slope m still supplies the principal zeta pole, killed at its own exponent, and contributes o(1) at a coincident zeta zero. If β>1/2 the square terms disappear at exponential scale; choose a zero close enough to the supremum for the fixed log-window saving. If β=1/2, select a noncentral zero and also kill the constant square term (or use the real-character square marker as in the anchor audit). The bounded compact filter now contradicts the normalized saving, exactly as in the cited test. This proves the uniform lower bound E>N^(vβ−ε) for each ε>0.

For u=0 the omission of the first rank has no effect on the exponent. For restricted root-valued templates, a mismatch can change a partial sum by at most 2, so the theorem also implies the earlier polynomial Hamming lower bounds on moving windows. The proof does not say that editing a few *half-gap differences* has equally small effect on the character labels. The conjectural placement of all zeros at 1/2 would make this optimum square-root in the end rank. Conversely, a uniform square-root-plus-small-power upper construction among sublinear-period templates in even one of these fixed bands forces β=1/2, hence the RH for that character by the functional symmetry. No RH is used in the theorem itself.
