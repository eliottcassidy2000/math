# The rare-tie connected Hamilton cubic has compound-Poisson jumps

**Proved, for the marked squarefree cubic.** Let ternary edges independently tie with probability τ_n, otherwise orient fairly. If n²τ_n→λ in (0,∞), the connected cubic C_n of the factorial-corrected Hamilton logarithm satisfies
```
n² C_n  ⇒  Σ_(j=1)^K J_j,   K ~ Poisson(λ/2),
J = 4 − X² − 3Y² + 2√2 G,
```
with all normal variables X,Y,G standard independent, jumps i.i.d., and the Poisson count independent of its jump bank. Convergence is joint with the number of tied edges. Each jump has mean zero and variance 28. The limiting variance is 14λ and the law has an atom of mass exp(−λ/2) at zero. This answers the finite-intensity obstruction to Gaussianity for the connected cubic. It does **not** shrink the error in the [actual t=1 third-residual theorem](https://github.com/eliottcassidy2000/math/commit/e74c6ba37c32c91ff74c333b53326485c3676962) enough to assert the same physical limit.

## The one-tie footprint

Write I_e for the tie indicator. In the strict normalization take Z_e=(τ−I_e)/(1−τ) and U_ab an antisymmetric fair sign on non-ties divided by 1−τ, zero on ties. Then E Z=E U=E ZU=0, E Z²=τ/(1−τ), and E U²=1/(1−τ).

The connected cubic uses only three named supports: a three-edge path, a claw, and a triangle. In this order their coefficients, before dividing by n³, are
```
path:     2(ZZZ − U₁U₂Z₃ + U₁Z₂U₃ − Z₁U₂U₃), U read along the path;
claw:     4(ZZZ + Σ U_i U_j Z_k), U read outward;
triangle: 4(ZZZ − Σ U_i U_j Z_k), U read cyclically.
```
These follow by taking the connected squarefree logarithm: weight of all three edges minus the three two-plus-one partitions plus twice the singleton product. The path weight allows its two directions; the claw and triangle weight is zero. When a pair of selected edges itself forms a path, use its two orientations for that factor.

At scale n² the triangle terms have squared L² size O(nτ+nτ³), and the all-Z terms on four sites have squared L² size O(n²τ³), by orthogonality of distinct supports. Both vanish. In the tree terms linear in Z, the constant τ/(1−τ) part also vanishes: after grouping by the two U edges, an adjacent pair has O(n) possible third edges and a disjoint pair O(1). The unscaled sum therefore has squared L² norm at most O(n⁵); multiplying by O(τ/n) gives squared error O(n³τ²)=o(1). Only the tie indicators remain, with coefficient approaching −1.

Condition on k tied edges for fixed k. The edges are a uniformly random k-subset of pairs and are vertex-disjoint with probability 1−O_k(1/n). Let R denote the remaining n−2k vertices, and let a,b be endpoints of one tie. Define
```
X_a=n^(-1/2) Σ_(c∈R) U_ac,
Y_a=n^(-1) Σ_(c,d∈R,c≠d) U_ac U_cd
```
and similarly for b and the other endpoints. All terms in the response of a marked tie that use an extra tied endpoint can be dropped with O_k(n^(-1/2)) conditional L² error: there are O_k(n) such two-edge monomials per tie, with bounded multiplicity; they are either zero at another tied edge or centered and orthogonal for distinct supports. The n²-scaled response from this tie is
```
2 X_a X_b + 2 Y_a + 2 Y_b − 2(X_a²−1) − 2(X_b²−1) + o_P(1).
```
The four terms arise from a tie at the middle of a path, a tie at either end of a path, and claws centered at the two endpoints. For the middle path, U_ca=−U_ac, and the omitted coincident c=d products have O(n^(-1/2)) norm after dividing by n. For each claw use 2Σ_(c<d) U_ac U_ad=(Σ U_ac)²−Σ U_ac². The signs include the negative tie coefficient.

## Conditional Gaussian row bank

Given the tie locations, the endpoint-to-R rows are independent. Their normalized sums X have the ordinary independent standard normal limit. Conditional on all these rows, write
```
Y_a=n^(-1) Σ_(c<d in R) (U_ac−U_ad) U_cd.
```
The U_cd are independent, and each summand coefficient is O(1/n). For any fixed collection of endpoints the conditional covariance matrix tends in probability to the identity. Indeed for rows x,y the numerator before the variance of U_cd is
```
Σ_(c<d) (x_c−x_d)(y_c−y_d)
   = |R| Σ_c x_c y_c − (Σ_c x_c)(Σ_c y_c).
```
Divide by n². On the diagonal the first term tends to one and the second to zero; off-diagonal both tend to zero. Conditional characteristic functions by the bounded-summand central limit theorem give independent standard normals Y, asymptotically independent of the X bank. Thus each tie produces the same independent jump. Rotating the endpoint pair (X_a,X_b) to their sum and difference divided by √2 gives the displayed 4−X²−3Y², and the two independent Y terms combine to 2√2 G.

The binomial tie count tends to Poisson(λ/2). Conditioning on each fixed k and using its tightness completes the joint convergence. The jumps have continuous laws (there is an independent Gaussian summand), so only the zero-count class contributes to the atom. In particular a finite positive subsequential limit of n²τ excludes a Gaussian limit for n C_n/√τ. If n²τ→0 this standardized quantity tends to zero in probability: with probability tending to one there are no ties, and the same constant-background bound divided by n√τ tends to zero. This leaves the sufficiency of n²τ→∞ for the formal cubic as a separate question.

Archive lenses: the [Poisson rare optional mark](https://github.com/eliottcassidy2000/math/blob/5d13c56b9692bf31da7833ad5c4ccf953ae06fcf/research/a000568-jordan-maximal-length-edge-poisson-tail-and-rare-mark.md) separates a count from the extra mark it carries; the [silent-edit Poisson onset](https://github.com/eliottcassidy2000/math/blob/5d13c56b9692bf31da7833ad5c4ccf953ae06fcf/05-knowledge/results/euler_silent_tournament_odd_poisson_onset_20261212.md) motivates conditioning on disjoint rare pairs; the [sparse undirected wedge excitation](https://github.com/eliottcassidy2000/math/blob/5d13c56b9692bf31da7833ad5c4ccf953ae06fcf/research/undirected-hamilton-sparse-critical-wedge-first-excitation.md) separates a first correction from a complete predictor.

## The rare jumps are independent of the leading orientation wedge

One can keep the connection with the first residual in the same joint limit. Let K_n be the tie count, L_n=(2/n)Σ_e Z_e, and R_n=−(2/n²)Σ_w(ZZ+UU), with the two U factors read outward at the common wedge vertex. Then
```
(K_n, n L_n, sqrt(n) R_n, n² C_n)
 ⇒ (K, λ−2K, sqrt(2) G_*, Σ_(j=1)^K J_j)
```
where G_* is an additional standard normal, independent of K and the entire jump bank.

To prove independence, condition as above on finitely many, disjoint tied edges. The ZZ wedge has vanishing scaled variance by the centered-edge calculation (unconditionally, which suffices since the tie count is tight). Discard the UU wedges touching the tied endpoints: O_k(n²) supports with distinct centered two-edge monomials give squared error O_k(1/n) at the sqrt(n) scale. The rest is a quadratic polynomial B in internal signs U_cd on R. Its variance tends to 2: there are |R| binomial(|R|−1,2) wedges, with pairwise orthogonal products and squared coefficients 4/n³. For fixed endpoint rows, the Y banks in the jump proof are linear in the same internal fair signs with coefficients O(1/n).

Jointly replace internal signs by independent standard Gaussians (scaling out 1/(1−τ), which tends to one). In a fixed linear combination of B and the Y variables the slope in any one coordinate is an O(1/n) constant plus a linear combination of O(n) other independent centered entries with coefficients O(n^(-3/2)). Its third absolute moment is O(n^(-3)) by the fourth-moment bound for an independent linear sum. Taylor expanding a characteristic function through order two incurs total O(n² n^(-3)) error, uniformly in the endpoint rows; the first two terms match. The Gaussian quadratic B has off-diagonal matrix entries O(n^(-3/2)), at most O(n) per row, hence operator norm O(n^(-1/2)). Its trace is zero and its variance tends to two. The Gaussian quadratic/linear characteristic function therefore factors asymptotically: the determinant factor tends to the characteristic function of N(0,2), and the linear factor involves (I−2itB_matrix)^(-1), which differs from the identity by o(1) in operator norm. The conditional covariance of the linear bank tends to identity as above. This proves independence of the wedge both from the jump variables and from the limiting number of marks. Finally nL_n=2(τ_n binomial(n,2)−K_n)/(1−τ_n) exactly.

This additional result is for the named wedge and connected coefficient. The existing physical remainder has not been shown to vanish at this n² scale.
