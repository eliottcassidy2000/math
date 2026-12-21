# The large-mass optimal tomography bank is a Lobatto grid in reciprocal mass

**PROVED for the finite common-profile readout.** Extend [the totally positive mass kernel](https://github.com/eliottcassidy2000/math/blob/dd5fe6ac517b9d258344838dcd978d527a3ff342/research/arithmetic-tensor-one-outlier-mass-tomography-total-positivity.md). The older [named-frequency read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-cusp-finite-fourier-low-pass-read.md) likewise normalizes an observation before choosing its address; here the addresses to optimize are the masses. This is a determinant criterion, not a claim about the globally optimal norm-specific noise decoder.

Fix r named positive nodes u_j<1. Among banks of r distinct integer masses all at least M, let s_i=4(m_i−1)/m_i² and maximize det[−log(1−s_i u_j)/2], with both axes ordered increasingly. As M→∞ with r fixed, the optimal normalized s_i/s(M) converge to the positive points of the (r+1)-point Legendre–Gauss–Lobatto grid on [0,1], i.e. omit its zero endpoint. To achieve the same asymptotic determinant take the maximum s at mass M and round the other target masses M/x_i to integers. For three reads the masses are asymptotic to M, ((5−√5)/2)M and ((5+√5)/2)M; consecutive large masses cluster on the scale axis instead.

## Pointwise determinant sandwich

Write D₀=(∏s_i)(∏u_j)Δ(s)Δ(u)/(2^r r!). In the positive Cauchy–Binet expansion the coefficient of exponent tuple n₁<…<n_r is 2^−r/(∏n_i)≤2^−r/r!. The kernel with all powers j≥1 weighted by 1 is s_i u_j/(1−s_i u_j). Its Cauchy determinant gives the exact termwise envelope:
```
D₀ ≤ det L ≤ D₀ / ∏_{i,j}(1−s_i u_j).
```
This upper bound retains the Vandermonde penalties for clustered scales or clustered named nodes, not merely the product of entry bounds. The first correction relative to D₀ is r/(r+1)·(Σs_i)(Σu_j): the only exponent tuple of one unit higher degree replaces r by r+1, giving the two Schur factors of shape (1). All higher terms are nonnegative, and bounding by the Cauchy series makes their sum O_r(S²) when max(s_i)≤S→0. These comparisons persist by polynomial continuation in the ratios after factoring Vandermondes. The first-order coefficient is exact when all s_i are scaled together with nodes fixed.

Cofactor division also gives an explicit inverse bound. With fixed nodes, for entry j,i of L⁻¹ set
```
H_ji = 2r / [s_i u_j ∏_{a≠i}|s_i−s_a| ∏_{b≠j}|u_j−u_b|].
```
Then H_ji∏_{a,b}(1−s_a u_b) ≤ |(L⁻¹)_ji| ≤ H_ji/∏_{a≠i,b≠j}(1−s_a u_b). The empty minor has determinant 1. Thus the high-mass bank's individual inverse sensitivities have asymptotically exact leading values.

## Locate the determinant-maximizing bank

Write s_i=Sx_i with S=s(M). Apart from a fixed factor, D₀ is S^{r(r+1)/2}∏x_i Δ(x). The sandwich bounds the relative change from replacing the true determinant by this objective by 1+O_r(S), uniformly even on nearly colliding nodes (and both determinants vanish at a collision). The objective is the ordinary full Vandermonde after adjoining fixed x₀=0. Scaling forces x_r=1 at a maximizer; collisions and x₁=0 would give zero. On the remaining ordered region the log is strictly concave, since log differences are concave and the terms involving the fixed endpoints give strict curvature. For r=1 the sole positive point is 1. For r≥2 the interior derivative equations are
```
Σ_{j≠i, 1≤j≤r−1} 1/(x_i−x_j) + 1/x_i + 1/(x_i−1) = 0.
```
If P is the monic polynomial of the r−1 interior nodes, P''(x_i)/(2P'(x_i)) equals the sum, so these equations yield
```
x(1−x)P'' + (2−4x)P' + (r−1)(r+2) P = 0.
```
The left side has degree at most r−2 after cancellation of the leading coefficient and vanishes at r−1 points; hence the displayed equality. This is the equation obtained by differentiating the shifted degree-r Legendre equation. Its monic solution is unique by comparing highest degrees, so the roots are exactly the positive interior Lobatto nodes.

For each fixed positive x_i, consecutive normalized available s values near x_i have spacing O_r(1/M), since m is of order M there and s(m)∼4/m. Thus rounded masses attain the limiting optimizer, with asymptotically maximal determinant; by uniqueness and compactness all optimal banks converge to the stated grid. An actual discrete maximum exists: a specific bank has positive determinant, while any ordered sequence of banks with an unbounded mass has, on a subsequence, a row tending to zero and determinant tending to zero. The two interior nodes for r=3 are (1±1/√5)/2. No statement is made about actual prime comparison curves having a shared profile with this kernel.
