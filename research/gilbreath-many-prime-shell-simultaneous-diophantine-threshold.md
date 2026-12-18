# Sharp simultaneous-approximation criterion for many-prime drift shells

The [two-prime continued-fraction threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/fe31bc7eebc96a3fa2eef3dd78288aa1ffaeac0c28/abstract-concepts/gilbreath-two-prime-shell-exact-rotation-threshold.md) has an all-fixed-support analogue. With three or more primes the relevant obstruction can be a **common rational mesh for all the log ratios**, rather than the approximation type of any one pair.

Fix positive log weights a_1,…,a_n,b from n+1 distinct primes, put α_i=a_i/b, and fix τ>0. Write ||qα||_∞ for the largest coordinate distance from an integer. The following are equivalent:

1. There is c>0 such that ||qα||_∞≥c q^(−τ) for all positive integers q.
2. Every shell T−h<Σ_i a_i e_i+b e_(n+1)≤T with T→∞, 0<h≤1 and h T^(1/τ)→∞ has the expected count
```
(1+o(1)) h T^n/(n! b product_i a_i)
```
for nonnegative integral exponents.

Moreover, under 1 the same scale gives the uniform log-depth and simplex-share joint law, even with a growing common named exponent modulus m whenever (h/m)(T/m)^(1/τ)→∞. No assertion is made that a given prime support satisfies the critical simultaneous exponent τ=1/n.

## Sufficiency from the very same mesh, in the dual lattice

Normalize b to one, so physical log height is y=α·u+v. The lattice of (u,y) for (u,v) in Z^n×Z has determinant one. Scale it by taking horizontal coordinates u/R and vertical coordinate R^(1/τ)y, with R≥1. The dual vectors in this scaled lattice are
```
(R(z−qα), R^(−1/τ)q),     z∈Z^n, q∈Z.
```
For q=0 a nonzero dual vector has norm at least R. Otherwise if |q|≥R^(1/τ) its vertical coordinate has modulus at least one. If |q|<R^(1/τ), the horizontal sup norm is at least R c |q|^(−τ)≥c. Thus the scaled dual has shortest nonzero vector bounded away from zero. [Banaszczyk's Euclidean transference inequality](https://gdz.p.sub.uni-goettingen.de/download/pdf/PPN235181684_0296/LOG_0038.pdf#page=8) gives a bounded covering radius for the scaled primal lattice (no unimodularity is required). Its Voronoi cells pull back to cells of volume one, horizontal reach O(R), and vertical reach O(R^(−1/τ)).

The actual shell region in unscaled coordinates is
```
u_i≥0,  α·u≤y,  T−h<y≤T.
```
Tiling by those cells bounds the difference between the integer count and volume by the volume of a boundary neighborhood of the indicated reaches. A horizontal face has a width-O(R) strip of cross-sectional volume O(R T^(n−1)); the two vertical endpoints cost O(T^n R^(−1/τ)). The moving face α·u=y is included in the first estimate, since moving its y-coordinate by O(R^(−1/τ)) shifts it less than the horizontal error. Thus, when the relative reaches are small,
```
absolute error ≪ h R T^(n−1) + T^n R^(−1/τ).
```
Take H=hT^(1/τ) and R=T H^(−τ/(1+τ)); both relative errors are O(H^(−τ/(1+τ))). The region's exact volume is its integrated simplex cross-section, yielding the expected leading coefficient, with b restored. The same strips work if an exponent-share orthant is imposed, or a fixed fraction of the shell width is selected. Their relative volumes are the ordinary simplex and uniform-depth probabilities.

For a specified residue vector modulo m, substitute e_i=m f_i+r_i, with 0≤r_i<m. The common scaling replaces T,h by (T−Σ a_i r_i−b r_(n+1))/m,h/m. The stated condition forces m=o(T) and gives a uniform relative error across all residue choices. The substitution for strictly positive exponents is just a fixed unit shift before this calculation. Each class has its expected 1/m^(n+1) fraction, so the discrete register is uniform also in total variation.

## If simultaneous approximation is too strong, there are empty shells

If 1 fails there are integers q→∞ with η=||qα||_∞>0 and q^τ η→0. Choose z nearest to qα. In the normalized units take T of size κ/η, with a fixed sufficiently small κ>0, and vary T by at most one to center a log shell of width h=1/(4q) between consecutive points of the q-mesh on the unit circle. Every candidate u in the shell has Σu_i≤T/min α_i, so α·u lies within η Σu_i/q≤1/(8q) of z·u/q. Nothing can land in the chosen mesh gap, even after adding the integer v. Yet h T^(1/τ) grows without bound. This disproves 2, including its unmarked count.

For n=1 the criterion is equivalent to the consecutive-denominator growth condition in the rotation proof. At τ=1/n it characterizes the entire above-mean-spacing regime hT^n→∞. Neither the criterion nor the lattice cells prove a Diophantine exponent for a specific prime support, and these counts concern wheel phases, not actual prime runs.

## A finite dual test, including unequal marked moduli

The same proof works without assuming one asymptotic approximation exponent. In normalized units, choose horizontal reach parameter R and vertical scale Q. If the finite list 1≤q<Q satisfies R ||qα||_∞≥c, then every nonzero dual vector has norm at least min(1,c) (the q=0 vectors are handled by R≥1). The relative shell error is O_c(R/T+1/(Qh)) whenever both ratios are small. This provides a finite sufficient certificate even if one good pairwise denominator is unavailable.

There is a more general named version. Keep original log weights and impose e_i≡r_i mod m_i for each coordinate, taking i=0 for the last weight b. Fix horizontal scales R_i≥m_i for i≥1 and a vertical scale Q. The dual vectors after scaling horizontal coordinates by 1/R_i and the original height by Q have entries
```
(R_i/m_i) (z_i−q m_i a_i/(b m_0))  (i≥1),      q/(b m_0 Q).
```
Thus a uniform lower bound c for the maximum of the horizontal coordinate distances, weighted by R_i/m_i, only needs to be checked for integers 1≤q<b m_0 Q. Higher q are handled by the last coordinate. For any named residue class the lattice is translated, which does not affect these dual bounds. The expected count is volume divided by b product_i m_i (in coordinates e_1,…,e_n,height), so the relative error is O_c(max_i R_i/T+1/(Qh)) at small reaches. The simplex strip estimate uses the sum of the weighted reaches; the fixed dimension and log weights absorb that sum in the constant. This is a finite sufficient test, not an all-moduli asymptotic converse.

[The parallel Fourier proof](https://github.com/eliottcassidy2000/math/blob/3745a18dd257513a1822355acbc7bf17470d64a1/research/gilbreath-sharp-simultaneous-shell-register-exponent.md) gives the same exact threshold. Here the additional outputs are a relative-error rate at a given diverging scale and a finite anisotropic test using the dual shortest-vector bound.
