# Three-dimensional root labels remove the harmonic loss, optimally

The [planar root-star theorem](https://github.com/eliottcassidy2000/math/blob/aaebe13e281e912a15033f059a763a9ce2fc622e/research/bsd-quaternion-root-star-harmonic-gap-sharp.md) gives a sharp logarithmic loss when root labels are planar and leaf labels use a common normal. **Without those restrictions the optimum rooted-triple volume gap is Θ(r/n²), with rational labels.** Here one Hermitian matrix must remain positive semidefinite for every orientation of the signs, as in that theorem. The result is for the finite BSD determinant model only.

## Construction: put root directions on a two-dimensional grid

Let m=n−1, L=ceil(sqrt(m)). Assign m leaves to distinct sites (u_i,w_i) of the L×L grid with coordinates in {0,…,L−1}/L, and set v_i=(1,u_i,w_i). Write c_ij=v_i×v_j, using the increasing order i<j. Give the edge from root to leaf i the imaginary quaternion vector a v_i with a=1/(8L). Give the unordered leaf edge i<j the vector
```
b_ij = c_ij / (64 L² |c_ij|²).
```
The sign matrix alone chooses the orientation. Each rooted triple's absolute signed product is exactly a²/(64L²), because its determinant pairs c_ij with b_ij. The resulting gap between the two r-volume readings is 4r times this product, uniform in the pair. All coordinates are rational.

For positive definiteness, the root star has operator norm at most a sqrt(3m)≤sqrt(3)/8. Around a fixed leaf there are at most 8j grid points at Chebyshev distance j/L; the first-coordinate normalization gives |c_ij|≥j/L. Its total absolute leaf-row sum is at most 8L(L−1)/(64 L²)<1/8. Hence even after arbitrary sign changes the perturbation of the identity has norm less than one. The grid trades a one-dimensional angular sum Σ1/j for a two-dimensional shell sum Σj/j.

## Universal upper bound for this measurement model

Write a_i for root-label norms, and b_ij for the leaf-label vectors in R³. Averaging over leaf-edge signs leaves a positive semidefinite star so Σa_i²≤1. For each axis e=i,j,k, fix a cut of the leaves and use real/quaternion test coordinates 1 on one shore and e on the other, zero at the root. All same-shore off-diagonal terms have zero real part. Choose crossing signs adversarially to make their real contributions negative. Then 2Σ_cross |(b_ij)_e|≤m. Averaging over a fair cut gives Σ_(i<j)|(b_ij)_e|≤m; adding the three axes gives Σ|b_ij|≤3m.

At least half the leaves have a_i²≤2/m. Among pairs of these leaves each absolute triple product is at most (2/m)|b_ij|. If all such products are at least δ, the Θ(m²) good pairs would thus consume Θ(m³δ) of the at most 3m total leaf weight. Hence δ=O(m^(-2)), including the finitely many small m by an enlarged constant. Multiply by 4r for the volume gap. This closes the asymptotic question for a single-root bank with arbitrary imaginary labels, while the fault-tolerant all-triangle bank remains a separate optimization.

The cancellation uses the original [three-imaginary-axis triangle read](https://github.com/eliottcassidy2000/math/blob/e1fac9ade13e7043cc7721cb405c88109df8477e/research/euler-bsd-quaternion-tournament-triangle-switching.md). The new ingredient is two-dimensional packing of root directions, together with a leaf label chosen to be the dual of each cross product. As before, this is not an arithmetic realization of common restriction maps or a BSD proof.
