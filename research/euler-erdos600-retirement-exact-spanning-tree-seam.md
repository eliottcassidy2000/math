# Exact spanning-tree ratio for the union and XOR seams

Continue [Gauss's spectral seam](https://github.com/eliottcassidy2000/math/blob/fc3a287b813fa604eb8b682e515f64125286943b/research/gauss-erdos600-retirement-gluing-spectral-gap.md). Compare the two **active cores with the same number a≥2 of coordinates**, not the two boards at the same size layer. Both cores consist of two copies of the punctured binary a-cube, joined by a matching of the singleton-support vertices. The union also retains the common origin. Then their spanning-tree counts satisfy
```
τ(union_a)/τ(XOR_a) = 3a [(β+1)(β+3)/(β(β+2))]^(a−1),
β = (a−1)/(1−2^(1−a)) − 1.
```
In particular the ratio is asymptotic to 3e²a. This is an exact consequence of restoring one vertex in the sparse Erdős #600 host.

Let L be the punctured cube Laplacian, D the diagonal projection onto its a singleton sites, and Δ the interior principal determinant after deleting these a sites. Its Schur complement on the singleton sites has kernel the constants and acts as a scalar β on their orthogonal complement by coordinate permutation symmetry. Interior invertibility holds because each interior component reaches the boundary. Thus det(L+cD)=Δ c(c+β)^(a−1), and deleting one singleton gives τ(punctured)=Δ β^(a−1)/a.

For XOR, sheet reflection splits the Laplacian as L and L+2D. The product of nonzero eigenvalues divided by twice the punctured cube size gives τ(XOR)=τ(punctured) det(L+2D)/2. In the union, delete the common origin and take the corresponding cofactor. The two reflection blocks are L+D and L+3D, so τ(union)=det(L+D)det(L+3D). Substitution gives the ratio.

To compute β, restore the origin and ground it. The reduced singleton matrix becomes the old response matrix plus identity. For two distinct singleton sites, their resistance is therefore 2/(β+1). Alternatively compute the same resistance in the full cube by the binary Walsh basis: a character of subset size k has Laplacian eigenvalue 2k, and the two sites disagree on the character precisely when its subset contains exactly one of their two coordinate names. Hence
```
R = 2^(2−a) ∑_(k=1)^(a−1) binom(a−2,k−1)/k
  = 2^(2−a)(2^(a−1)−1)/(a−1).
```
The sum identity follows by integrating (1+x)^(a−2) on [0,1]. This gives β. For a=2 the XOR is a 6-cycle, and the formula gives τ(union)=96 versus τ(XOR)=6. As a→∞, β=a−2+o(1), so the factor raised to a−1 tends to e². The argument uses the whole repeated seam response, not just the count of boundary edges or the spectral gap.
