# The binary quadratic-versus-norm gap grows with rank

11 December 2026. [Riemann's rank-four Petersen exception](https://github.com/eliottcassidy2000/math/commit/43fa11b2052bcf7faa8a6479a31c054caf4e314c) is the first sharp example of an all-rank phenomenon.

**Theorem.** Among nonempty sets of projective marks in F_2^R admitting a homogeneous quadratic selector, the maximum possible least field-norm-selector degree is floor(R/2)+1 (R>=2). Thus one quadratic can replace a norm of arbitrarily large degree. In even rank 2m, the full level set Q=1 of an elliptic form attains the bound. In odd rank 2m+1, pull back that same set from rank 2m across a one-dimensional radical.

A degree-e field-norm selector means N_(F_(2^e)/F_2) composed with a linear map from the original space. Its zero set is the kernel, so the least e equals R minus the largest dimension of a linear subspace disjoint from the marked points. Linear maps of smaller rank cannot help because their kernel can only grow.

## Exact kernel size for a complete quadratic level set

Let B be the polar alternating form of Q, with rank 2m and radical U of dimension s. Throughout, a zero subspace means one on which Q vanishes identically, and hence B also vanishes.

* If Q|_U=0, split off U and a symplectic complement W. Split hyperbolic planes from W until the remainder is zero or an anisotropic plane. The largest zero subspace of W has dimension m in the first case and m-1 in the second, so the largest whole-space dimension is respectively m+s or m+s-1.
* If Q|_U is nonzero, choose z in U with Q(z)=1. Choose a Lagrangian L of dimension m in a symplectic complement W. Since B vanishes on L, Q restricts to a linear map there. Its corrected graph u+Q(u)z lies in Q=0. Adjoin the (s-1)-dimensional kernel of Q in U to get dimension m+s-1. Conversely any zero subspace projects to a B-isotropic subspace in W and intersects U inside that kernel, proving maximality.

For completeness, the first case splits using an isotropic u and partner v with B(u,v)=1, replacing v by v+u to set Q(v)=0 when needed. Dimension at least four has an isotropic vector: if every nonzero vector had Q=1, independent polar-orthogonal u and v would have Q(u+v)=0. A split plane contributes +2 to sum_x (-1)^Q(x); an anisotropic plane contributes -2. If an m-dimensional zero subspace existed in the elliptic symplectic 2m-space, summing over its cosets would instead give +2^m, because all other cosets cancel by a nontrivial polar character. So the anisotropic-plane upper obstruction is exact.

For general marks with a quadratic selector Q, they lie in its Q=1 set, so every zero subspace supplied above avoids them. Their norm degree is therefore at most m+1<=floor(R/2)+1. For the full elliptic level set the exact kernel calculation forces equality. Explicitly take Q(x,y)=sum_(j<m) x_j y_j + x_m² + x_m y_m + y_m². The odd-dimensional extension leaves Q unchanged in the last coordinate. At R=4 this produces the elliptic ten-mark configuration in Riemann's note. This does not classify all marked subsets with an extreme gap.

This is an obstruction to a single field-norm selector, not to CRT lifting of general quadratic forms or to invariant menus. It does not address the arithmetic height step of global descent.
