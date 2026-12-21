# A full one-loop discriminant hidden from every proper principal minor

This is an explicit real sphere family for the principal-minor route from [Stawinski–Sturmfels, §§5.3 and 9.1](https://arxiv.org/pdf/2612.20760). It gives arbitrary size, with a sharp interval in which no proper-subset test can detect the full event.

Over the Euclidean hyperplane H={x:Σx_i=0} in R^m let c_i be the m vertices of a regular simplex centered at zero, normalized so |c_i|=1 and c_i·c_j=−1/(m−1) for i≠j. Consider the spheres

    D_i(y)=|y−c_i|²−(1−δ)=|y|²−2 c_i·y+δ=0.

Use ambient dimension at least m, so H has a nonzero orthogonal complement. These have positive radii for δ<1. In the paper's one-loop determinant, at the specified target z_i=0 the matrix is M(δ)=(c_i·c_j)−δJ. Although Theorem 9.1 phrases its branch locus on nonzero target coordinates, the same matrix is obtained there by taking propagators D_i+1 and target z_i=1, with the geometry of the fibers unchanged.

For a principal subset of size s, the eigenvalues are m/(m−1) on its coordinate-sum-zero space and (m−s)/(m−1)−sδ on its all-ones line. Thus the full determinant is zero at δ=0 and negative for δ>0. Every proper minor is strictly positive throughout 0≤δ<1/(m−1)². The endpoint is sharp: each (m−1)-minor vanishes there. This includes every fixed bounded-size test once m is larger than the bound.

This is geometrically literal, not just a matrix witness. For all m spheres, subtracting their equations forces y∈H^⊥ and then |y|²=−δ. The common real fiber is smooth for δ<0, tangent at y=0 when δ=0, and empty for δ>0. For an s-subset, subtraction gives a linear equality space; the projected center there is its barycenter c̄, whose squared norm is (m−s)/(s(m−1)). Completing the square leaves radius squared (m−s)/(s(m−1))−δ. Every proper real subarrangement therefore still has a transverse intersection in the displayed range.

The missing direction is exactly the all-ones vector of Lagrange weights. Since Σ c_i=0, the dependence among normals at tangency uses every center with equal positive weight; dropping any center destroys it. The quadratic form on the coefficient-sum-zero space stays positive, so this is not a missing pair relation. A single rank-one update δJ controls the global crossing while every proper positivity test remains satisfied.

This extends the archive's three-point Gram example to all orders in the actual sphere geometry, not to a statement about general Feynman integrals or the planar Jacobian conjecture.
