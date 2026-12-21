# Sphere Euler counts: an exact parity staircase and a hidden last-cell jump

For a generic arrangement of m complex affine spheres with common nondegenerate quadratic part in C^d, let X be the complement. Then

    |χ(X)| = Σ_(j=1..min(d,m)) binom(m,j) + binom(m−1,d),

where the final binomial is zero if d>m−1. Thus the generic d=2 row is m²−m+1, and stability at 2^m−1 begins exactly when d≥m−1. This reconstructs the sphere row of [Stawinski–Sturmfels, Table 2](https://arxiv.org/pdf/2612.20760) at the level of Euler characteristics. Identification with ML degree requires their separate geometric hypotheses, and is not claimed for nongeneric arrangements.

For 1≤j≤d, a generic j-fold intersection is a smooth affine quadric of complex dimension d−j, because subtracting j−1 equations gives an affine plane on which the common quadratic part stays nondegenerate. For j>d there is no intersection. A smooth affine quadric of complex dimension b has Euler characteristic 1+(-1)^b (it retracts to its real sphere: in sum z_i²=1, write z=x+iy, x·y=0 and |x|²=1+|y|², and shrink the tangent vector y). Thus for d<m,
χ(X)=Σ_(j=0..d)(−1)^j binom(m,j)+(−1)^d Σ_(j=1..d) binom(m,j).
The alternating truncated sum is (−1)^d binom(m−1,d). For d≥m use the whole binomial sum instead. The Pascal staircase term therefore comes from the nonoscillating part of the quadric count, and the last diagonal term from the parity cancellation. The Delannoy formula for independent generic quadrics comes from a different intersection geometry; replacing it by the same staircase would lose the shared quadratic-part assumption.

Now use the [unit simplex of real centers](https://github.com/eliottcassidy2000/math/blob/2b7be63af07978bd6dc3756667bd7801d3195827/research/euler-feynman-sphere-all-proper-minors-pass.md) with the parameter δ, in ambient dimension d≥m. At δ=0 all proper complex intersections remain smooth with their prior Euler characteristics. The full intersection at δ≠0 is a smooth quadric of dimension b=d−m; at δ=0 it is the affine cone and is contractible by radial scaling. Hence the change in the complement is

    χ(X at δ=0)−χ(X at generic δ) = (−1)^(d+1).

Equivalently the signed Euler characteristic drops by exactly one. Every proper subarrangement gives no Euler jump: the entire drop lies in the full subset of the Boolean incidence lattice. For δ>0 close to zero the **real** intersection disappears, while the **complex** Euler characteristic returns to the generic value. This keeps real feasibility and complex boundary behavior separate.

The resulting reusable dictionary is exact: dimension truncates the subset staircase; the common quadratic geometry supplies the alternating parity weight; and a full-support dependence can change the signed Euler characteristic by one without changing any proper subset entry.
