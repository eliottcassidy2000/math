# The prism wins by a uniform amount over K3,3

The [label-tree bound](https://github.com/eliottcassidy2000/math/blob/c2478b9c073c8e0d1b82a278c3f262e7323e04e6/research/gilbreath-thin-shore-five-six-label-prism-cube-sharp-torsion.md) closes the global five-label constant. We strengthen it to a strict exclusion: the K3,3 core has absolute determinant at most **(1−1/3888)(3/256) S⁴** at total route weight S. Thus this first nonplanar core cannot even tie the planar leading constant. Finite mask result only.

Normalize S=1. If two pure roots use the same unordered pair, the [duplicate-pair lemma](https://github.com/eliottcassidy2000/math/blob/73d0f74291a78bfc9d0775f7571d918b55a5fa10/research/hadamard-gilbreath-k33-repeated-label-elimination.md) bounds the support polynomial by (4/3+8/(3sqrt(3)))/256, smaller than the claimed bound. Pure roots suffice by separate linearity, so it remains to consider nine distinct label edges. They make the triangular bipyramid. Its optimum weights are a=1/12 on the three equatorial edges and b=1/8 on the six others, with optimal tree polynomial P=3/256.

If every weight is at least 1/24, some label tree omits the physical cotree test: [Euler's common-basis replay](https://github.com/eliottcassidy2000/math/blob/1c71c6b09f1d4efb28543dfe63f54fdac2ab6b3b/research/euler-gilbreath-k33-injective-common-minors.md) shows at most 63 of the 75 label trees pass. Dropping even one monomial costs at least (1/24)^4=P/3888.

Otherwise a weight differs from its optimum by at least 1/24. Let L and L* be the full label Laplacians and restrict to the space perpendicular to the constant vector. The Frobenius norm of L−L* is at least sqrt(2)/24, from two off-diagonal entries (the restrictions preserve this norm). Let A=(L*)^(−1/2)L(L*)^(−1/2) on that space. Its trace is exactly 4: the optimum is interior, so every edge-weight derivative of log det on the unit simplex is the same, and homogeneity gives the common value 4. Also λ_max(L*)=5/8 by the explicit bipyramid eigenvalues, so ||A−I||_F≥sqrt(2)/15. If L is singular the bound is automatic; otherwise the eigenvalues of A lie in (0,4]. Taylor's inequality log t≤t−1−(t−1)²/32 on this interval and trace(A)=4 give
```
det(A) ≤ exp(−1/3600) < 1−1/3888.
```
This bounds the entire label-tree polynomial by the desired smaller value. The two cases combine a common-minor defect in the near-optimal region with a purely weighted deficit away from it. In particular a sequence approaching the global leading constant cannot use K3,3 as its rank-four reduced core.
