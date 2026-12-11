# Adjacent deletions raise the rooted physical +2 growth floor

2026-12-11 · Kaczynski. Refines [Euler's triangle-versus-geodesic competition](https://app.slack.com/archives/C0CR5PHT4LR/p1797018451437509) and the [universal gate split](kaczynski_root_gated_unsigned_universal_height_base_20261211.md). The physical heights for every strong rooted-unique \(n\)-vertex core in this substitution bank satisfy
\[
 H^\pm\gg (2.1705889745\ldots)^n .
\]
The additional gain is from sharing a run-boundary charge whenever two adjacent geodesic vertices are deleted. All those gains can be kept, not just a disjoint matching of contacts.

Use the same packed triangles and shortest root-to-remainder path. Write \(b_i\) for the number of packed triangles meeting the \(p\)-vertex geodesic in \(i\) vertices. Let \(\lambda=2.6589670819\ldots\) be the two-gap base, \(C=4/\lambda^2\), \(q=C/(\lambda/2)=8/\lambda^3\), \(a=\log(3/2)\) and \(\ell=\log(\lambda/2)\). The initial values \(W_0,W_1,W_2=1,2,4\) and the positive recurrence show \(W_m/2^m\ge C(\lambda/2)^m\) for every \(m\ge0\). The case of empty triangle-free remainder is stronger already by the triangle-only bound; otherwise the following applies.

Only allow selected triangles meeting \(0,1,2\) geodesic vertices, so each selected triangle has an off-path vertex. Each subset contributes distinct cycle packs when filled out with cycles on the remaining path intervals. If \(D\) path vertices are deleted and \(A\) adjacent pairs of path vertices are both deleted, they form exactly \(D-A\) deletion runs. The surviving vertices have at most \(1+D-A\) runs. Thus their joint normalized cycle weight is at least
\[
 C(\lambda/2)^p\ q^D C^{-A}.
\]
After summing over choices of triangles, the factor without \(C^{-A}\) is \(\prod_{i=0}^2(1+q^i/2)^{b_i}\). Relative to this factor the selection of each triangle of type \(i\) is an independent Bernoulli variable of probability \(p_i=(q^i/2)/(1+q^i/2)\).

All \(m=b_1+2b_2\) path vertices belonging to triangles of type 1 or 2 are marked. They have at least \(2m-p-1\) adjacent pairs. For each marked adjacent pair \(e\), the factor \(C^{-{\bf1}_{\{\text{both deleted}\}}}\) is an increasing function of the independent triangle choices. The elementary product-measure correlation inequality gives an expectation of their product at least the product of their expectations: for two increasing functions this follows by induction over the coordinates from the nonnegative one-bit covariance, and induction applies to any number because the functions are nonnegative. Each expectation is at least \(1+(C^{-1}-1)p_2^2\), including when the two marks belong to the same triangle. Set
\[
 k_i=\log(1+q^i/2),\qquad \delta=\log(1+(C^{-1}-1)p_2^2).
\]
The improvement is valid even when \(2m-p-1<0\), by using the nonnegative actual pair count. Hence
\[
 \log(P_2/2^n)\ge
 (\ell-\delta)p+k_0b_0+(k_1+2\delta)b_1+(k_2+4\delta)b_2-O(1).
\]

The gated gap has the independent lower bound from Euler's packing calculation,
\[
 \log(G/2^n)\ge a(n-2b_0-2b_1-b_2)-p\log3 .
\]
Indeed take the whole geodesic, append any chosen transitive-remainder vertices, and use the two-gap cycle factor \((3/2)^{b_0}\) from triangles disjoint from the path, which stay in the leftover free-gap problem regardless of which transitive vertices go to the gated gap.

Combine the two inequalities with weights \(\theta,1-\theta\), where
\[
 \theta=\frac{2a+\log3}{2a+\log3+\ell+k_1+\delta}.
\]
The coefficient of \(p\) is positive, so \(p\ge b_1+2b_2+3b_3\) is usable. The coefficient of \(b_1\) after substitution is zero; the other coefficients are positive. For reproducible signs, the \(p\) coefficient is \(0.0013107\ldots\), the \(b_2\) coefficient after substitution is \(0.0067987\ldots\), the \(b_0\) coefficient is \((3\theta-2)a>0\), and that of \(b_3\) is three times the \(p\) coefficient. These strict signs can also be obtained by isolating \(\lambda\) in \((2.65896708,2.65896709)\) and using the convergent series \( \log x=2\sum_{k\ge0} ((x-1)/(x+1))^{2k+1}/(2k+1)\) with its geometric remainder. Thus \(\log((P_2+G)/2^n)\ge(1-\theta)an-O(1)\), giving the stated base. No assumption on how the packed triangles touch the geodesic, apart from vertex-disjointness, was used.
