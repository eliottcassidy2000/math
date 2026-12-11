# The full 3-adic Smith profiles of the thirteen Petersen planes

December 11, 2026. [Hadamard's thirteen-plane classification](hadamard_petersen_thirteen_comparison_planes_golay_20261211.md) gives the smallest determinant exponents. The entire five-entry defect profile is forced at every depth, including nonminimal comparisons; one can tell geometrically *which* directions can go deeper.

Use the six parameters \(a,b,c,d,e,f\), and put
\[
 U=c-d,\quad V=e-f,\quad
 \Delta=5a(e+f)-2b(2c+3d).
\]
Write \(p=v_3(U),\,q=v_3(V),\,r=v_3(\Delta)\) for these finite valuations. Work with nonsingular comparisons whose rank modulo 3 is six. Ignore their six unit Smith factors.

* If \(q=0\), the other five invariant factor exponents, as a multiset, are
  \[
  \{\,1+p,1+p,1+p,1+p,\ 1+r\,\}.
  \]
* If \(q>0\), the image is the unique plane with normal \((0,0,1)\) in Hadamard's coordinates, \(p=r=0\), and all five exponents are \(1+q\).

In particular, on each of the four Golay planes the entire tower has one permanently shallow digit and four digits of common arbitrary depth. **None of these Golay images admits a uniform five-direction lift beyond depth one.** The unique plane with all five arbitrarily deep is not Golay and already contains the extra-mark weight-one vector. For the four planes of minimum price six, the four cube directions can independently share a depth while the single constant-block direction takes its own depth.

## Proof

Use coordinate sums \(x_\Sigma,y_\Sigma\) on the two source orbits and \(t,z_\Sigma\) on the target. Their two-by-two map is
\[
 K=\begin{pmatrix}a&b\\4c+6d&5(e+f)\end{pmatrix},
 \qquad \det K=\Delta.
\]
The orthogonal decomposition over \(\mathbb Q_3\) into both sums and both zero-sum source spaces gives explicit inverse terms
\[
 x_0=\frac{R^{\mathsf T}z-(2/5)z_\Sigma\mathbf1}{3U},\qquad
 y_0=\frac{S^{\mathsf T}z-(1/2)z_\Sigma\mathbf1}{3V}.
\]
These follow directly from the three incidence Gram identities; the constants are added as \(x_\Sigma/5\) and \(y_\Sigma/6\). The formulas exhibit all possible denominators.

If \(q>0\), the two columns projected to the orthogonal three-space both lie in its two trivial coordinates. Rank six forces these projections to be independent and the cube differences to span the four-space, so \(\Delta,U\) are units (also directly from the projected-column formulas). Every entry of the inverse has denominator at most \(3^{1+q}\). The determinant exponent \(5+5q\) is the sum of exactly five positive exponents, so all five must attain that inverse bound.

Now \(q=0\), first with \(p=0\). Because the two projected columns are independent and their first vector is \((a,c,0)\), at least one of the first two entries of the first column of \(K\) is a unit. The Smith form of \(K\) is therefore \(1,3^r\) up to units. After multiplying the full inverse by 3, the zero-sum inverse terms are integral. The remaining constant contribution has cyclic image modulo the integral source lattice: it is the composite of an integral sum map, \(K^{-1}\) whose fractional image is cyclic, and the integral constant inclusion multiplied by 3 (since \(3/5,3/6\in\mathbb Z_3\)). For \(C_0=\operatorname{coker}M_0\), the group \(3C_0\) identifies with the fractional image of \(3M_0^{-1}\). It is cyclic of order \(3^r\) by rank six and the determinant valuation. This proves the claimed exponents for \(p=0\).

For arbitrary \(p\) replace \(U\) by a unit \(U_0\) while holding \(4c+6d\) fixed. This is possible over \(\mathbb Z_3\) since \(4c+6d=10d+4U\) and 10 is a unit. Keep the axial parameters unchanged and call the result \(M_0\). Then \(M=M_0D\), where \(D\) scales the cube zero-sum summand by \(U/U_0\) and is identity on the rest. Since \(M_0\bmod 3\) has rank at least \(\operatorname{rank}(M\bmod3)=6\) and never above six, it too has rank six. The short exact sequence
\[
 0\longrightarrow J\longrightarrow C\longrightarrow C_0\longrightarrow0,\qquad
 J=\mathbb Z_3^5{}_0/3^p\mathbb Z_3^5{}_0
\]
has \(J\subseteq 3C\), because the induced surjection of mod-3 quotients is between spaces of the same dimension five. Thus \(3C\) is an extension of \(\mathbb Z/3^r\) by \(J\). If \(v\) lifts a generator of the cyclic quotient, \(3^rv\) defines an \(A_5\)-invariant class in \(J/3^rJ\): the quotient action is trivial since \(A_5\) has no nontrivial homomorphism to the abelian automorphism group of a cyclic module. But \(J/3^rJ\) has no fixed vector: its successive 3-adic layers are the cube augmentation, whose fixed space is zero, as 5 is a unit. Therefore \(3^rv\in 3^rJ\), and subtracting a suitable element of \(J\) from \(v\) yields an abelian splitting. Consequently
\[
 3C \cong (\mathbb Z/3^p)^4\oplus \mathbb Z/3^r.
\]
No assertion of an equivariant direct splitting of \(C\) is needed. The elementary divisors now follow.

## Realizing the depths without changing the marked plane

For \(q=0\), the axis zero-sum contribution modulo 3 is the entire four-space. For example the six columns of \(S\) over \(k\) have difference space of rank four: the norm-frame rows give the same difference space under the affine change \(r_i=2S_i-\mathbf1\) up to common overall sign and indexing, with rank four in the [exact Golay replay](slack_seminar_punctured_golay_global_unimodular_comparison_20261211.md). Thus changing \(U\) with \(4c+6d\) fixed preserves rank six and the plane, for arbitrary \(p\ge0\). If \(\Delta\) vanishes modulo 3 on the given plane, one can independently prescribe its arbitrarily positive finite valuation by changing the appropriate coefficient in the second column of \(K\) using its unit first column, without changing \(V\) (2 is invertible). For the special plane \(q>0\), keep the two constant columns and \(U\) fixed and vary \(V\) at that depth. All these choices over \(\mathbb Z_3\) can be matched to sufficient finite precision by integral parameters.

This separates a perfect first-digit decoder (the Golay geometry) from balanced thickness in every direction (the unique axial plane). The actual incidence family does not realize both in one marked frame.
