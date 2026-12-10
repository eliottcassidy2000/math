# Pinned planar lifts: absolute Cartier plus one radial overlap obstruction

December 10, 2026. Combine the [mixed-characteristic radial Smith ladder](planar_mixed_characteristic_radial_smith_ladder_20261210.md) with [Gauss's extra potential register](https://github.com/eliottcassidy2000/math/commit/57e2d5555704dc5d4f0dc41a766ee03b12f6368a). Let the base be an unramified \(p\)-adic DVR with residue field \(K\), and take \(s\) primitive directions with distinct reductions. Work in one homogeneous coefficient degree \(n\ge2s-2\), \(N=n+1\). Let a specified closed form \(\bar\alpha\) modulo \(p\) vanish on those branches in both coefficients. Ask for a lift through depth \(k\) with the same zero branch profiles. This is the mixed-coordinate register of a formal pinned planar map; it is not a polynomial Jacobian claim.

## Exact test for an arbitrary pinned form

First test absolute liftability. In each weight \((i,j)\) with \(i+j=N\) and both positive, its coefficient pair must reduce to a multiple of the primitive weight pair whenever \(v_p(\gcd(i,j))<k\); pure terms have no restriction. If this passes, choose any closed absolute lift \(\alpha_0\) over \(R_k\), and contract radially to \(R_0=xA_0+YB_0\). Its branch values are divisible by \(p\). Define
\[
 \eta_k=(R_0(v_i)/p)_i\in R_{k-1}^{s}.
\]
Then the pinned lift exists **if and only if** \(\eta_k\in E_{k-1}\), the exact radial Smith image for the same degree and directions at modulus \(p^{k-1}\). The class modulo \(E_{k-1}\) does not depend on the choice of \(\alpha_0\).

Indeed all other closed lifts differ by \(p\beta\), with \(\beta\) closed modulo \(p^{k-1}\). This proves necessity and independence. If the radial class vanishes, use a closed \(\beta\) to cancel the radial difference. The remaining coefficient errors divided by \(p\) annihilate the branch directions and are uniquely proportional to \(dh\) there, with \(h\) the product of the marked line equations. Add \(p\,d(hQ)\), using high-order interpolation at depth \(k-1\) to fix them. The correction is still zero mod \(p\), so it preserves the pinned map. The same reasoning works with nonzero specified lifted profiles: subtract their radial values before dividing by \(p\).

## Exact sector: one potential test decides all higher digits

Suppose \(\bar\alpha=d\bar F\) is exact, with \(\bar F\) homogeneous of degree \(N\). Any coefficient lift \(F\) gives the closed absolute lift \(dF\), whose radial form is \(NF\). Write \(v=v_p(N)\). If \(v=0\), all depths pass by the test above since the radial image is full. If \(v\ge1\), every depth \(k\le v\) passes automatically. At **every** \(k\ge v+1\) the criterion is the same:
\[
 (\bar F(\bar v_i))_i\in
 \{\text{values of degree }N/p\text{ forms on }(\bar v_{i,1}^p,\bar v_{i,2}^p)\}.
\]
To prove this, the radial target divided by \(p\) is \(p^{v-1}\) times a unit times the evaluation vector of \(F\). At depth \(k-1\) the radial image contains \(p^v\) times the whole evaluation space. Its intersection with \(p^{v-1}\) times that space, after dividing by \(p^{v-1}\) and reducing, is exactly \(\bar L_1\) by the compatible Smith basis. The statement also covers \(k=v+1\), when \(p^v=0\) in that comparison. Changing the homogeneous primitive by a Frobenius form changes its evaluations only within \(\bar L_1\), so the test is intrinsic to the exact pinned form. For fixed \(s\), whenever \(N/p\ge s-1\), the exact sector has no pinned obstruction.

In an unramified extension with sufficiently many residue directions, exact forms of this type can first fail at arbitrarily late digits. For any odd \(p\) and \(d\ge2\) choose \(N=p^d\) and \(s=N/p+2\) distinct finite slopes. Take a vector of values not in the degree-\(N/p\) transformed interpolation space. Hermite interpolation produces a polynomial of degree at most \(2s-1\le N\) with these values and derivative zero at all slopes. Homogenize to \(\bar F\) of degree \(N\). Both partial derivatives vanish on the branches since \(N=0\) in \(K\). The pinned form \(d\bar F\) has zero ordinary Cartier image yet first fails at \(p^{d+1}\). This is a relative overlap obstruction missed by ordinary Cartier, not an absolute obstruction to lifting the form.
