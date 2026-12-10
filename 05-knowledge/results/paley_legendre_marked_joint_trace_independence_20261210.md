# Legendre traces remain jointly Sato–Tate after all triangle marks

December 10, 2026. The [three-probe Walsh formula](https://github.com/eliottcassidy2000/math/commit/f77fccca8a4a2a28e8e8ca7d30b3fa0640409a68) leaves one elliptic trace unread by the pairwise marks. The unread coordinate is not merely nonunique: it retains its full limiting law and separates across translated triples.

Fix distinct integer shifts \(h_1,\ldots,h_r\). For \(t\in\mathbb F_p\), set
\[
 E_i(t):y^2=x(x-1)(x-t-h_i),\quad
 \tau_i(t)=\frac{p+1-\#E_i(t)(\mathbb F_p)}{2\sqrt p},
 \qquad S=\{-h_i,1-h_i:1\le i\le r\}.
\]
Work away from collisions of distinct integer endpoints mod \(p\). Prescribe any signs \(\epsilon_s\in\{\pm1\}\) for the *distinct* endpoints \(\chi(t-s)\), \(s\in S\). Choose \(t\) uniformly among the matching values. Then the vector \((\tau_i(t))_i\) converges to independent Sato–Tate in all coordinates. The error for any product of intervals is \(O_r(p^{-1/(2(r+1))})\), uniform in their endpoints and in the prescribed signs. At \(p\equiv3\bmod4\) these signs encode every labeled Paley triangle in the family; overlaps such as \(h_{i+1}=h_i+1\) share a sign rather than inventing an independent copy. At \(p\equiv1\bmod4\) they give the corresponding labeled square-difference graphs. In either case conditioning on the entire finite mark bank leaves the joint continuous trace law unchanged.

## Conditional moments

On \(U=\mathbb A^1-S\) the weight-normalized rank-two Legendre sheaf for each shift has geometric group \(\mathrm{SL}_2\). Its finite tame singularities are the two marked endpoints, with nontrivial projective unipotent monodromy; its monodromy at infinity is tame. See [Katz, Convolution and Equidistribution, chapter 15](https://web.math.princeton.edu/~nmk/mellin324book.pdf#page=75). Distinct shifts have different finite singularity sets, so there is no projective isomorphism after rank-one twisting. By [Goursat–Kolchin–Ribet for products](https://arxiv.org/abs/1405.2293), the joint geometric group is \(\mathrm{SL}_2^r\). The sign restrictions expand into tame Kummer twists
\[
 2^{-|S|}\prod_{s\in S}(1+\epsilon_s\chi(t-s)).
\]
Their nonempty products are geometrically nontrivial, even when individual triangles share endpoints, because every included root has odd multiplicity. This gives a matching set of cardinality \(p/2^{|S|}+O_r(\sqrt p)\).

If at least one \(k_i>0\), the tensor product of the symmetric powers of degrees \(k_i\), even after any of these rank-one twists, has no geometric invariants: the product of the connected semisimple groups supports no nontrivial rank-one constituent. The compactly supported trace formula and Deligne's bound yield
\[
 \left|\mathbb E_{\rm marks}\prod_i U_{k_i}(\tau_i)\right|
       \ll_r p^{-1/2}\prod_i(k_i+1).
\]
Here \(U_k\) is the Chebyshev character, and the rank factor is exact up to a constant depending only on \(|S|\): all sheaves are tame and the compactly supported Euler characteristic is \((1-|S|)\) times the rank. This also proves asymptotic independence after any fixed tame finite Galois detector on \(U\), for each Frobenius class condition of positive limiting relative mass. To see this, expand its indicator in finite-group characters and replace each rank-one Kummer twist by the corresponding finite-monodromy sheaf. The connected product stays unchanged upon passing to the detector kernel; finite character coefficients and ranks now enter the constant. This variant can retain any fixed finite 2-power torsion readout, rather than just the first square characters; it does not claim uniformity in a growing torsion level.

## From moments to box counts

Write \(\tau_i=\cos\theta_i\), and independently reflect each angle \(\theta_i\mapsto\pm\theta_i\) on the circle. In this symmetrized law Fourier coefficients are cosine moments. For \(k\ge2\), \(\cos(k\theta)=(U_k(\cos\theta)-U_{k-2}(\cos\theta))/2\), with the degree-one and zero cases direct. Thus the Fourier coefficient error from product Sato–Tate is \(O_r(p^{-1/2}\prod_i(1+|k_i|))\). Approximate a box by independent one-dimensional trigonometric interval bounds of order \(K\) (or use the box Erdős–Turán–Koksma inequality against the bounded target density). The smoothing term is \(O_r(1/K)\); the nonzero coefficients weighted by \(\prod_i\max(1,|k_i|)^{-1}\) cost \(O_r(K^r/\sqrt p)\). Take \(K\asymp p^{1/(2(r+1))}\) and pull back through the symmetrized angle map. The assertion includes boxes near the extrema but does not concern individual trace values or their congruences.
