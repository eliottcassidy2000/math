# Rank-three convex windows: a cubic tail with an angular law

S274, Dec 11, 2026. Builds on [Weil's spherical short-direction law](https://github.com/eliottcassidy2000/math/commit/cdc5fa15ce876cc615581e213937963eb62c3bad) and complements [the convex-window covariogram coefficient](https://github.com/eliottcassidy2000/math/commit/1993dec2181004a3e342e1eb313bd195dc2f49e3). Large **counts** and the second visibility correction use different shape functionals.

Let \(K=-K\subset\mathbb R^3\) be a convex body, \(N_{R,K}\) the number of primitive lattice directions modulo sign in \(RK\), and the lattice Haar unimodular. Assume \(R^3\max_{x,y,z\in K}|\det(x,y,z)|<1\). Write \(\nu\) for uniform probability on unoriented normal directions, \(\kappa_3=2\pi/(3\zeta(3))\), and
\[
 A(u)=\operatorname{area}(K\cap u^\perp),\qquad c(u)=A(u)/(2\zeta(2)).
\]

**Tail and limit law.** Uniformly in the stated range of \(R\), as \(k\to\infty\),
\[
 \Pr(N_{R,K}\ge k)=\frac{\kappa_3 R^6}{k^3}
   \left[\int c(u)^3\,d\nu(u)+O_K(k^{-1/2}\log k)\right].
\]
Conditional on \(N_{R,K}\ge k\), let \(U\) be the short plane's normal direction and \(a\) its covolume. Then \((U,k a/R^2)\) converges in total variation at rate \(O_K(k^{-1/2}\log k)\) to the law proportional to
\[
   3b^2\,1_{0<b<c(u)}\,d\nu(u)\,db.
\]
In particular the angular density is proportional to \(A(u)^3\); the normalized depth \(b/c(U)\) is independent of the direction and has CDF \(v^3\) on \([0,1]\). The statement concerns the Haar limit, not a finite Hecke sample.

At fixed volume the leading cubic-tail coefficient is maximized precisely by centered ellipsoids, by [Busemann's intersection inequality, formula (4)](https://msp.org/pjm/1953/3-1/pjm-v3-n1-p01-p.pdf). In the normalization above,
\(\int A^3\,d\nu\le 9\pi\,\operatorname{vol}(K)^2/16\).
For \(K=M B_3\), \(A(u)=\pi|\det M|/\|M^{\mathsf T}u\|\); the angular Jacobian of \(u\mapsto M^{\mathsf T}u/\|M^{\mathsf T}u\|\) gives \(\int A^3\,d\nu=\pi^3|\det M|^2\) directly. Taking \(M=I\) recovers Weil's \(18/(\pi^2\zeta(3))\) leading constant.

## Proof

The determinant condition prohibits three independent directions. For \(k\ge2\) the short plane is therefore unique, so its primitive-plane count is an indicator. Unfold the primitive dual normal as in Weil, using [Kim's sublattice/flag disintegration](https://arxiv.org/abs/2005.10874). Its directional and radial intensity is \(d\nu(u)\,3\kappa_3 a^2\,da\); in its plane the lattice divided by \(\sqrt a\) has Haar unimodular shape, with uniform rotation. If \(L_k(u)\) is the \(k\)-th primitive direction threshold in the gauge of the section \(K\cap u^\perp\) for that planar lattice, the event is \(\sqrt a L_k(u)\le R\). Change variable to \(b=ka/R^2\). The unnormalized joint density is exactly
\[
 \frac{\kappa_3 R^6}{k^3}\,3b^2\Pr\!\bigl(b\le k L_k(u)^{-2}\bigr)\,d\nu(u)\,db .
\]
In particular even the full count law given \(N_{R,K}\ge2\) is exactly independent of \(R\) below the determinant cutoff.

For the quantitative limit, write \(\lambda\) for planar Euclidean shortest-vector length. A reduced basis has second length comparable to \(1/\lambda\), with absolute comparison constants. Sections of the fixed \(K\) are uniformly between two disks and have bounded perimeter. Thus the total planar lattice-point count in \(q(K\cap u^\perp)\), including zero, is
\[
 A(u)q^2+O_K(1+q/\lambda).
\]
For \(q\) exceeding a reduced fundamental cell's diameter, tile by such cells and charge only a boundary strip of width \(O(1/\lambda)\); convexity bounds its area. For smaller \(q\), use rows of spacing \(1/\lambda\) along the shortest vector; there are \(O_K(1)\) rows and \(O_K(1+q/\lambda)\) points per row. In this case \(q^2=O(q/\lambda)\) as well. Möbius inversion to \(O_K(q/\lambda)\), with the zero point removed and dividing by two for sign, yields, for large \(q\),
\[
 N_{\rm planar}(q)=c(u)q^2+
 O_K\!\bigl((q/\lambda)\log(2+q/\lambda)\bigr).
\]
The tail of the absolutely convergent main sum contributes \(O_K(q\lambda)\), absorbed in that error because \(\lambda\) is bounded above.

At \(q=L_k(u)\), there are at least two independent vectors in the dilated section. Consequently \(\lambda_2\le O_K(q)\), and the same count bound gives \(k=O_K(q^2)\). Apply the discrepancy to both one-sided counts at \(L_k\) (this does not require excluding tied lengths). Monotonicity of \(\log(2+q/\lambda)/q\) and \(q\gg_K\sqrt{k}\) give
\[
 \bigl|k/L_k(u)^2-c(u)\bigr|
 \ll_K \frac{\log(2+\sqrt{k}/\lambda)}{\sqrt{k}\lambda}.
\]
In the modular fundamental domain with height \(v\), \(\lambda=v^{-1/2}\) and the shape density is proportional to \(dv\,du'/v^2\). Thus both \(\mathbb E[\lambda^{-1}]\) and \(\mathbb E[\lambda^{-1}|\log\lambda|]\) are finite. Also \(k/L_k^2\) is uniformly bounded, as above. The expected absolute difference of cubes is then \(O_K(k^{-1/2}\log k)\). Integrating the absolute difference of the two cutoff densities in \(b\) is bounded by the same expected difference of cubes; this proves the tail and total-variation claims.

## The cyclic mark still sees a whole plane

For any planar symmetric convex window containing two independent lattice vectors, it contains a basis for the saturated plane lattice. Choose a pair in the window of minimum positive determinant. If its span has index greater than one, a nonzero other coset has a representative in the centered parallelogram with coefficients in \([-1/2,1/2]\). Convexity and symmetry place that representative in the window; replacing one of the two vectors by it gives a smaller nonzero determinant, contradiction. So for \(N_{R,K}\ge2\), the short direction set generates its saturation. In the same independently uniform index-\(p^m\) cyclic covector model as Weil, the chance of hiding every short direction is exactly \((1-p^{-1})p^{-2m}/(1-p^{-3})\), even after conditioning on its count, angular normal, and covolume. The mark therefore does not alter the angular or depth law within this multi-direction sector when conditioned on hiding all of it.
