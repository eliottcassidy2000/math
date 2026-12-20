# The fused trapezoid inherits cancellation-robust half-power bounds

This combines [Lagrange's global half-power interpolation](https://github.com/eliottcassidy2000/math/blob/d1033f0a18a30dde7e56a22a16f58d1a4445d0ab/research/lagrange-bsd-half-power-interpolation-global-bank-bound.md) with the [fused ordinary kernel trapezoid](https://github.com/eliottcassidy2000/math/blob/2b66dc007fa9de9fd2ad49c41087fe9c55ebfaca/research/gauss-bsd-finite-prime-height-kernel-frontier.md). It concerns whole coefficient banks whose every product (or every individual power) must hit a **formal** target, not specially chosen forms or new identities on the elliptic curve.

Let \(D=q+1\), with the manuscript's homogeneous Frobenius form \(\Phi\) of degree \(D\). The fused forbidden region is \(a<X,\ a+b<R\), with \(R=X+Y\), so the formal fused target ideal is
\[
   \mathcal T=(q^X,(q,\Phi)^R).
\]
For each integer \(A\) with \(1\le A\le X\) and \(B=R-A\ge1\) one has
\[
             \mathcal T\subseteq(q^A,\Phi^B).
\]
Indeed a generator with exponent \(a\ge A\) is covered by \(q^A\); all the others have \(b\ge R-a>B\). This embeds a whole menu of opposite-corner pairings in the fused target, without asserting the trapezoid is itself self-dual.

Let \(\mathcal L\) be any finite-index lattice in the degree-h coefficient module over \(\mathbb Z_q\), \(i=\lfloor K/2\rfloor,\ j=\lceil K/2\rceil\), \(K\ge2\). If every mixed K-fold product hits \(\mathcal T\), then
\[
 \operatorname{len}(H_h/\mathcal L)\ \ge\
 \frac{D}{i^2+j^2}\max_A A(R-A),\qquad
        i h\ge D(R-A)-1.
\]
The last inequality is a restriction on the maximization, along with the A bounds above. Proof: apply the embedded rectangle and Lagrange's half-power Hermite restriction at precisely jet order \(R-A\). The local version for a finite-colength ideal in \(\mathbb Z_q[[z]]\) has the same bound without \(D\) and without the degree restriction, by the [local pairing proof](https://github.com/eliottcassidy2000/math/blob/b664ab06c1d27cc381c90586546d1a23257be148/research/lagrange-bsd-cancellation-rectangle-duality-bound.md).

If only every individual K-th power in \(\mathcal L\) must hit \(\mathcal T\), use the same maximum with \((A-v)_+(R-A)\), \(v=v_q(K!)\). To see this, polarize over the lattice and start with containment in the embedded rectangle. Cancel the factor \(K!\) in the q-adic precision, not in the jet order. The resulting quadratic is maximized at the integer nearest \((R+v)/2\) clipped to the feasible interval (if all \(A\le v\), the lower bound is zero). This includes finite rounding and the half-power degree cutoff.

## Leading match with the monomial optimum

Without the interpolation constraint, the mixed-product maximum is at \(A=X,\ B=Y\) when \(Y\ge X\), and at \(A\approx R/2,\ B\approx R/2\) when \(Y\le X\). For even K the prefactor is \(2D/K^2\). Thus the leading bound is \(2DXY/K^2\) in the first regime and \(D(X+Y)^2/(2K^2)\) in the second. Those are exactly the previously derived fused monomial triangle areas. This extends sharp *leading* optimality to arbitrary coefficient lattices, including cancellation. No claim of exact equality is needed at finite degrees or finite K.

In the actual manuscript regime \(Y\sim y_qN,\ X\sim\rho N\) with \(y_q>\rho\). The optimized fused block length \(L_q\sim8(q+1)y_q/c\) gives \(i h\sim L_qN/4>(q+1)y_qN\), since \(c=0.98\). Hence the selected rectangle is available **on the half-powers** at the optimum. For individual powers the relative precision loss is \(O(K/((q-1)X))=O(L_q/(h(q-1)\rho))\), tending to zero in the fixed-finite-prime-set, growing-degree order of limits. The degree-capped high-height frontier may lose that interpolation slack; the finite maximization above states exactly which rectangles remain valid, not a claim of optimality in that remaining regime.

The dictionary is that a weighted polygonal support and a cancellation-robust pairing can certify the same optimum by different mechanisms. The useful comparison in the fused case is an embedded, named rectangle rather than the determinant of the whole trapezoid. This does not independently verify the arithmetic transfer.
