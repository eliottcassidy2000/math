# The edge row reads Frobenius fixed points, not just quadratic reciprocity

Let \(G=1+X+Y-XY=A+BY\) with \(A=1+X,\ B=1-X\), and \(1\le s<p\) in odd prime characteristic. The edge family from Euler's seminar extension is
\[
P=G^{p-s}\frac{G^s-2^s}{1-X}.
\]
Its widths are \((p-1,p)\). Row \(Y^p\) has \(p\) terms, rows \(Y^{p-s+1}\) through \(Y^{p-1}\) vanish, and the \(p-s\) middle rows are those of \(G^{p-s-1}\) up to nonzero scalars. This follows by multiplying by \(B\), using \(BP=G^p-2^sG^{p-s}\) and the elementary coefficient identity \(\binom{p-s}{i}=(-1)^i\binom{s+i-1}{s-1}\) for \(0\le i\le p-s\). The width in \(X\) is exactly \(p-1\) because the top row is \(B^{p-1}\), and the bottom row is nonzero because \(G^s-2^s\) has nonzero \(Y^0\) row.

For \(0\le m<p\), the bottom coefficient at \(X^m\) is
\[
1-2^s\sum_{i=0}^m(-1)^i\binom{s+i-1}{s-1}=-(-1)^m Q_s(m),\qquad
Q_s(m)=\sum_{\ell=0}^{s-1}2^\ell\binom{m+\ell}{\ell}\quad(\bmod p).
\]
For indices \(i>p-s\) and \(i<p\), the binomial on the right is zero mod \(p\), so the formula includes the high edge coefficients. To derive \(Q_s\), put \(f(m)=\binom{m+s-1}{s-1}\) and let \(\nabla\) be backward difference. The operator \(1+\mathrm{shift}_{-1}=2-\nabla\) is invertible on polynomials of degree at most \(s-1\); its finite geometric inverse yields \((2-\nabla)Q_s=2^s f\). Also \(Q_s(-1)=1\), which gives the displayed alternating sum. Thus
\[
\operatorname{wt} P=\operatorname{wt}_{p}(G^{p-s-1})+2p-\#\{m\in\mathbf F_p:Q_s(m)=0\}.
\]

For \(s=4\), with \(u=2m+5\), \(Q_4=u(u^2-7)/6\). Away from \(p=7\) the edge loses \(2+(7/p)\) taps, and at 7 it loses one.

For \(s=5\), with \(u=m+3\), \(3Q_5=2u^4-8u^2+3\). For \(p>5\) this is separable and has no zero root. If \((10/p)=-1\) there are no vanishing taps. If \((10/p)=1\), let \(t^2=10\) in \(\mathbf F_p\); the tap count is
\[
2+\left(\frac{2+t/2}{p}\right)+\left(\frac{2-t/2}{p}\right).
\]
In particular, when \((10/p)=1\) and \((6/p)=-1\), exactly two taps vanish, and when both characters are \(+1\), there are either zero or four. The split cases are genuinely different, e.g. \(p=53\) gives zero roots while \(p=43\) gives four (both quadratic characters equal \(+1\)).

The quartic splitting field has group \(D_4\) of order 8. Over \(K=\mathbf Q(\sqrt{10})\), the two roots \(y_\pm=2\pm\sqrt{10}/2\) of the polynomial in \(u^2\) are each nonsquare, by their nonsquare rational norm \(3/2\). Their product \(3/2\) is also nonsquare in \(K\), so the two square classes are independent. The nontrivial automorphism of \(K/\mathbf Q\) swaps them and has an order-two lift swapping the chosen square roots. Thus the observable counts fixed points in the four-root permutation action, not just the two quadratic characters.

This gives a discrete transition from a quadratic residue test to a nonabelian splitting statistic in one boundary row, not a claim of minimal distance or a new reciprocity law.


## The seventh rung is the full cube-symmetry group

At \(s=7\), put \(u=m+4\). Direct expansion of the binomial formula gives
\[
45Q_7(m)=4u^6-50u^4+136u^2-45=f(u^2),\qquad f(T)=4T^3-50T^2+136T-45.
\]
The cubic \(f\) has no root modulo 13, hence is irreducible over \(\mathbf Q\); its discriminant is \(2^4 3^2 7^2\cdot659\), so its splitting field \(K\) has group \(S_3\). Modulo 5 it has three distinct roots \(0,1,-1\). Hensel lifting puts all its roots in \(\mathbf Q_5\), and exactly one of the three roots has 5-adic valuation one (use their product \(45/4\)); the other two are units. Choose a place over 5 with these valuations and move it by the \(S_3\) action. Each root can be made the sole root of odd valuation at a place of \(K\). Any product representing a nontrivial subset of the three roots therefore has odd valuation somewhere and is not a square in \(K\). Adjoining their square roots has degree 8 over \(K\).

The six roots come in three opposite pairs. Their permutation Galois group lies in the group of signed permutations of three axes, of order \(8\cdot6=48\). The degree just computed is 48, so the group is the full signed-permutation group, equivalently the full symmetry group of a cube acting on its six face centers. For an unramified prime \(p>7\), the missing taps on the bottom row count fixed face centers of the Frobenius element on precisely that six-point set. The same six directions can alternatively be pictured as the vertices of the dual octahedron: any fixed axis supplies two fixed taps if it retains sign, none if it reverses.
