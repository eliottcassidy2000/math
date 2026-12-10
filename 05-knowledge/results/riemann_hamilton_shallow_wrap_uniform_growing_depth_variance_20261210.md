# The shallow-wrap variance at growing depth

2026-12-10. The [Haar finite part](https://github.com/eliottcassidy2000/math/commit/3d22f80617ee591c868aff2a460c736c8755d45d) and the discrete Farey peaks have different contributions at the critical second moment. The concurrent [fixed-depth kernel calculation](https://github.com/eliottcassidy2000/math/commit/937975b99e7159143bba330bd9da01bd994833af) gives the sequential expansion independently and to higher order. The new point here is that the matching remains valid when the depth \(B\) **grows with the prime board size \(q\)**, not just after taking the fixed-depth limit. A direct comparison with the continuous closed horocycle covers every growing depth \(B=o(q)\), without a Ramanujan bound. The exact signed residue count moves the tail cutoff. The [concurrent growing-depth note](https://github.com/eliottcassidy2000/math/commit/116c9d3757a018f254aa677cfa95e110acc507f9) independently gives the same horocycle argument and a composite range. The [aligned endpoint correction](riemann_hamilton_composite_wrap_boundary_variance_20261210.md) handles the remaining highly composite boards. No convergence rate for a nonsmooth lattice statistic is assumed.

Sample all nonzero wraps \(1\le r<q\) (equivalently reflect to the shorter half). Let \(C_q\) be the maximum number of cycles using \(B=B(q)\) layers, and put \(Z=\zeta(2)\), \(m_H=8\sqrt{2}/\pi^2\). Along every sequence \(1\le B=o(q)\) with \(q\) prime,
\[
 \frac{\operatorname{Var}(C_q)}{Bq}
 =\frac{\log q}{2Z}
 +\frac{(1+\log2+\log B)/2+\gamma-\zeta'(2)/Z+V_B}{Z}
 -m_H^2+o(1),\qquad
 V_B=2B\sum_{n\ge1}\frac{\lceil n/B\rceil-\lceil n/(2B)\rceil-n/(2B)}{n^2}.
\]
Here \(\gamma\) is Euler's constant. If \(B\to\infty\), the simpler answer is
\[
 \boxed{\ \frac{\operatorname{Var}(C_q)}{Bq}
  =\frac{\log(q/B)}{2Z}
     +\frac{(3\log2-1)/2-\zeta'(2)/Z}{Z}
     -m_H^2+o(1).\ }
\]
If one conditions on the strict shallow region \(B<r<q-B\), subtract \(\frac{2}{B}\sum_{r=1}^B(B/(B+r))^2\) from the displayed fixed-\(B\) constant, hence subtract **one** in the growing-depth formula. Including \(r=0\) instead of just nonzero wraps adds \(1/B\), asymptotically negligible for growing depth.

## 1. Moving the Hecke chart

The exact [shallow lattice sail](https://github.com/eliottcassidy2000/math/tree/5085003e34eddbb950a31791e19b51f7ebd28bf5/05-knowledge/results/hamilton_domino_shallow_wrap_lattice_sail_20261210) reads \(C_q/\sqrt{Bq}\) as the reciprocal axial intercept in the fixed cone \(x\ge |y|\) on the scaled lattice
\[
 \{(\ell,(qw-r\ell))/\sqrt q:\ell,w\in\mathbf Z\}
         \begin{pmatrix}\sqrt B&0\\0&1/\sqrt B\end{pmatrix},
\]
in row coordinates. At \(B=1\) these are the index-\(q\) Hecke lattices except at most two points. The omitted wraps in the strict shallow condition have mass \(O(B/q)\).

For bounded \(B\), take subsequences with \(B\) fixed and use [Eskin–Oh Hecke equidistribution](https://arxiv.org/abs/math/0409507). If \(B\to\infty\), do **not** translate a Hecke test or evaluate it at a moving cusp point. The row basis
\[
 \frac{1}{\sqrt q}\begin{pmatrix}1&-r\\0&q\end{pmatrix}
 \begin{pmatrix}\sqrt B&0\\0&1/\sqrt B\end{pmatrix}
 =n(-r/q)a(y), \qquad y=B/q,
\]
is already a mesh on the closed horocycle, in Iwasawa notation \(n(x)=\left(\begin{smallmatrix}1&x\\0&1\end{smallmatrix}\right)\), \(a(y)=\operatorname{diag}(\sqrt y,1/\sqrt y)\). As \(r\) ranges mod \(q\), the \(x\)-mesh is \(1/q\) with fixed height \(y\). In intrinsic horocycle time the mesh is \(1/(qy)=1/B\): \(n(x+\Delta)a(y)=n(x)a(y)n(\Delta/y)\). For each compact smooth test \(f\) the discrete average therefore differs from the full closed-horocycle integral by \(O(\|D_nf\|_\infty/B)\), by a cell-by-cell Riemann estimate. The latter integral tends to Haar in the full lattice space as \(y\to0\) by [closed horocycle equidistribution](https://onlinelibrary.wiley.com/doi/10.1002/cpa.3160340602). Excluding \(r=0\) and the deep wraps changes bounded tests by \(O((B+1)/q)\). This gives the Haar limit throughout \(B\to\infty,\ B=o(q)\) and, with the bounded-depth case, along every stated sequence. For the sail use bounded truncations and almost-everywhere continuity of the intercept: smooth approximation follows from weak convergence to a probability measure and the fact that degenerate lattice configurations are Haar null.

Write \(X_q=C_q/\sqrt{Bq}\). The same short-vector capture as in the [Farey-tail proof](https://github.com/eliottcassidy2000/math/commit/518f5ac4) gives \(\Pr(X_q>T)=O(T^{-2})\) uniformly for \(T\ge3\): a capture needs \(b\le H=\sqrt{q/B}/T\); at most \(O(B)\) wraps lie by each primitive fraction of denominator \(b\); and their total is \(O(BH^2)\), or zero when \(H<1\). This includes the deep boundary fractions. Thus \(\mathbb E X_q\to m_H\) by uniform integrability and the [computed Haar mean and second-moment finite part](https://github.com/eliottcassidy2000/math/commit/3d22f80617ee591c868aff2a460c736c8755d45d).

## 2. Match the tails without making the lattice cutoff smooth

Take a large fixed \(T\). For a short primitive fraction \(a/b\) with \(|r-qa/b|\le B\), put \(j=|br-aq|\) and define its proxy
\[
 P_q=\frac{Bq}{(Bb+j)\sqrt{Bq}} .
\]
In the high-count region use the primitive fraction of least denominator. The elementary [short-fraction bound](https://github.com/eliottcassidy2000/math/commit/518f5ac4) says
\[
 P_q-\frac1{\sqrt{Bq}}\le X_q\le P_q+\frac{2Bb}{\sqrt{Bq}},
 \qquad X_q\le\frac{\sqrt{q/B}}b
\]
in the shallow region. The deep wraps, covered by \(b=1\) and \(j=r\) for the shorter side, have the same proxy with error \(O(B/\sqrt{Bq})\) by the [exact deep formula](https://github.com/eliottcassidy2000/math/tree/7d525edff0a8396436b8ad01692a6a8c06f2997c/05-knowledge/results/hamilton_domino_arbitrary_wrap_balanced_split_spectrum_20261210). If either \(X_q\) or \(P_q\) exceeds \(T\), its denominator is \(\le H\). Then the corresponding capture intervals are disjoint, and \(|X_q^2-P_q^2|=O(1)\) there: the possible error \(O(Bb/\sqrt{Bq})\) is multiplied by a quantity \(O(\sqrt{q/B}/b)\). Their total contribution to the expectation difference is \(O(T^{-2})\).

To treat crossing the cutoff, the proxy has an exact large-threshold limiting tail \(1/(2ZT^2)\). For every \(b\le H\), each signed offset \(1\le j\le\min(Bb,B(H-b))\), \((j,b)=1\), determines exactly one reduced numerator by \(aq\equiv\pm j\bmod b\) and then one wrap. This uses that \(q\) is prime and \(b<q\). Includes \(b=1\) by the two boundary copies, with zero wrap excluded. Möbius inversion gives the count \(2B\varphi(b)\min(1,H/b-1)+O(\tau(b))\) per denominator. The totient summatory estimate and integration over \(x\in[0,1]\) of \((1+x)^{-2}\) give the tail, with count error \(O(BH\log(2H))=o(q)\) in our depth range. If one of \(X_q,P_q\) crosses \(T\) but the other does not, the proxy lies in \([T-O(1/T),T+o(1)]\). At fixed large \(T\) the limiting mass of this band is \(O(T^{-4})\); multiplying by \(O(T^2)\) gives \(O(T^{-2})\) again. Thus one may average the high tail by the proxy with an overall error tending to zero as \(T\to\infty\), uniformly in the indicated depth regime.

## 3. Arithmetic finite part and its depth dependence

Put \(Y=\sqrt{Bq}/T\). On the proxy tail the exact signed-offset sum for the normalized second moment is
\[
 2B\frac q{q-1}\sum_{n\le Y}\frac{A_B(n)}{n^2},\qquad
 A_B(n)=\#\{b\ge1:n/(2B)\le b<n/B,\ (b,n)=1\}.
\]
Möbius inversion gives \(A_B=\mu*(n/(2B)+\psi_B(n))\) with bounded \(2B\)-periodic \(\psi_B(n)=\lceil n/B\rceil-\lceil n/(2B)\rceil-n/(2B)\). Consequently the sum is
\[
 \frac{\log Y+\gamma-\zeta'(2)/Z+V_B}{Z}+o(1).
\]
The uniform arithmetic error is harmless: \(A_B(n)-\varphi(n)/(2B)=O(\tau(n))\) with an absolute constant, but using only this estimate would impose an unnecessary logarithmic restriction on \(B\). In the convolution tail use \(|\psi_B(k)|\ll\min(k/B,1)\) and split the divisor variable \(d\) at \(H=Y/B\):
\[
 2B\sum_{d\ge1}\frac{1}{d^2}
       \sum_{k>Y/d}\frac{|\psi_B(k)|}{k^2}
   \ll \frac{1+\log H}{H}=o(1).
\]
Indeed for \(d\le H\) the inner sum is \(O(d/Y)\), yielding \(O((\log H)/H)\). For \(d>H\) it is \(O(B^{-1}(1+\log(d/H)))\), yielding \(O(1/H)\). The ordinary totient partial sum is independent of \(B\). The factor \(q/(q-1)\) causes \(o(1)\). The Haar contribution below \(T\) is \((\log T)/Z+(1+\log 2)/(2Z)+o_T(1)\). This cancels the matching cutoff in \(\log Y=\tfrac12\log(Bq)-\log T\). Subtract the limiting mean square to obtain the general formula. Excluding the deep wraps removes their exact normalized second-moment contribution as stated, while their contribution to the normalized mean vanishes, and renormalizing the sample costs only \(O((B/q)(1+\log(q/B)))=o(1)\).

For completeness the arithmetic term has a refinement as \(B\to\infty\):
\[
 V_B=-\log B+\log2-1-\frac{3\zeta(2)}{4B}
          +\frac{7\zeta(3)}{24B^2}+O(B^{-4}).
\]
Split off \(-H_B\) from \(n\le B\). The rest is the mesh-\(1/B\) right-endpoint sum of \(G(x)=F(x)/x^2\) on \(x>1\), with \(F(x)=2(\lceil x\rceil-\lceil x/2\rceil)-x\), taking its left value at every integer. Its integral is \(\gamma+\log2-1\): integrate by parts with slope \(-1\), jumps \(+2\) at odd integers, and \(F(1^+)=1\). Apply Euler–Maclaurin separately on the unit intervals. The summed value difference is \(-1-2\sum_{j\ge3,\ j\ {\rm odd}}j^{-2}\); the derivative difference is \(3+4\sum_{j\ge3,\ j\ {\rm odd}}j^{-3}\). Combining with \(-H_B\) yields the two coefficients. Higher interval derivative bounds are summable, so the remainder is \(O(B^{-4})\). At \(B=1\), \(V_1=-3Z/4\) immediately from odd \(n\). For any fixed \(B\) the series is also the finite sum \(V_B=(2B)^{-1}\sum_{r=1}^{2B}\psi_B(r)\zeta(2,r/(2B))\).

## Replay and scope

For \(q=101,1009,4001\) and \(B=1,2,3,5\), compute the lower convex hull of the allowed integer type vectors, reading its axial intercept (using the deep formula when applicable). For each length it suffices to keep the two extreme integer windings; every intermediate allowed point lies on their vertical segment. At \(q=4001\), the four normalized variance corrections after subtracting \(\log q/(2Z)\) are approximately \(-.83501,-.80993,-.83814,-.91053\); the respective limits from the formula are \(-.85199,-.82314,-.84926,-.91928\). These are finite comparisons, not an effective error claim for the nonsmooth statistic.

The essential distinction is the order in which depth and size vary. This result covers the full sublinear range \(B=o(q)\). If \(B\) is comparable to \(q\), the closed horocycle no longer expands, the deep-wrap contribution has positive mass, and this asymptotic does not apply. Like the [Lonely Runner triple-phase tail](riemann_lrc_first_atom_conditional_phase_and_triple_palm_20261210.md), the rare rows must keep the arithmetic mark; a continuum distribution alone loses an order-one contribution at the critical moment.
