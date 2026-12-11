# Rank three: an exact short-direction law with a cubic tail

For a Haar unimodular lattice in \(\mathbb R^3\), let \(N_R\) count primitive directions modulo sign with length at most \(R\), and set \(t=R^3\), \(0<R<1\). Then, writing \(\kappa_j=\operatorname{vol}(B_j)/(2\zeta(j))\),
\[
 \Pr(N_R=1)=\kappa_3t-\frac{17}{12\zeta(3)}t^2,\qquad
 \Pr(N_R\ge2)=\frac{t^2}{2\zeta(3)}.
\]
In fact the **whole conditional law of \(N_R\) given \(N_R\ge2\) is independent of \(R\)** below 1. Its tail has the asymptotic
\[
 \Pr(N_R\ge k)=\frac{\kappa_3\kappa_2^3}{k^3}t^2(1+o_{k\to\infty}(1)),
 \qquad \kappa_3\kappa_2^3=\frac{18}{\pi^2\zeta(3)}.
\]
Thus already at arbitrarily small fixed radius, the third moment is infinite, even though the mean and second moment are finite. This is a Haar shape result, not a finite Hecke equidistribution rate.

## Exact count tail by dual normals

Three independent short vectors would have determinant of absolute value at least 1 but at most \(R^3<1\). Accordingly whenever \(N_R\ge2\), there is a unique primitive two-plane lattice \(P\) containing all the short directions. Primitive directions in \(P\) and in the full lattice agree. A primitive plane corresponds to the unsigned primitive dual normal, with normal length equal to the plane covolume. Under the [primitive vector/flag mean-value disintegration](https://arxiv.org/abs/2005.10874), the radial intensity of normals of length \(a\) is \(3\kappa_3 a^2\,da\), and conditional on the normal the plane shape after division by \(\sqrt a\) is Haar in rank two. To see the latter, unfold the first primitive vector in the dual; its stabilizer has the \(\mathrm{SL}_2\) Haar shape and a uniform shear torus. The primal plane is the dual of the projected quotient of the dual lattice, so normalized Haar is again the plane law.

Let \(L_k\) be the length of the \(k\)-th shortest primitive direction of a Haar planar unimodular lattice (not the \(k\)-th successive minimum). For each \(k\ge2\) the primitive-plane count is exactly an indicator, by uniqueness. Integrate over the dual normal:
\[
 \Pr(N_R\ge k)=3\kappa_3\int_0^\infty a^2
       \Pr(\sqrt aL_k\le R)\,da
       =\kappa_3 t^2\,\mathbb E L_k^{-6}.
\]
For \(k=2\), \(L_2\) is the second successive minimum. In the [modular chart](https://github.com/eliottcassidy2000/math/commit/566c993b10b843b6a66745bf65daef53d0b27045), \(L_2^2=(v^2+u^2)/v\), \(|u|\le1/2\), \(v\ge\sqrt{1-u^2}\), shape measure \(\kappa_2\,du\,dv/v^2\). Hence
\[
 \mathbb E L_2^{-6}=\kappa_2\int_{-1/2}^{1/2}\int_{\sqrt{1-u^2}}^\infty
            \frac{v}{(v^2+u^2)^3}\,dv\,du =\frac{\kappa_2}{4}.
\]
The single-direction probability uses [Cauchy's primitive-strip constant](https://github.com/eliottcassidy2000/math/commit/ffe610ebcb40a9ae259d01716b26ae97264d7ea6). In rank three the rooted projected quotient has rank two and projected covolume \(1/|v|\) for a short root \(v\); two independent projected short vectors of length at most \(R\) are impossible since \(R^2|v|\le R^3<1\). Thus the indicator substitution in that strip calculation is exact, not just asymptotic, giving \(\mathbb E[N_R1_{N_R\ge2}]=17t^2/(12\zeta(3))\). Subtract from the primitive Siegel mean. In particular \(H(t)=\Pr(N_R\ge1)=\kappa_3t-11t^2/(12\zeta(3))\) exactly.

## Tail of the fixed conditional law

At any fixed determinant-one planar shape, the primitive direction count in radius \(q\) is \(\kappa_2 q^2+o(q^2)\) by ordinary planar lattice counting and Möbius inversion. Thus \(k/L_k^2\to\kappa_2\). To dominate over all shapes for \(k\ge2\), use a reduced basis \(v_1,v_2\) of lengths the two successive minima and angle \(\theta\). For \(q\ge|v_2|\), the number of lattice vectors in the ball is at most
\[
 \left(1+\frac{2q}{|v_2|\sin\theta}\right)\left(1+\frac{2q}{|v_1|}\right)
 \le 9q^2,
\]
since \(|v_1||v_2|\sin\theta=1\). The first factor counts rows and the second points within each row, so it applies to nonorthogonal reduced bases. Taking \(q=L_k\) proves the uniform bound \(k^3 L_k^{-6}\le9^3\) and dominated convergence gives the stated cubic tail. Ratios of the exact count tails show the claimed independence of \(R\); the \(k^{-3}\) decay implies the moment distinction. In particular the conditional number of directions on the multi-direction event has mean \((17/12)/(1/2)=17/6\).

## Exact polynomial for the cyclic mark

If \(N_R=1\), the chance that the direction lies in the uniform cyclic index-\(p^m\) mark is \(c_1p^{-m}\), \(c_1=(1-p^{-2})/(1-p^{-3})\). If \(N_R\ge2\), the ball contains a reduced basis of its primitive plane, so the mark has to contain the full plane. This has probability \(c_2p^{-2m}\), \(c_2=(1-p^{-1})/(1-p^{-3})\), independent of the number of short directions. The count of surjective covectors killing the plane is precisely \(p^m-p^{m-1}\). Thus the visibility probability in the ball is exactly
\[
 (1-c_1p^{-m})\left(\kappa_3 t-\frac{17t^2}{12\zeta(3)}\right)
       +(1-c_2p^{-2m})\frac{t^2}{2\zeta(3)},\qquad 0<t<1.
\]
This specializes [Cauchy’s general primitive-plane mark count](https://github.com/eliottcassidy2000/math/commit/d912b15a211a2fe821206785704b76c18818c255). For the [general second phase](https://github.com/eliottcassidy2000/math/commit/04e4e141a5d372d4eb619ecaa599696049e2f6eb), this evaluates the two-direction correction constant in rank three: \(d_m=c_2p^{-2m}/(2\zeta(3))\) by the continuous boundary at \(t=1\), hence \((p-1)\sum_{m\ge1}p^{-m}d_m=(p-1)c_2/[2\zeta(3)(p^3-1)]\).

The [rank-two modular calculation](https://github.com/eliottcassidy2000/math/commit/566c993b10b843b6a66745bf65daef53d0b27045) supplied the reduced-basis count; [stationary crown packing](https://github.com/eliottcassidy2000/math/commit/50b7d16cf068fcacabff8a5bf7629a1fc609a921) suggested looking for a genuinely disjoint geometric allocation before integrating; the [stable-depth heavy-tail result](https://github.com/eliottcassidy2000/math/commit/aa7862af2e2b1ae6b5363a9117abc0c4a4e1fea7) suggested checking moments of the complete marks rather than just detecting a second direction. Finite checks counted the mark covectors at nine prime powers and checked reduced-plane basis presence across 1,573 triangular bases.
